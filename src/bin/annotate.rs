use clap::Parser;
use kun_peng::compact_hash::{read_next_page, Compact, HashConfig, Page, Row, Slot};
use kun_peng::utils::{find_and_sort_files, open_file};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Result, Write};
use std::path::Path;
use std::path::PathBuf;
use std::time::Instant;

// 定义每批次处理的 Slot 数量
pub const BUFFER_SIZE: usize = 48 * 1024 * 1024;

/// Command line arguments for the splitr program.
///
/// This structure defines the command line arguments that are accepted by the splitr program.
/// It uses the `clap` crate for parsing command line arguments.
#[derive(Parser, Debug, Clone)]
#[clap(
    version,
    about = "annotate a set of sequences",
    long_about = "annotate a set of sequences"
)]
pub struct Args {
    /// database hash chunk directory and other files
    #[arg(long = "db", required = true)]
    pub database: PathBuf,

    /// chunk directory
    #[clap(long)]
    pub chunk_dir: PathBuf,

    #[clap(long, default_value_t = BUFFER_SIZE)]
    pub buffer_size: usize,

    /// The size of each batch for processing taxid match results, used to control memory usage
    #[clap(long, value_parser = clap::value_parser!(u32).range(1..=32), default_value_t = 4)]
    pub batch_size: u32,

    /// The number of threads to use.
    #[clap(short = 'p', long = "num-threads", value_parser, default_value_t = num_cpus::get())]
    pub num_threads: usize,
}

fn read_chunk_header<R: Read>(reader: &mut R) -> io::Result<(usize, usize)> {
    let mut buffer = [0u8; 16]; // u64 + u64 = 8 bytes + 8 bytes

    reader.read_exact(&mut buffer)?;

    let index = u64::from_le_bytes(
        buffer[0..8]
            .try_into()
            .expect("Failed to convert bytes to u64 for index"),
    );
    let chunk_size = u64::from_le_bytes(
        buffer[8..16]
            .try_into()
            .expect("Failed to convert bytes to u64 for chunk size"),
    );

    Ok((index as usize, chunk_size as usize))
}

fn _write_to_file(
    file_index: u64,
    bytes: &[u8],
    last_file_index: &mut Option<u64>,
    writer: &mut Option<BufWriter<File>>,
    chunk_dir: &PathBuf,
) -> io::Result<()> {
    if last_file_index.is_none() || last_file_index.unwrap() != file_index {
        if let Some(mut w) = writer.take() {
            w.flush()?;
        }

        let file_name = format!("sample_file_{}.bin", file_index);
        let file_path = chunk_dir.join(file_name);
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&file_path)?;
        *writer = Some(BufWriter::new(file));

        *last_file_index = Some(file_index);
    }

    if let Some(w) = writer.as_mut() {
        w.write_all(bytes)?;
    }

    Ok(())
}

fn write_to_file(
    file_index: u64,
    seq_id_mod: u32,
    bytes: &[u8],
    writers: &mut HashMap<(u64, u32), BufWriter<File>>,
    chunk_dir: &PathBuf,
) -> io::Result<()> {
    // 检查是否已经有该文件的 writer，没有则创建一个新的
    let writer = writers.entry((file_index, seq_id_mod)).or_insert_with(|| {
        let file_name = format!("sample_file_{}_{}.bin", file_index, seq_id_mod);
        let file_path = chunk_dir.join(file_name);
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&file_path)
            .expect("failed to open file");
        BufWriter::with_capacity(64 * 1024, file)
    });

    writer.write_all(bytes)?;

    Ok(())
}

const MAX_OPEN_WRITERS: usize = 64;

fn clean_up_writers(
    writers: &mut HashMap<(u64, u32), BufWriter<File>>,
    current_file_index: u64,
) -> io::Result<()> {
    if writers.len() < MAX_OPEN_WRITERS {
        return Ok(());
    }
    let keys_to_remove: Vec<(u64, u32)> = writers
        .keys()
        .cloned()
        .filter(|(idx, _)| *idx != current_file_index)
        .collect();

    for key in keys_to_remove {
        if let Some(mut writer) = writers.remove(&key) {
            writer.flush()?; // 刷新并清理
        }
    }

    Ok(())
}

fn process_batch<R>(
    reader: &mut R,
    hash_config: &HashConfig,
    page: &Page,
    chunk_dir: PathBuf,
    bin_threads: u32,
    num_threads: usize,
    pool: &rayon::ThreadPool,
    raw_buf: &mut Vec<u8>,
) -> std::io::Result<()>
where
    R: Read + Send,
{
    let slot_size = std::mem::size_of::<Slot<u64>>();
    let row_size = std::mem::size_of::<Row>();
    let mut writers: HashMap<(u64, u32), BufWriter<File>> = HashMap::new();
    let mut current_file_index: Option<u64> = None;

    let value_mask = hash_config.get_value_mask();
    let value_bits = hash_config.get_value_bits();
    let idx_mask = hash_config.get_idx_mask();
    let idx_bits = hash_config.get_idx_bits();
    let bin_threads_usize = bin_threads as usize;
    let is_pow2_bins = bin_threads.is_power_of_two();
    let bin_mask = bin_threads - 1;

    let mut leftover = 0usize;

    loop {
        // Fill raw_buf as much as possible in one slab read
        let mut total = leftover;
        while total < raw_buf.len() {
            let n = reader.read(&mut raw_buf[total..])?;
            if n == 0 {
                break;
            }
            total += n;
        }
        if total < slot_size {
            break;
        }

        let num_slots = total / slot_size;
        let consumed = num_slots * slot_size;
        let slots: &[Slot<u64>] =
            unsafe { std::slice::from_raw_parts(raw_buf.as_ptr() as *const Slot<u64>, num_slots) };

        // Split slab into balanced chunks across all worker threads (even when slab < 48MB!)
        let target_chunks = (num_threads.max(1) * 4).max(1);
        let sub_chunk_len = (num_slots / target_chunks).clamp(4096, 65_536);

        // Each worker uses a cached fast-path for the active file_index -> direct Vec<Vec<Row>>
        // indexed by seq_id_mod, avoiding SipHash HashMap lookups on every hit k-mer!
        let chunk_results: Vec<HashMap<u64, Vec<Vec<Row>>>> = pool.install(|| {
            slots
                .par_chunks(sub_chunk_len)
                .map(|chunk| {
                    const PREFETCH_DIST: usize = 8;
                    let mut map: HashMap<u64, Vec<Vec<Row>>> = HashMap::new();
                    let mut cached_file_index: Option<u64> = None;
                    let mut cached_buckets: Vec<Vec<Row>> = Vec::new();

                    let len = chunk.len();
                    for i in 0..len {
                        if i + PREFETCH_DIST < len {
                            let next_idx = chunk[i + PREFETCH_DIST].idx & idx_mask;
                            page.prefetch_index(next_idx);
                        }
                        let slot = &chunk[i];
                        let indx = slot.idx & idx_mask;
                        let compacted = slot.value.left(value_bits) as u32;
                        let taxid = page.find_index(indx, compacted, value_bits, value_mask);

                        if taxid > 0 {
                            let kmer_id = slot.idx >> idx_bits;
                            let file_index = slot.value.right(value_mask) >> 32;
                            let seq_id = slot.get_seq_id();
                            let high = u32::combined(compacted, taxid, value_bits);
                            let row = Row::new(high, seq_id, kmer_id as u32);
                            let seq_id_mod = if is_pow2_bins {
                                (seq_id & bin_mask) as usize
                            } else {
                                (seq_id % bin_threads) as usize
                            };

                            if cached_file_index != Some(file_index) {
                                if let Some(prev_fi) = cached_file_index {
                                    let entry = map.entry(prev_fi).or_insert_with(|| {
                                        (0..bin_threads_usize).map(|_| Vec::new()).collect()
                                    });
                                    for (dst, src) in entry.iter_mut().zip(cached_buckets.iter_mut()) {
                                        if dst.is_empty() {
                                            std::mem::swap(dst, src);
                                        } else {
                                            dst.extend_from_slice(src);
                                            src.clear();
                                        }
                                    }
                                }
                                cached_file_index = Some(file_index);
                                if cached_buckets.is_empty() {
                                    cached_buckets =
                                        (0..bin_threads_usize).map(|_| Vec::new()).collect();
                                }
                            }
                            cached_buckets[seq_id_mod].push(row);
                        }
                    }

                    if let Some(prev_fi) = cached_file_index {
                        let entry = map.entry(prev_fi).or_insert_with(|| {
                            (0..bin_threads_usize).map(|_| Vec::new()).collect()
                        });
                        for (dst, src) in entry.iter_mut().zip(cached_buckets.into_iter()) {
                            if dst.is_empty() {
                                *dst = src;
                            } else {
                                dst.extend_from_slice(&src);
                            }
                        }
                    }

                    map
                })
                .collect()
        });

        for res in chunk_results {
            let mut file_keys: Vec<u64> = res.keys().cloned().collect();
            file_keys.sort_unstable();

            for file_index in file_keys {
                if let Some(buckets) = res.get(&file_index) {
                    if current_file_index != Some(file_index) {
                        clean_up_writers(&mut writers, file_index)?;
                        current_file_index = Some(file_index);
                    }
                    for (seq_id_mod, rows) in buckets.iter().enumerate() {
                        if rows.is_empty() {
                            continue;
                        }
                        let bytes = unsafe {
                            std::slice::from_raw_parts(
                                rows.as_ptr() as *const u8,
                                rows.len() * row_size,
                            )
                        };
                        write_to_file(
                            file_index,
                            seq_id_mod as u32,
                            bytes,
                            &mut writers,
                            &chunk_dir,
                        )?;
                    }
                }
            }
        }

        leftover = total - consumed;
        if leftover > 0 {
            raw_buf.copy_within(consumed..total, 0);
        }
    }

    // 最终批次处理完成后，刷新所有的 writer
    for writer in writers.values_mut() {
        writer.flush()?;
    }

    Ok(())
}

fn process_chunk_file<P: AsRef<Path>>(
    args: &Args,
    config: HashConfig,
    chunk_file: P,
    hash_files: &Vec<PathBuf>,
    large_page: &mut Page,
    pool: &rayon::ThreadPool,
    raw_buf: &mut Vec<u8>,
) -> Result<()> {
    let file = open_file(chunk_file)?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    let (page_index, _) = read_chunk_header(&mut reader)?;

    let start = Instant::now();

    println!("start load table...");

    read_next_page(large_page, hash_files, page_index, config)?;
    // 计算持续时间
    let duration = start.elapsed();
    // 打印运行时间
    println!("load table took: {:?}", duration);
    process_batch(
        &mut reader,
        &config,
        &large_page,
        args.chunk_dir.clone(),
        args.batch_size,
        args.num_threads,
        pool,
        raw_buf,
    )?;

    Ok(())
}

pub fn run(args: Args) -> Result<()> {
    let chunk_files = find_and_sort_files(&args.chunk_dir, "sample", ".k2", true)?;
    let hash_files = find_and_sort_files(
        &args.database, "hash", ".k2d", true,
    )
    .expect("Invalid or incomplete database: missing hash files.");

    // 开始计时
    let start = Instant::now();
    println!("annotate start...");
    let config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))
        .expect("Invalid or incomplete database: missing hash_config.k2d.");

    // Reuse ThreadPool and slab buffer across all shards (avoids repeated 48MB page faults)
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.num_threads.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;
    let slot_size = std::mem::size_of::<Slot<u64>>();
    let slab_bytes = (args.buffer_size / slot_size).max(64) * slot_size;
    let mut raw_buf = vec![0u8; slab_bytes];

    let mut large_page = Page::with_capacity(0, config.hash_capacity);
    for chunk_file in &chunk_files {
        process_chunk_file(
            &args,
            config,
            chunk_file,
            &hash_files,
            &mut large_page,
            &pool,
            &mut raw_buf,
        )?;
        let _ = std::fs::remove_file(chunk_file);
    }

    // 计算持续时间
    let duration = start.elapsed();
    // 打印运行时间
    println!("annotate took: {:?}", duration);

    Ok(())
}

#[allow(dead_code)]
fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Application error: {}", e);
    }
}
