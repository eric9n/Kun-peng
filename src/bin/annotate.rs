use clap::Parser;
use kun_peng::compact_hash::{
    read_next_page, Compact, CompactSlot, HashConfig, HugeSlot, Page, Row, SampleBlockHeader,
    WideSlot, SAMPLE_BLOCK_COMPACT, SAMPLE_BLOCK_HUGE, SAMPLE_BLOCK_WIDE,
};
use kun_peng::utils::{find_and_sort_files, get_file_limit, open_file};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Result, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Instant;

// 定义每批次处理的字节缓冲上限（48 MiB）
pub const BUFFER_SIZE: usize = 48 * 1024 * 1024;

/// Command line arguments for the annotate program.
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

    /// Disable background prefetching of the next hash shard
    /// (enabled by default for 2x shard RAM double-buffering; pass this flag on low-memory machines)
    #[clap(long, action)]
    pub no_prefetch_page: bool,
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

fn write_to_file(
    file_index: u32,
    seq_id_mod: u32,
    bytes: &[u8],
    writers: &mut HashMap<(u32, u32), BufWriter<File>>,
    chunk_dir: &Path,
) -> io::Result<()> {
    let writer = writers.entry((file_index, seq_id_mod)).or_insert_with(|| {
        let file_name = format!("sample_file_{}_{}.bin", file_index, seq_id_mod);
        let file_path = chunk_dir.join(file_name);
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&file_path)
            .expect("failed to open file");
        BufWriter::with_capacity(128 * 1024, file)
    });

    writer.write_all(bytes)?;
    Ok(())
}

fn clean_up_writers(
    writers: &mut HashMap<(u32, u32), BufWriter<File>>,
    current_file_index: u32,
    max_open_writers: usize,
) -> io::Result<()> {
    if writers.len() < max_open_writers {
        return Ok(());
    }
    let keys_to_remove: Vec<(u32, u32)> = writers
        .keys()
        .cloned()
        .filter(|(idx, _)| *idx != current_file_index)
        .collect();

    for key in keys_to_remove {
        if let Some(mut writer) = writers.remove(&key) {
            writer.flush()?;
        }
    }

    Ok(())
}

enum BlockPayload {
    Compact(Vec<CompactSlot>),
    Wide(Vec<WideSlot>),
    Huge(Vec<HugeSlot>),
}

struct SampleBlock {
    file_index: u32,
    payload: BlockPayload,
}

/// Read one block header; returns `Ok(None)` on clean EOF.
fn read_block_header<R: Read>(reader: &mut R) -> io::Result<Option<SampleBlockHeader>> {
    let mut hdr_buf = [0u8; std::mem::size_of::<SampleBlockHeader>()];
    let mut read = 0usize;
    while read < hdr_buf.len() {
        let n = reader.read(&mut hdr_buf[read..])?;
        if n == 0 {
            if read == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated sample block header",
            ));
        }
        read += n;
    }
    let hdr: SampleBlockHeader =
        unsafe { std::ptr::read_unaligned(hdr_buf.as_ptr() as *const SampleBlockHeader) };
    Ok(Some(hdr))
}

/// Read blocks up to `slab_budget_bytes` into a slab.
fn read_slab<R: Read>(reader: &mut R, slab_budget_bytes: usize) -> io::Result<Vec<SampleBlock>> {
    let mut blocks = Vec::new();
    let mut bytes_accum = 0usize;

    while let Some(hdr) = read_block_header(reader)? {
        let count = hdr.count as usize;
        if count == 0 {
            continue;
        }
        let payload = match hdr.flags {
            SAMPLE_BLOCK_COMPACT => {
                let mut slots = vec![CompactSlot::new(0, 0, 0, 0); count];
                let byte_len = count * std::mem::size_of::<CompactSlot>();
                let raw = unsafe {
                    std::slice::from_raw_parts_mut(slots.as_mut_ptr() as *mut u8, byte_len)
                };
                reader.read_exact(raw)?;
                bytes_accum += byte_len;
                BlockPayload::Compact(slots)
            }
            SAMPLE_BLOCK_WIDE => {
                let mut slots = vec![WideSlot::new(0, 0, 0, 0); count];
                let byte_len = count * std::mem::size_of::<WideSlot>();
                let raw = unsafe {
                    std::slice::from_raw_parts_mut(slots.as_mut_ptr() as *mut u8, byte_len)
                };
                reader.read_exact(raw)?;
                bytes_accum += byte_len;
                BlockPayload::Wide(slots)
            }
            SAMPLE_BLOCK_HUGE => {
                let mut slots = vec![HugeSlot::new(0, 0, 0, 0); count];
                let byte_len = count * std::mem::size_of::<HugeSlot>();
                let raw = unsafe {
                    std::slice::from_raw_parts_mut(slots.as_mut_ptr() as *mut u8, byte_len)
                };
                reader.read_exact(raw)?;
                bytes_accum += byte_len;
                BlockPayload::Huge(slots)
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("unknown sample block flags: {}", other),
                ));
            }
        };

        blocks.push(SampleBlock {
            file_index: hdr.file_index,
            payload,
        });

        if bytes_accum >= slab_budget_bytes {
            break;
        }
    }

    Ok(blocks)
}

#[inline]
fn probe_compact_chunk(
    chunk: &[CompactSlot],
    page: &Page,
    value_bits: usize,
    value_mask: usize,
    bin_threads: u32,
    is_pow2_bins: bool,
    bin_mask: u32,
) -> Vec<Vec<Row>> {
    const PREFETCH_DIST: usize = 24;
    let mut buckets: Vec<Vec<Row>> = (0..bin_threads as usize).map(|_| Vec::new()).collect();
    let len = chunk.len();

    for i in 0..len {
        if i + PREFETCH_DIST < len {
            page.prefetch_index(chunk[i + PREFETCH_DIST].rem as usize);
        }
        let slot = &chunk[i];
        let compacted = slot.compacted();
        let taxid = page.find_index(slot.rem as usize, compacted, value_bits, value_mask);
        if taxid > 0 {
            let seq_id = slot.seq_id;
            let high = u32::combined(compacted, taxid, value_bits);
            let row = Row::new(high, seq_id, slot.kmer_id());
            let b = if is_pow2_bins {
                (seq_id & bin_mask) as usize
            } else {
                (seq_id % bin_threads) as usize
            };
            buckets[b].push(row);
        }
    }
    buckets
}

#[inline]
fn probe_wide_chunk(
    chunk: &[WideSlot],
    page: &Page,
    value_bits: usize,
    value_mask: usize,
    bin_threads: u32,
    is_pow2_bins: bool,
    bin_mask: u32,
) -> Vec<Vec<Row>> {
    const PREFETCH_DIST: usize = 24;
    let mut buckets: Vec<Vec<Row>> = (0..bin_threads as usize).map(|_| Vec::new()).collect();
    let len = chunk.len();

    for i in 0..len {
        if i + PREFETCH_DIST < len {
            page.prefetch_index(chunk[i + PREFETCH_DIST].rem as usize);
        }
        let slot = &chunk[i];
        let compacted = slot.compacted;
        let taxid = page.find_index(slot.rem as usize, compacted, value_bits, value_mask);
        if taxid > 0 {
            let seq_id = slot.seq_id;
            let high = u32::combined(compacted, taxid, value_bits);
            let row = Row::new(high, seq_id, slot.kmer_id);
            let b = if is_pow2_bins {
                (seq_id & bin_mask) as usize
            } else {
                (seq_id % bin_threads) as usize
            };
            buckets[b].push(row);
        }
    }
    buckets
}

#[inline]
fn probe_huge_chunk(
    chunk: &[HugeSlot],
    page: &Page,
    value_bits: usize,
    value_mask: usize,
    bin_threads: u32,
    is_pow2_bins: bool,
    bin_mask: u32,
) -> Vec<Vec<Row>> {
    const PREFETCH_DIST: usize = 24;
    let mut buckets: Vec<Vec<Row>> = (0..bin_threads as usize).map(|_| Vec::new()).collect();
    let len = chunk.len();

    for i in 0..len {
        if i + PREFETCH_DIST < len {
            page.prefetch_index(chunk[i + PREFETCH_DIST].rem as usize);
        }
        let slot = &chunk[i];
        let compacted = slot.compacted;
        let taxid = page.find_index(slot.rem as usize, compacted, value_bits, value_mask);
        if taxid > 0 {
            let seq_id = slot.seq_id;
            let high = u32::combined(compacted, taxid, value_bits);
            let row = Row::new(high, seq_id, slot.kmer_id);
            let b = if is_pow2_bins {
                (seq_id & bin_mask) as usize
            } else {
                (seq_id % bin_threads) as usize
            };
            buckets[b].push(row);
        }
    }
    buckets
}

/// 3-stage asynchronous pipeline:
///   Stage 1 (reader thread): reads `.k2` blocks into bounded channel (`sync_channel(2)`)
///   Stage 2 (main + Rayon pool): probes 4 GiB hash page in parallel with `PREFETCH_DIST = 24`
///   Stage 3 (writer thread): streams hit `Row` buckets to `sample_file_*.bin` concurrently
fn process_batch<R>(
    reader: &mut R,
    hash_config: &HashConfig,
    page: &Page,
    chunk_dir: &Path,
    buffer_size: usize,
    bin_threads: u32,
    num_threads: usize,
    pool: &rayon::ThreadPool,
) -> std::io::Result<()>
where
    R: Read + Send,
{
    let value_mask = hash_config.get_value_mask();
    let value_bits = hash_config.get_value_bits();
    let is_pow2_bins = bin_threads.is_power_of_two();
    let bin_mask = bin_threads - 1;
    let row_size = std::mem::size_of::<Row>();
    let target_chunks = (num_threads.max(1) * 4).max(1);
    let max_open_writers = (get_file_limit() / 2).clamp(64, 512);
    let slab_budget = buffer_size.max(256 * 1024);

    let (read_tx, read_rx) = mpsc::sync_channel::<io::Result<Vec<SampleBlock>>>(2);
    let (write_tx, write_rx) = mpsc::sync_channel::<Vec<(u32, Vec<Vec<Row>>)>>(4);

    std::thread::scope(|s| -> io::Result<()> {
        // Stage 1: async `.k2` reader thread
        let reader_handle = s.spawn(move || {
            loop {
                match read_slab(reader, slab_budget) {
                    Ok(blocks) => {
                        if blocks.is_empty() {
                            break;
                        }
                        if read_tx.send(Ok(blocks)).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = read_tx.send(Err(e));
                        break;
                    }
                }
            }
        });

        // Stage 3: async `.bin` writer thread
        let writer_handle = s.spawn(move || -> io::Result<()> {
            let mut writers: HashMap<(u32, u32), BufWriter<File>> = HashMap::new();
            let mut current_file_index: Option<u32> = None;

            for batch in write_rx {
                for (file_index, buckets) in batch {
                    if current_file_index != Some(file_index) {
                        clean_up_writers(&mut writers, file_index, max_open_writers)?;
                        current_file_index = Some(file_index);
                    }
                    for (seq_id_mod, rows) in buckets.into_iter().enumerate() {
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
                            chunk_dir,
                        )?;
                    }
                }
            }

            for writer in writers.values_mut() {
                writer.flush()?;
            }
            Ok(())
        });

        // Stage 2: parallel DRAM probing on Rayon pool
        let mut read_err: Option<io::Error> = None;
        for slab_res in read_rx {
            let blocks = match slab_res {
                Ok(b) => b,
                Err(e) => {
                    read_err = Some(e);
                    break;
                }
            };

            let out_batch: Vec<(u32, Vec<Vec<Row>>)> = pool.install(|| {
                let mut results: Vec<(u32, Vec<Vec<Row>>)> = Vec::new();
                for block in &blocks {
                    let fi = block.file_index;
                    match &block.payload {
                        BlockPayload::Compact(slots) => {
                            let sub_len = (slots.len() / target_chunks).clamp(4096, 65_536);
                            let sub: Vec<Vec<Vec<Row>>> = slots
                                .par_chunks(sub_len)
                                .map(|chunk| {
                                    probe_compact_chunk(
                                        chunk,
                                        page,
                                        value_bits,
                                        value_mask,
                                        bin_threads,
                                        is_pow2_bins,
                                        bin_mask,
                                    )
                                })
                                .collect();
                            for b in sub {
                                results.push((fi, b));
                            }
                        }
                        BlockPayload::Wide(slots) => {
                            let sub_len = (slots.len() / target_chunks).clamp(4096, 65_536);
                            let sub: Vec<Vec<Vec<Row>>> = slots
                                .par_chunks(sub_len)
                                .map(|chunk| {
                                    probe_wide_chunk(
                                        chunk,
                                        page,
                                        value_bits,
                                        value_mask,
                                        bin_threads,
                                        is_pow2_bins,
                                        bin_mask,
                                    )
                                })
                                .collect();
                            for b in sub {
                                results.push((fi, b));
                            }
                        }
                        BlockPayload::Huge(slots) => {
                            let sub_len = (slots.len() / target_chunks).clamp(4096, 65_536);
                            let sub: Vec<Vec<Vec<Row>>> = slots
                                .par_chunks(sub_len)
                                .map(|chunk| {
                                    probe_huge_chunk(
                                        chunk,
                                        page,
                                        value_bits,
                                        value_mask,
                                        bin_threads,
                                        is_pow2_bins,
                                        bin_mask,
                                    )
                                })
                                .collect();
                            for b in sub {
                                results.push((fi, b));
                            }
                        }
                    }
                }
                results
            });

            if !out_batch.is_empty() && write_tx.send(out_batch).is_err() {
                break;
            }
        }

        drop(write_tx);
        let _ = reader_handle.join();
        let writer_res = writer_handle
            .join()
            .unwrap_or_else(|_| Err(io::Error::new(io::ErrorKind::Other, "writer thread panicked")));

        if let Some(e) = read_err {
            return Err(e);
        }
        writer_res
    })
}

fn process_chunk_file<P: AsRef<Path>>(
    args: &Args,
    config: HashConfig,
    chunk_file: P,
    hash_files: &Vec<PathBuf>,
    large_page: &mut Page,
    pool: &rayon::ThreadPool,
) -> Result<()> {
    let file = open_file(chunk_file)?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    let (page_index, _) = read_chunk_header(&mut reader)?;

    let start = Instant::now();

    println!("start load table...");

    read_next_page(large_page, hash_files, page_index, config)?;
    let duration = start.elapsed();
    println!("load table took: {:?}", duration);

    process_batch(
        &mut reader,
        &config,
        &large_page,
        &args.chunk_dir,
        args.buffer_size,
        args.batch_size,
        args.num_threads,
        pool,
    )?;

    Ok(())
}

/// Double-buffered shard loop: while the main thread probes shard `i` on `pool`,
/// a background loader thread reads shard `i + 1` into the second ping-pong `Page` buffer.
/// Peak page memory is strictly bounded to 2x `config.hash_capacity` (zero reallocations).
fn run_with_prefetch(
    args: &Args,
    config: HashConfig,
    chunk_files: &[PathBuf],
    hash_files: &Vec<PathBuf>,
    pool: &rayon::ThreadPool,
) -> Result<()> {
    type LoadedShard<'a> = (&'a PathBuf, BufReader<File>, Page, std::time::Duration);

    let (empty_tx, empty_rx) = mpsc::sync_channel::<Page>(2);
    let (ready_tx, ready_rx) = mpsc::sync_channel::<io::Result<LoadedShard<'_>>>(1);

    // Seed two reusable ping-pong Page buffers.
    empty_tx
        .send(Page::with_capacity(0, config.hash_capacity))
        .expect("empty_tx seed 1");
    empty_tx
        .send(Page::with_capacity(0, config.hash_capacity))
        .expect("empty_tx seed 2");

    std::thread::scope(|s| -> Result<()> {
        let loader_handle = s.spawn(move || {
            for chunk_file in chunk_files {
                let mut page = match empty_rx.recv() {
                    Ok(p) => p,
                    Err(_) => break,
                };
                let load_res = (|| -> io::Result<(BufReader<File>, std::time::Duration)> {
                    let file = open_file(chunk_file)?;
                    let mut reader = BufReader::with_capacity(256 * 1024, file);
                    let (page_index, _) = read_chunk_header(&mut reader)?;
                    let t0 = Instant::now();
                    read_next_page(&mut page, hash_files, page_index, config)?;
                    Ok((reader, t0.elapsed()))
                })();
                match load_res {
                    Ok((reader, dur)) => {
                        if ready_tx.send(Ok((chunk_file, reader, page, dur))).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = ready_tx.send(Err(e));
                        break;
                    }
                }
            }
        });

        let mut run_res: Result<()> = Ok(());
        for shard_res in &ready_rx {
            let (chunk_file, mut reader, page, load_dur) = match shard_res {
                Ok(v) => v,
                Err(e) => {
                    run_res = Err(e);
                    break;
                }
            };
            println!("start load table...");
            println!("load table took: {:?} (prefetched)", load_dur);

            let res = process_batch(
                &mut reader,
                &config,
                &page,
                &args.chunk_dir,
                args.buffer_size,
                args.batch_size,
                args.num_threads,
                pool,
            );
            let _ = std::fs::remove_file(chunk_file);

            if let Err(e) = res {
                run_res = Err(e);
                break;
            }
            // Return the finished Page buffer so the loader can reuse it for shard i + 2.
            let _ = empty_tx.send(page);
        }

        drop(ready_rx);
        drop(empty_tx);
        let _ = loader_handle.join();
        run_res
    })
}

pub fn run(args: Args) -> Result<()> {
    let chunk_files = find_and_sort_files(&args.chunk_dir, "sample", ".k2", true)?;
    let hash_files = find_and_sort_files(&args.database, "hash", ".k2d", true)
        .expect("Invalid or incomplete database: missing hash files.");

    let start = Instant::now();
    println!("annotate start...");
    let config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))
        .expect("Invalid or incomplete database: missing hash_config.k2d.");

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.num_threads.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;

    if !args.no_prefetch_page && chunk_files.len() > 1 {
        run_with_prefetch(&args, config, &chunk_files, &hash_files, &pool)?;
    } else {
        let mut large_page = Page::with_capacity(0, config.hash_capacity);
        for chunk_file in &chunk_files {
            process_chunk_file(&args, config, chunk_file, &hash_files, &mut large_page, &pool)?;
            let _ = std::fs::remove_file(chunk_file);
        }
    }

    let duration = start.elapsed();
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
