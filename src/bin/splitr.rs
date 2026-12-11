use clap::Parser;
use kun_peng::compact_hash::{
    CompactSlot, FastDivider, HashConfig, HugeSlot, SampleBlockHeader, WideSlot,
    SAMPLE_BLOCK_COMPACT, SAMPLE_BLOCK_HUGE, SAMPLE_BLOCK_WIDE,
};
use kun_peng::utils::{
    create_partition_files, create_partition_writers, create_sample_file, get_file_limit,
    get_lastest_file_index, set_fd_limit,
};
use kun_peng::IndexOptions;
use rayon::prelude::*;
use seqkmer::{read_parallel_ref, FastxReader, Meros, MinimizerIterator, OptionPair, Reader};
use std::fmt::Write as FmtWrite;
use std::fs;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Error, ErrorKind, Result, Write};
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::Instant;

/// Command line arguments for the splitr program.
///
/// This structure defines the command line arguments that are accepted by the splitr program.
/// It uses the `clap` crate for parsing command line arguments.
#[derive(Parser, Debug, Clone)]
#[clap(
    version,
    about = "Split fast(q/a) file into ranges",
    long_about = "Split fast(q/a) file into ranges"
)]
pub struct Args {
    /// database hash chunk directory and other files
    #[arg(long = "db", required = true)]
    pub database: PathBuf,

    // /// The file path for the Kraken 2 options.
    // #[clap(short = 'o', long = "options-filename", value_parser, required = true)]
    // options_filename: String,
    /// Enable paired-end processing.
    #[clap(short = 'P', long = "paired-end-processing", action)]
    pub paired_end_processing: bool,

    /// Minimum quality score for FASTQ data.
    #[clap(
        short = 'Q',
        long = "minimum-quality-score",
        value_parser,
        default_value_t = 0
    )]
    pub minimum_quality_score: i32,

    /// The number of threads to use.
    #[clap(short = 'p', long = "num-threads", value_parser, default_value_t = num_cpus::get())]
    pub num_threads: usize,

    /// chunk directory
    #[clap(long)]
    pub chunk_dir: PathBuf,

    /// A list of input file paths (FASTA/FASTQ) to be processed by the classify program.
    /// Supports fasta or fastq format files (e.g., .fasta, .fastq) and gzip compressed files (e.g., .fasta.gz, .fastq.gz).
    /// Can also be a single .txt file containing a list of input file paths, one per line.
    #[clap(required = true)]
    pub input_files: Vec<PathBuf>,
}

impl Args {
    /// Process input_files to handle the case of a single text file containing multiple file paths
    pub fn process_input_files(mut self) -> Result<Self> {
        if self.input_files.is_empty() {
            return Err(Error::new(ErrorKind::InvalidInput, "No input files provided."));
        }
        
        if self.input_files.len() == 1 {
            let file_path = &self.input_files[0];
            if file_path.is_file() && file_path.extension().map_or(false, |ext| ext == "txt") {
                let file = File::open(file_path)?;
                let reader = BufReader::new(file);
                let mut new_input_files = Vec::new();

                for line in reader.lines() {
                    let line = line?;
                    let path = PathBuf::from(line.trim());
                    new_input_files.push(path);
                }

                if !new_input_files.is_empty() {
                    self.input_files = new_input_files;
                } else {
                    return Err(Error::new(ErrorKind::InvalidInput, "No input files found in the provided list."));
                }
            }
        }

        // Final check for all input files
        let mut missing_files = Vec::new();
        for file in &self.input_files {
            if !file.exists() {
                missing_files.push(file.clone());
            }
        }

        if !missing_files.is_empty() {
            let error_msg = format!("The following input files do not exist:\n{}", 
                missing_files.iter().map(|f| f.display().to_string()).collect::<Vec<_>>().join("\n"));
            return Err(Error::new(ErrorKind::NotFound, error_msg));
        }

        // Print the list of valid input files
        println!("Input files:");
        for (index, file) in self.input_files.iter().enumerate() {
            println!("  {}: {}", index + 1, file.display());
        }

        Ok(self)
    }
}

fn init_chunk_writers(
    args: &Args,
    partition: usize,
    chunk_size: usize,
) -> Vec<BufWriter<fs::File>> {
    let chunk_files = create_partition_files(partition, &args.chunk_dir, "sample");

    let mut writers = create_partition_writers(&chunk_files);

    writers.iter_mut().enumerate().for_each(|(index, writer)| {
        // 获取对应的文件大小
        let file_size = writer
            .get_ref()
            .metadata()
            .expect("Failed to get file metadata")
            .len();

        if file_size == 0 {
            writer
                .write_all(&index.to_le_bytes())
                .expect("Failed to write partition");

            let chunk_size_bytes = chunk_size.to_le_bytes();
            writer
                .write_all(&chunk_size_bytes)
                .expect("Failed to write chunk size");

            writer.flush().expect("Failed to flush writer");
        }
    });

    writers
}

struct PartitionBucket {
    compact: Vec<CompactSlot>,
    wide: Vec<WideSlot>,
    huge: Vec<HugeSlot>,
}

impl PartitionBucket {
    fn new() -> Self {
        Self {
            compact: Vec::new(),
            wide: Vec::new(),
            huge: Vec::new(),
        }
    }
}

/// 处理record，按需自动选择：
/// - 12B `CompactSlot`（常规 4G/16G 分片 + 短读）
/// - 16B `WideSlot`（小库或 >65k minimizer 超长序列）
/// - 24B `HugeSlot`（>16 GiB 超大分片，如 32G/64G，rem > u32::MAX）
fn process_record(
    buckets: &mut [PartitionBucket],
    marker: &mut MinimizerIterator,
    hash_config: &HashConfig,
    chunk_div: &FastDivider,
    seq_id: u32,
    can_compact: bool,
    offset: usize,
) -> usize {
    let mut count = 0usize;
    for (sort, hash_key) in marker {
        let (idx, compacted) = hash_config.compact(hash_key);
        let (partition_index, rem) = chunk_div.div_rem(idx as u64);
        let seq_sort = sort + offset;

        if let Some(bucket) = buckets.get_mut(partition_index as usize) {
            if rem > u32::MAX as u64 {
                bucket
                    .huge
                    .push(HugeSlot::new(rem, seq_id, compacted, seq_sort as u32));
            } else if can_compact && seq_sort <= u16::MAX as usize {
                bucket.compact.push(CompactSlot::new(
                    rem as u32,
                    seq_id,
                    compacted as u16,
                    seq_sort as u16,
                ));
            } else {
                bucket.wide.push(WideSlot::new(
                    rem as u32,
                    seq_id,
                    compacted,
                    seq_sort as u32,
                ));
            }
        }
        count += 1;
    }
    offset + count
}

fn write_block<T>(
    writer: &mut BufWriter<fs::File>,
    file_index: u32,
    flags: u32,
    items: &[T],
) -> Result<()> {
    if items.is_empty() {
        return Ok(());
    }
    let header = SampleBlockHeader {
        file_index,
        count: items.len() as u32,
        flags,
    };
    let hdr_bytes = unsafe {
        std::slice::from_raw_parts(
            (&header as *const SampleBlockHeader) as *const u8,
            std::mem::size_of::<SampleBlockHeader>(),
        )
    };
    let body_bytes = unsafe {
        std::slice::from_raw_parts(
            items.as_ptr() as *const u8,
            items.len() * std::mem::size_of::<T>(),
        )
    };
    writer.write_all(hdr_bytes)?;
    writer.write_all(body_bytes)?;
    Ok(())
}

fn write_data_to_file(
    file_index: u32,
    k2_map: String,
    buckets: Vec<PartitionBucket>,
    writers: &[Mutex<BufWriter<fs::File>>],
    sample_writer: &mut BufWriter<fs::File>,
) {
    for (partition_index, bucket) in buckets.into_iter().enumerate() {
        if bucket.compact.is_empty() && bucket.wide.is_empty() && bucket.huge.is_empty() {
            continue;
        }
        if let Some(writer_mutex) = writers.get(partition_index) {
            let mut writer = writer_mutex.lock().unwrap();
            if !bucket.compact.is_empty() {
                write_block(&mut writer, file_index, SAMPLE_BLOCK_COMPACT, &bucket.compact)
                    .expect("failed to write compact block");
            }
            if !bucket.wide.is_empty() {
                write_block(&mut writer, file_index, SAMPLE_BLOCK_WIDE, &bucket.wide)
                    .expect("failed to write wide block");
            }
            if !bucket.huge.is_empty() {
                write_block(&mut writer, file_index, SAMPLE_BLOCK_HUGE, &bucket.huge)
                    .expect("failed to write huge block");
            }
        }
    }

    sample_writer.write_all(k2_map.as_bytes()).unwrap();
}

fn process_fastx_file<R>(
    num_threads: usize,
    meros: Meros,
    hash_config: HashConfig,
    file_index: usize,
    reader: &mut R,
    writers: &[Mutex<BufWriter<fs::File>>],
    sample_writer: &mut BufWriter<fs::File>,
) -> Result<()>
where
    R: Reader,
{
    let chunk_size = hash_config.hash_capacity;
    let chunk_div = FastDivider::new(chunk_size as u64);
    let partition = hash_config.partition;
    let can_compact = hash_config.value_bits >= 16;
    let file_index_u32 = file_index as u32;

    read_parallel_ref(
        reader,
        num_threads,
        &meros,
        |seqs| {
            let mut buffer = String::with_capacity(seqs.len() * 48);
            let mut buckets: Vec<PartitionBucket> =
                (0..partition).map(|_| PartitionBucket::new()).collect();
            for seq in seqs {
                let header = &seq.header;
                let index = header.reads_index;
                let dna_id = header.id.trim();
                let seq_id = index as u32;

                let mut offset = 0usize;
                seq.body.apply_mut(|m_iter| {
                    offset = process_record(
                        &mut buckets,
                        m_iter,
                        &hash_config,
                        &chunk_div,
                        seq_id,
                        can_compact,
                        offset,
                    );
                });

                match &seq.body {
                    OptionPair::Single(m_iter) => {
                        let _ = writeln!(
                            buffer,
                            "{}\t{}\t{}\t{}",
                            index,
                            dna_id,
                            m_iter.seq_size(),
                            m_iter.size
                        );
                    }
                    OptionPair::Pair(m_iter1, m_iter2) => {
                        let _ = writeln!(
                            buffer,
                            "{}\t{}\t{}|{}\t{}|{}",
                            index,
                            dna_id,
                            m_iter1.seq_size(),
                            m_iter2.seq_size(),
                            m_iter1.size,
                            m_iter2.size
                        );
                    }
                }
            }
            (buffer, buckets)
        },
        |dataset| {
            while let Some(data) = dataset.next() {
                let (buffer, buckets) = data.unwrap();
                write_data_to_file(file_index_u32, buffer, buckets, writers, sample_writer);
            }
        },
    )
    .expect("failed");

    sample_writer.flush()?;
    Ok(())
}

/// 准备全部样本列表并写入 `sample_file.map`
fn prepare_sample_tasks(args: &Args) -> Result<Vec<(usize, OptionPair<PathBuf>)>> {
    let file_path = args.chunk_dir.join("sample_file.map");
    let mut file_writer = create_sample_file(&file_path);
    let mut file_index = get_lastest_file_index(&file_path)?;

    let chunk_size = if args.paired_end_processing { 2 } else { 1 };
    let files = args.input_files.chunks(chunk_size).collect::<Vec<_>>();

    let mut tasks = Vec::with_capacity(files.len());
    for file_pair in files {
        file_index += 1;
        let path_pair = OptionPair::from_slice(file_pair);
        writeln!(
            file_writer,
            "{}\t{}",
            file_index,
            path_pair.reduce_str(",", |a| a.to_str().unwrap().to_string())
        )?;
        tasks.push((file_index, path_pair));
    }
    file_writer.flush()?;
    Ok(tasks)
}

pub fn run(args: Args) -> Result<()> {
    let args = args.process_input_files()?;
    let options_filename = &args.database.join("opts.k2d");
    let idx_opts = IndexOptions::read_index_options(options_filename)?;

    if args.paired_end_processing && args.input_files.len() % 2 != 0 {
        // 验证文件列表是否为偶数个
        return Err(Error::new(
            ErrorKind::InvalidInput,
            "Paired-end processing requires an even number of input files.",
        ));
    }
    let hash_config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))?;

    println!("{:?}", hash_config);
    if hash_config.hash_capacity == 0 {
        panic!("`hash_capacity` can't be zero!");
    }
    println!("splitr start...");
    let file_num_limit = get_file_limit();
    if hash_config.partition >= file_num_limit {
        eprintln!(
            "file num limit {:?}, need: {:?}",
            file_num_limit, hash_config.partition
        );
        set_fd_limit(hash_config.partition as u64 + 1)
            .expect("Failed to set file descriptor limit, please run this operation with administrative/root privileges.");
        // panic!("Exceeds File Number Limit");
    }

    let meros = idx_opts.as_meros();
    let start = Instant::now();
    let partition = hash_config.partition;
    let writers: Vec<Mutex<BufWriter<fs::File>>> =
        init_chunk_writers(&args, partition, hash_config.hash_capacity)
            .into_iter()
            .map(Mutex::new)
            .collect();

    let tasks = prepare_sample_tasks(&args)?;
    let max_concurrent_samples = if tasks.len() > 1 && args.num_threads >= 6 {
        (args.num_threads / 3).clamp(1, 4).min(tasks.len())
    } else {
        1
    };
    let threads_per_sample = (args.num_threads / max_concurrent_samples).max(3);

    if max_concurrent_samples > 1 {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(max_concurrent_samples)
            .build()
            .map_err(|e| Error::new(ErrorKind::Other, e))?;

        pool.install(|| {
            tasks
                .into_par_iter()
                .try_for_each(|(file_index, path_pair)| -> Result<()> {
                    let mut sample_writer = create_sample_file(
                        args.chunk_dir.join(format!("sample_id_{}.map", file_index)),
                    );
                    let score = args.minimum_quality_score;
                    let mut reader = FastxReader::from_paths(path_pair, file_index, score)?;
                    process_fastx_file(
                        threads_per_sample,
                        meros,
                        hash_config,
                        file_index,
                        &mut reader,
                        &writers,
                        &mut sample_writer,
                    )
                })
        })?;
    } else {
        for (file_index, path_pair) in tasks {
            let mut sample_writer =
                create_sample_file(args.chunk_dir.join(format!("sample_id_{}.map", file_index)));
            let score = args.minimum_quality_score;
            let mut reader = FastxReader::from_paths(path_pair, file_index, score)?;
            process_fastx_file(
                args.num_threads,
                meros,
                hash_config,
                file_index,
                &mut reader,
                &writers,
                &mut sample_writer,
            )?;
        }
    }

    for w in &writers {
        w.lock().unwrap().flush()?;
    }

    let duration = start.elapsed();
    println!("splitr took: {:?}", duration);

    Ok(())
}

#[allow(dead_code)]
fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Application error: {}", e);
    }
}
