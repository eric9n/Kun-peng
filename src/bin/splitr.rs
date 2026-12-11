use clap::Parser;
use kun_peng::compact_hash::{FastDivider, HashConfig, Slot};
use kun_peng::utils::{
    create_partition_files, create_partition_writers, create_sample_file, get_file_limit,
    get_lastest_file_index, set_fd_limit,
};
use kun_peng::IndexOptions;
use seqkmer::{read_parallel_ref, FastxReader, Meros, MinimizerIterator, OptionPair, Reader};
use std::fmt::Write as FmtWrite;
use std::fs;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Error, ErrorKind, Result, Write};
use std::path::PathBuf;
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

/// 处理record，直接按分区预分桶写入
fn process_record(
    buckets: &mut [Vec<Slot<u64>>],
    marker: &mut MinimizerIterator,
    hash_config: &HashConfig,
    chunk_div: &FastDivider,
    seq_id: u64,
    idx_bits: usize,
    offset: usize,
) -> usize {
    let mut count = 0usize;
    for (sort, hash_key) in marker {
        let mut slot = hash_config.slot_u64(hash_key, seq_id);
        let seq_sort = sort + offset;
        let (partition_index, rem) = chunk_div.div_rem(slot.idx as u64);

        slot.idx = (seq_sort << idx_bits) | (rem as usize);
        if let Some(bucket) = buckets.get_mut(partition_index as usize) {
            bucket.push(slot);
        }
        count += 1;
    }
    offset + count
}

fn write_data_to_file(
    k2_map: String,
    buckets: Vec<Vec<Slot<u64>>>,
    writers: &mut Vec<BufWriter<fs::File>>,
    slot_size: usize,
    sample_writer: &mut BufWriter<fs::File>,
) {
    for (partition_index, bucket) in buckets.into_iter().enumerate() {
        if bucket.is_empty() {
            continue;
        }
        if let Some(writer) = writers.get_mut(partition_index) {
            let bytes = unsafe {
                std::slice::from_raw_parts(
                    bucket.as_ptr() as *const u8,
                    bucket.len() * slot_size,
                )
            };
            writer.write_all(bytes).unwrap();
        }
    }

    sample_writer.write_all(k2_map.as_bytes()).unwrap();
}

fn process_fastx_file<R>(
    args: &Args,
    meros: Meros,
    hash_config: HashConfig,
    file_index: usize,
    reader: &mut R,
    writers: &mut Vec<BufWriter<fs::File>>,
    sample_writer: &mut BufWriter<fs::File>,
) -> Result<()>
where
    R: Reader,
{
    let chunk_size = hash_config.hash_capacity;
    let chunk_div = FastDivider::new(chunk_size as u64);
    let partition = hash_config.partition;
    let idx_bits = ((chunk_size as f64).log2().ceil() as usize).max(1);
    let slot_size = std::mem::size_of::<Slot<u64>>();

    read_parallel_ref(
        reader,
        args.num_threads as usize,
        &meros,
        |seqs| {
            let mut buffer = String::with_capacity(seqs.len() * 48);
            let mut buckets: Vec<Vec<Slot<u64>>> = (0..partition).map(|_| Vec::new()).collect();
            for seq in seqs {
                let header = &seq.header;
                let index = header.reads_index;
                let dna_id = header.id.trim();
                let seq_id = (file_index << 32 | index) as u64;

                let mut offset = 0usize;
                seq.body.apply_mut(|m_iter| {
                    offset = process_record(
                        &mut buckets,
                        m_iter,
                        &hash_config,
                        &chunk_div,
                        seq_id,
                        idx_bits,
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
                write_data_to_file(buffer, buckets, writers, slot_size, sample_writer);
            }
        },
    )
    .expect("failed");

    Ok(())
}

/// 处理样本文件
fn process_files<F>(args: &Args, hash_config: HashConfig, mut action: F) -> Result<()>
where
    F: FnMut(usize, OptionPair<PathBuf>) -> Result<()>,
{
    let file_path = args.chunk_dir.join("sample_file.map");
    let mut file_writer = create_sample_file(&file_path);
    let mut file_index = get_lastest_file_index(&file_path)?;

    let chunk_size = if args.paired_end_processing {
        2
    } else {
        1
    };
    let files = args.input_files.chunks(chunk_size).collect::<Vec<_>>();

    let file_bits = (((files.len() + file_index) as f64).log2().ceil() as usize).max(1);
    if file_bits > hash_config.value_bits {
        panic!("The number of files is too large to process.");
    }

    for file_pair in files {
        file_index += 1;
        let path_pair = OptionPair::from_slice(file_pair);
        writeln!(
            file_writer,
            "{}\t{}",
            file_index,
            path_pair.reduce_str(",", |a| a.to_str().unwrap().to_string())
        )?;
        file_writer.flush().unwrap();

        action(file_index, path_pair)?;
    }

    Ok(())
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
    let mut writers: Vec<BufWriter<fs::File>> =
        init_chunk_writers(&args, partition, hash_config.hash_capacity);

    process_files(&args, hash_config, |file_index, path_pair| {
        let mut sample_writer =
            create_sample_file(args.chunk_dir.join(format!("sample_id_{}.map", file_index)));

        let score = args.minimum_quality_score;
        let mut reader = FastxReader::from_paths(path_pair, file_index, score)?;
        process_fastx_file(
            &args,
            meros,
            hash_config,
            file_index,
            &mut reader,
            &mut writers,
            &mut sample_writer,
        )
        .expect("process fastx file error");
        Ok(())
    })?;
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
