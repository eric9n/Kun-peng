use clap::Parser;
use kun_peng::classify::classify_and_write_hit_string;
use kun_peng::compact_hash::{CHTable, Compact, FastDivider, HashConfig, Row};
use kun_peng::readcounts::TaxonCounters;
use kun_peng::report::report_kraken_style;
use kun_peng::taxonomy::Taxonomy;
use kun_peng::utils::{create_sample_file, find_and_sort_files, get_lastest_file_index};
use kun_peng::IndexOptions;
use seqkmer::{
    read_parallel_ref, BaseRef, FastxReader, Meros, MinimizerIterator, OptionPair, Reader,
};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::io::{Error, ErrorKind, Result};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser, Debug, Clone)]
#[clap(
    version,
    about = "Directly load all hash tables for classification annotation",
    long_about = "Directly load all hash tables for classification annotation"
)]
pub struct Args {
    /// database hash chunk directory and other files
    #[arg(long = "db", required = true)]
    pub database: PathBuf,

    /// File path for outputting normal Kraken output.
    #[clap(long = "output-dir", value_parser)]
    pub output_dir: Option<PathBuf>,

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

    /// Confidence score threshold.
    #[clap(
        short = 'T',
        long = "confidence-threshold",
        value_parser,
        default_value_t = 0.0
    )]
    pub confidence_threshold: f64,

    /// In comb. w/ -R, provide minimizer information in report
    #[clap(short = 'K', long, value_parser, default_value_t = false)]
    pub report_kmer_data: bool,

    /// In comb. w/ -R, report taxa w/ 0 count
    #[clap(short = 'z', long, value_parser, default_value_t = false)]
    pub report_zero_counts: bool,

    /// The minimum number of hit groups needed for a call.
    #[clap(
        short = 'g',
        long = "minimum-hit-groups",
        value_parser,
        default_value_t = 2
    )]
    pub minimum_hit_groups: usize,

    /// The number of threads to use.
    #[clap(short = 'p', long = "num-threads", value_parser, default_value_t = num_cpus::get())]
    pub num_threads: usize,

    /// A list of input file paths (FASTA/FASTQ) to be processed by the classify program.
    /// Supports fasta or fastq format files (e.g., .fasta, .fastq) and gzip compressed files (e.g., .fasta.gz, .fastq.gz).
    // #[clap(short = 'F', long = "files")]
    pub input_files: Vec<String>,
}

fn process_seq(
    rows: &mut Vec<Row>,
    m_iter: &mut MinimizerIterator,
    hash_config: &HashConfig,
    chunk_div: &FastDivider,
    chtable: &CHTable,
    offset: usize,
) -> usize {
    const PREFETCH_DIST: usize = 8;
    let value_bits = hash_config.value_bits;
    let mut ring: [(usize, usize, u32, usize); PREFETCH_DIST] = [(0, 0, 0, 0); PREFETCH_DIST];
    let mut head = 0usize;
    let mut count = 0usize;

    for (sort, hash_key) in m_iter.by_ref() {
        let (idx, compacted) = hash_config.compact(hash_key);
        let (partition_index, index) = chunk_div.div_rem(idx as u64);
        let partition_index = partition_index as usize;
        let index = index as usize;

        chtable.prefetch_page_index(index, partition_index);

        if count == PREFETCH_DIST {
            let (p_sort, p_part, p_comp, p_idx) = ring[head];
            let taxid = chtable.get_from_page(p_idx, p_comp, p_part);
            if taxid > 0 {
                let high = u32::combined(p_comp, taxid, value_bits);
                let row = Row::new(high, 0, p_sort as u32 + 1 + offset as u32);
                rows.push(row);
            }
            ring[head] = (sort, partition_index, compacted, index);
            head = (head + 1) & (PREFETCH_DIST - 1);
        } else {
            ring[(head + count) & (PREFETCH_DIST - 1)] = (sort, partition_index, compacted, index);
            count += 1;
        }
    }

    for i in 0..count {
        let (p_sort, p_part, p_comp, p_idx) = ring[(head + i) & (PREFETCH_DIST - 1)];
        let taxid = chtable.get_from_page(p_idx, p_comp, p_part);
        if taxid > 0 {
            let high = u32::combined(p_comp, taxid, value_bits);
            let row = Row::new(high, 0, p_sort as u32 + 1 + offset as u32);
            rows.push(row);
        }
    }
    m_iter.size + offset
}

fn process_record(
    marker: &mut BaseRef<'_, MinimizerIterator<'_>>,
    args: &Args,
    taxonomy: &Taxonomy,
    chtable: &CHTable,
    hash_config: &HashConfig,
    chunk_div: &FastDivider,
    rows: &mut Vec<Row>,
    hit_buf: &mut String,
    counts: &mut Vec<(u32, u64)>,
    local_taxon_counts: &mut TaxonCounters,
    buffer: &mut String,
) -> bool {
    rows.clear();
    match &mut marker.body {
        OptionPair::Single(m_iter) => {
            process_seq(rows, m_iter, hash_config, chunk_div, chtable, 0);
        }
        OptionPair::Pair(m_iter1, m_iter2) => {
            let offset = process_seq(rows, m_iter1, hash_config, chunk_div, chtable, 0);
            process_seq(rows, m_iter2, hash_config, chunk_div, chtable, offset);
        }
    }

    let range = marker.range();
    let (status, ext_call, classified) = classify_and_write_hit_string(
        rows,
        &range,
        taxonomy,
        args.confidence_threshold,
        args.minimum_hit_groups,
        hash_config.value_mask,
        args.report_kmer_data,
        counts,
        local_taxon_counts,
        hit_buf,
    );

    match &marker.body {
        OptionPair::Single(m_iter) => {
            let _ = writeln!(
                buffer,
                "{}\t{}\t{}\t{}\t{}",
                status,
                marker.header.id,
                ext_call,
                m_iter.seq_size(),
                hit_buf
            );
        }
        OptionPair::Pair(m_iter1, m_iter2) => {
            let _ = writeln!(
                buffer,
                "{}\t{}\t{}\t{}|{}\t{}",
                status,
                marker.header.id,
                ext_call,
                m_iter1.seq_size(),
                m_iter2.seq_size(),
                hit_buf
            );
        }
    }
    classified
}

fn process_fastx_file<R>(
    args: &Args,
    meros: Meros,
    hash_config: HashConfig,
    file_index: usize,
    reader: &mut R,
    chtable: &CHTable,
    taxonomy: &Taxonomy,
    total_taxon_counts: &mut TaxonCounters,
) -> io::Result<(usize, usize)>
where
    R: Reader,
{
    let mut writer: Box<dyn Write + Send> = match &args.output_dir {
        Some(ref file_path) => {
            let filename = file_path.join(format!("output_{}.txt", file_index));
            let file = File::create(filename)?;
            Box::new(BufWriter::with_capacity(64 * 1024, file)) as Box<dyn Write + Send>
        }
        None => Box::new(BufWriter::with_capacity(64 * 1024, io::stdout())) as Box<dyn Write + Send>,
    };

    let mut sample_taxon_counts = TaxonCounters::new();
    let mut thread_sequences: usize = 0;
    let mut thread_classified: usize = 0;
    let chunk_div = FastDivider::new(hash_config.hash_capacity as u64);

    let _ = read_parallel_ref(
        reader,
        args.num_threads,
        &meros,
        |seqs| {
            let mut buffer = String::with_capacity(seqs.len() * 64);
            let mut rows: Vec<Row> = Vec::with_capacity(256);
            let mut hit_buf = String::with_capacity(256);
            let mut counts: Vec<(u32, u64)> = Vec::with_capacity(16);
            let mut local_taxon_counts = TaxonCounters::new();
            let mut local_seqs: usize = 0;
            let mut local_classified: usize = 0;

            for record in seqs {
                local_seqs += 1;
                if process_record(
                    record,
                    args,
                    taxonomy,
                    chtable,
                    &hash_config,
                    &chunk_div,
                    &mut rows,
                    &mut hit_buf,
                    &mut counts,
                    &mut local_taxon_counts,
                    &mut buffer,
                ) {
                    local_classified += 1;
                }
            }

            (buffer, local_taxon_counts, local_seqs, local_classified)
        },
        |dataset| {
            while let Some(data) = dataset.next() {
                let (res, local_taxon_counts, local_seqs, local_classified) = data.unwrap();
                writer
                    .write_all(res.as_bytes())
                    .expect("Failed to write date to file");
                thread_sequences += local_seqs;
                thread_classified += local_classified;
                for (key, value) in local_taxon_counts {
                    sample_taxon_counts
                        .entry(key)
                        .or_default()
                        .merge(&value)
                        .unwrap();
                }
            }
        },
    );
    writer.flush()?;

    for (key, value) in &sample_taxon_counts {
        total_taxon_counts
            .entry(*key)
            .or_default()
            .merge(value)
            .unwrap();
    }

    if let Some(output) = &args.output_dir {
        let filename = output.join(format!("output_{}.kreport2", file_index));
        report_kraken_style(
            filename,
            args.report_zero_counts,
            args.report_kmer_data,
            &taxonomy,
            &sample_taxon_counts,
            thread_sequences as u64,
            (thread_sequences - thread_classified) as u64,
        )?;
    }

    Ok((thread_sequences, thread_sequences - thread_classified))
}

fn process_files(
    args: Args,
    meros: Meros,
    hash_config: HashConfig,
    chtable: &CHTable,
    taxonomy: &Taxonomy,
) -> Result<()> {
    let (mut file_index, mut file_writer) = if let Some(out_dir) = &args.output_dir {
        let file_path = out_dir.join("sample_file.map");
        let file_writer = create_sample_file(&file_path);
        let file_index = get_lastest_file_index(&file_path)?;
        (
            file_index,
            Box::new(BufWriter::new(file_writer)) as Box<dyn Write + Send>,
        )
    } else {
        (
            0,
            Box::new(BufWriter::new(io::stdout())) as Box<dyn Write + Send>,
        )
    };

    let mut process_funcs = |files: Vec<&[String]>| -> Result<()> {
        let file_bits = (((files.len() + file_index) as f64).log2().ceil() as usize).max(1);
        if file_bits > hash_config.value_bits {
            panic!("The number of files is too large to process.");
        }

        let mut total_taxon_counts = TaxonCounters::new();
        let mut total_seqs: usize = 0;
        let mut total_unclassified: usize = 0;
        for file_pair in files {
            file_index += 1;

            writeln!(file_writer, "{}\t{}", file_index, file_pair.join(","))?;
            file_writer.flush().unwrap();

            let score = args.minimum_quality_score;
            let paths = OptionPair::from_slice(file_pair);
            let mut reader = FastxReader::from_paths(paths, file_index, score)?;
            // let mut reader = create_reader(file_pair, file_index, score)?;
            let (thread_sequences, thread_unclassified) = process_fastx_file(
                &args,
                meros,
                hash_config,
                file_index,
                &mut reader,
                chtable,
                taxonomy,
                &mut total_taxon_counts,
            )?;
            total_seqs += thread_sequences;
            total_unclassified += thread_unclassified;
        }
        if let Some(output) = &args.output_dir {
            let filename = output.join("output.kreport2");
            report_kraken_style(
                filename,
                args.report_zero_counts,
                args.report_kmer_data,
                &taxonomy,
                &total_taxon_counts,
                total_seqs as u64,
                total_unclassified as u64,
            )?;
        }

        Ok(())
    };

    if args.paired_end_processing {
        // 处理成对的文件
        let files = args.input_files.chunks(2).collect();
        process_funcs(files)?;
    } else {
        let files = args.input_files.chunks(1).collect();
        process_funcs(files)?;
    }

    Ok(())
}

pub fn run(args: Args) -> Result<()> {
    let options_filename = &args.database.join("opts.k2d");
    let idx_opts = IndexOptions::read_index_options(options_filename)?;

    if args.paired_end_processing && args.input_files.len() % 2 != 0 {
        // 验证文件列表是否为偶数个
        return Err(Error::new(
            ErrorKind::InvalidInput,
            "Paired-end processing requires an even number of input files.",
        ));
    }

    let taxonomy_filename = args.database.join("taxo.k2d");
    let taxo = Taxonomy::from_file(taxonomy_filename)?;

    let hash_config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))?;

    println!("{:?}", hash_config);
    if hash_config.hash_capacity == 0 {
        panic!("`hash_capacity` can't be zero!");
    }
    println!("classify start...");
    let start = Instant::now();
    let meros = idx_opts.as_meros();
    let hash_files = find_and_sort_files(&args.database, "hash", ".k2d", true)?;
    let chtable = CHTable::from_hash_files(hash_config, &hash_files)?;

    process_files(args, meros, hash_config, &chtable, &taxo)?;
    let duration = start.elapsed();
    println!("classify took: {:?}", duration);
    Ok(())
}

#[allow(dead_code)]
fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Application error: {}", e);
    }
}
