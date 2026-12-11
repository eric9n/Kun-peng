use clap::Parser;
use kun_peng::classify::classify_and_write_hit_string;
use kun_peng::compact_hash::{HashConfig, Row};
use kun_peng::readcounts::TaxonCounters;
use kun_peng::report::report_kraken_style;
use kun_peng::taxonomy::Taxonomy;
use kun_peng::utils::{find_and_trans_bin_files, find_and_trans_files, open_file};
use rayon::prelude::*;
use seqkmer::{trim_pair_info, OptionPair};
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::fs::{create_dir_all, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Result, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

struct SeqMeta {
    dna_id: String,
    seq_size: String,
    kmer_count1: usize,
    kmer_count2: Option<usize>,
}

/// Dense `Vec`-backed lookup table for `sample_id_*.map` (eliminates SipHash HashMap overhead
/// for 100k–10M sequential read IDs).
struct DenseSeqMap {
    items: Vec<Option<SeqMeta>>,
    count: usize,
}

impl DenseSeqMap {
    #[inline]
    fn get(&self, id: u32) -> Option<&SeqMeta> {
        self.items.get(id as usize).and_then(|o| o.as_ref())
    }

    #[inline]
    fn len(&self) -> usize {
        self.count
    }
}

fn read_id_to_seq_map_dense<P: AsRef<Path>>(filename: P) -> Result<DenseSeqMap> {
    let file = open_file(filename)?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);
    let mut items: Vec<Option<SeqMeta>> = Vec::new();
    let mut count = 0usize;
    let mut line = String::with_capacity(256);

    while reader.read_line(&mut line)? != 0 {
        let trimmed = line.trim();
        if !trimmed.is_empty() {
            let mut parts = trimmed.splitn(4, '\t');
            if let (Some(p0), Some(p1), Some(p2), Some(p3)) =
                (parts.next(), parts.next(), parts.next(), parts.next())
            {
                if let Ok(id) = p0.parse::<usize>() {
                    let mut count_parts = p3.split('|');
                    if let Some(c1_str) = count_parts.next() {
                        if let Ok(kmer_count1) = c1_str.parse::<usize>() {
                            let kmer_count2 = count_parts
                                .next()
                                .and_then(|s| s.parse::<usize>().ok());
                            if id >= items.len() {
                                items.resize_with(id + 1, || None);
                            }
                            if items[id].is_none() {
                                count += 1;
                            }
                            items[id] = Some(SeqMeta {
                                dna_id: trim_pair_info(p1).to_string(),
                                seq_size: p2.to_string(),
                                kmer_count1,
                                kmer_count2,
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }

    Ok(DenseSeqMap { items, count })
}

#[allow(dead_code)]
pub fn read_id_to_seq_map<P: AsRef<Path>>(
    filename: P,
) -> Result<HashMap<u32, (String, String, usize, Option<usize>)>> {
    let dense = read_id_to_seq_map_dense(filename)?;
    let mut id_map = HashMap::with_capacity(dense.len());
    for (id, meta_opt) in dense.items.into_iter().enumerate() {
        if let Some(m) = meta_opt {
            id_map.insert(id as u32, (m.dna_id, m.seq_size, m.kmer_count1, m.kmer_count2));
        }
    }
    Ok(id_map)
}

#[derive(Parser, Debug, Clone)]
#[clap(
    version,
    about = "resolve taxonomy tree",
    long_about = "resolve taxonomy tree"
)]
pub struct Args {
    /// database hash chunk directory and other files
    #[arg(long = "db", required = true)]
    pub database: PathBuf,

    /// chunk directory
    #[clap(long, value_parser, required = true)]
    pub chunk_dir: PathBuf,

    /// File path for outputting normal Kraken output.
    #[clap(long = "output-dir", value_parser)]
    pub output_dir: Option<PathBuf>,

    /// The number of threads to use.
    #[clap(short = 'p', long = "num-threads", value_parser, default_value_t = num_cpus::get())]
    pub num_threads: usize,

    // /// output file contains all unclassified sequence
    // #[clap(long, value_parser, default_value_t = false)]
    // pub full_output: bool,
    /// Confidence score threshold, default is 0.0.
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
}

/// Read an entire `.bin` shard directly into a contiguous `Vec<Row>` without any per-read
/// `HashMap` or `Vec<Row>` heap allocations.
fn read_rows_vec_from_file<P: AsRef<Path>>(file_path: P) -> io::Result<Vec<Row>> {
    let mut file = File::open(file_path)?;
    let file_len = file.metadata()?.len() as usize;
    let row_size = std::mem::size_of::<Row>();
    let num_rows = file_len / row_size;
    if num_rows == 0 {
        return Ok(Vec::new());
    }

    let mut rows = vec![Row::new(0, 0, 0); num_rows];
    let byte_slice = unsafe {
        std::slice::from_raw_parts_mut(rows.as_mut_ptr() as *mut u8, num_rows * row_size)
    };
    file.read_exact(byte_slice)?;
    Ok(rows)
}

fn process_batch<P: AsRef<Path> + Sync>(
    sample_files: &Vec<P>,
    args: &Args,
    taxonomy: &Taxonomy,
    id_map: &DenseSeqMap,
    writer: &mut Box<dyn Write + Send>,
    value_mask: usize,
) -> Result<(TaxonCounters, usize)> {
    let confidence_threshold = args.confidence_threshold;
    let minimum_hit_groups = args.minimum_hit_groups;
    let report_kmer_data = args.report_kmer_data;

    let mut total_classified: usize = 0;
    let mut sample_taxon_counts = TaxonCounters::new();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.num_threads.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;

    // Each `.bin` file contains a disjoint partition of `seq_id` (`seq_id % batch_size`),
    // so we can read, sort-by-(seq_id, kmer_id), and classify all `.bin` files in parallel!
    let per_file_results: Vec<io::Result<(String, TaxonCounters, usize)>> = pool.install(|| {
        sample_files
            .par_iter()
            .map(|sample_file| {
                let mut rows = read_rows_vec_from_file(sample_file)?;
                if rows.is_empty() {
                    return Ok((String::new(), TaxonCounters::new(), 0));
                }

                // One contiguous sort groups all hits by `seq_id` AND sorts each read's hits by `kmer_id`
                rows.par_sort_unstable_by_key(|r| ((r.seq_id as u64) << 32) | (r.kmer_id as u64));

                // Find contiguous `(start, end)` spans for each unique `seq_id`
                let mut spans: Vec<(usize, usize)> = Vec::new();
                let mut start = 0usize;
                while start < rows.len() {
                    let sid = rows[start].seq_id;
                    let mut end = start + 1;
                    while end < rows.len() && rows[end].seq_id == sid {
                        end += 1;
                    }
                    spans.push((start, end));
                    start = end;
                }

                // Process spans in parallel chunks with batch-local accumulators
                let sub_results: Vec<(String, TaxonCounters, usize)> = spans
                    .par_chunks(512)
                    .map(|span_chunk| {
                        let mut output_buf = String::with_capacity(span_chunk.len() * 64);
                        let mut hit_buf = String::with_capacity(256);
                        let mut counts: Vec<(u32, u64)> = Vec::with_capacity(16);
                        let mut local_taxon_counts = TaxonCounters::new();
                        let mut local_classified = 0usize;

                        for &(s, e) in span_chunk {
                            let read_rows = &rows[s..e];
                            let k = read_rows[0].seq_id;
                            if let Some(item) = id_map.get(k) {
                                let range = OptionPair::from((
                                    (0, item.kmer_count1),
                                    item.kmer_count2
                                        .map(|size| (item.kmer_count1, size + item.kmer_count1)),
                                ));
                                let (status, ext_call, classified) = classify_and_write_hit_string(
                                    read_rows,
                                    &range,
                                    taxonomy,
                                    confidence_threshold,
                                    minimum_hit_groups,
                                    value_mask,
                                    report_kmer_data,
                                    &mut counts,
                                    &mut local_taxon_counts,
                                    &mut hit_buf,
                                );
                                if classified {
                                    local_classified += 1;
                                }
                                let _ = writeln!(
                                    output_buf,
                                    "{}\t{}\t{}\t{}\t{}",
                                    status, item.dna_id, ext_call, item.seq_size, hit_buf
                                );
                            } else {
                                eprintln!("can't find {} in sample_id map file", k);
                            }
                        }

                        (output_buf, local_taxon_counts, local_classified)
                    })
                    .collect();

                let total_out_bytes: usize = sub_results.iter().map(|r| r.0.len()).sum();
                let mut merged_out = String::with_capacity(total_out_bytes);
                let mut merged_counts = TaxonCounters::new();
                let mut merged_classified = 0usize;
                for (ob, lc, cl) in sub_results {
                    merged_out.push_str(&ob);
                    merged_classified += cl;
                    for (key, value) in lc {
                        merged_counts
                            .entry(key)
                            .or_default()
                            .merge(&value)
                            .unwrap();
                    }
                }

                Ok((merged_out, merged_counts, merged_classified))
            })
            .collect()
    });

    for res in per_file_results {
        let (output_buf, local_taxon_counts, local_classified) = res?;
        if !output_buf.is_empty() {
            writer.write_all(output_buf.as_bytes())?;
        }
        total_classified += local_classified;
        for (key, value) in local_taxon_counts {
            sample_taxon_counts
                .entry(key)
                .or_default()
                .merge(&value)
                .unwrap();
        }
    }
    writer.flush()?;

    Ok((sample_taxon_counts, total_classified))
}

pub fn run(args: Args) -> Result<()> {
    let k2d_dir = &args.database;
    let taxonomy_filename = k2d_dir.join("taxo.k2d");
    let taxo = Taxonomy::from_file(taxonomy_filename)?;

    let sample_files = find_and_trans_bin_files(&args.chunk_dir, "sample_file", ".bin", false)?;
    let sample_id_files = find_and_trans_files(&args.chunk_dir, "sample_id", ".map", false)?;

    // let partition = sample_files.len();
    let hash_config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))?;
    let value_mask = hash_config.value_mask;

    let mut total_taxon_counts = TaxonCounters::new();
    let mut total_seqs = 0;
    let mut total_unclassified = 0;

    if let Some(output) = &args.output_dir {
        create_dir_all(output)?;
    }

    // 开始计时
    let start = Instant::now();
    println!("resolve start...");

    for (i, sam_files) in &sample_files {
        let sample_id_map = read_id_to_seq_map_dense(&sample_id_files[i])?;

        let thread_sequences = sample_id_map.len();
        let mut writer: Box<dyn Write + Send> = match &args.output_dir {
            Some(ref file_path) => {
                let filename = file_path.join(format!("output_{}.txt", i));
                let file = File::create(filename)?;
                Box::new(BufWriter::with_capacity(64 * 1024, file)) as Box<dyn Write + Send>
            }
            None => Box::new(BufWriter::with_capacity(64 * 1024, io::stdout())) as Box<dyn Write + Send>,
        };
        let (sample_taxon_counts, thread_classified) = process_batch::<PathBuf>(
            sam_files,
            &args,
            &taxo,
            &sample_id_map,
            &mut writer,
            value_mask,
        )?;

        for (key, value) in &sample_taxon_counts {
            total_taxon_counts
                .entry(*key)
                .or_default()
                .merge(value)
                .unwrap();
        }
        if let Some(output) = &args.output_dir {
            let filename = output.join(format!("output_{}.kreport2", i));
            report_kraken_style(
                filename,
                args.report_zero_counts,
                args.report_kmer_data,
                &taxo,
                &sample_taxon_counts,
                thread_sequences as u64,
                (thread_sequences - thread_classified) as u64,
            )?;
        }

        total_seqs += thread_sequences;
        total_unclassified += thread_sequences - thread_classified;
    }

    if let Some(output) = &args.output_dir {
        if !sample_files.is_empty() {
            let min = &sample_files.keys().min().cloned().unwrap();
            let max = &sample_files.keys().max().cloned().unwrap();

            if max > min {
                let filename = output.join(format!("output_{}-{}.kreport2", min, max));
                report_kraken_style(
                    filename,
                    args.report_zero_counts,
                    args.report_kmer_data,
                    &taxo,
                    &total_taxon_counts,
                    total_seqs as u64,
                    total_unclassified as u64,
                )?;
            }

            let source_sample_file = args.chunk_dir.join("sample_file.map");
            let to_sample_file = output.join("sample_file.txt");
            std::fs::copy(source_sample_file, to_sample_file)?;
        };
    }

    // 计算持续时间
    let duration = start.elapsed();
    // 打印运行时间
    println!("resolve took: {:?}", duration);

    for (_, sam_files) in &sample_files {
        for sample_file in sam_files {
            let _ = std::fs::remove_file(sample_file);
        }
    }

    for (_, sample_file) in sample_id_files {
        let _ = std::fs::remove_file(sample_file);
    }
    // let source_sample_file = args.chunk_dir.join("sample_file.map");
    // let _ = std::fs::remove_file(source_sample_file);
    Ok(())
}

#[allow(dead_code)]
fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Application error: {}", e);
    }
}
