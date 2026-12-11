use clap::Parser;
use kun_peng::classify::classify_and_write_hit_string;
use kun_peng::compact_hash::{HashConfig, Row};
use kun_peng::readcounts::TaxonCounters;
use kun_peng::report::report_kraken_style;
use kun_peng::taxonomy::Taxonomy;
use kun_peng::utils::{find_and_trans_bin_files, find_and_trans_files};
use rayon::prelude::*;
use seqkmer::{trim_pair_info_str, OptionPair};
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::fs::{create_dir_all, File};
use std::io::{self, BufWriter, Read, Result, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Instant;

const NO_SECOND_MATE: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct SeqMeta {
    dna_id_off: u32,
    dna_id_len: u16,
    seq_size_off: u32,
    seq_size_len: u16,
    kmer_count1: u32,
    kmer_count2: u32, // NO_SECOND_MATE means single-end
}

/// Zero-per-read-allocation lookup table for `sample_id_*.map`.
/// Holds the entire file in one flat `Vec<u8>` and indexes into it via `(offset, len)`,
/// turning 40M+ `String` malloc/free calls into 2 contiguous allocations.
struct DenseSeqMap {
    raw: Vec<u8>,
    items: Vec<Option<SeqMeta>>,
    count: usize,
}

impl DenseSeqMap {
    #[inline]
    fn get(&self, id: u32) -> Option<SeqMeta> {
        self.items.get(id as usize).copied().flatten()
    }

    #[inline]
    fn dna_id(&self, m: SeqMeta) -> &str {
        let s = m.dna_id_off as usize;
        let e = s + m.dna_id_len as usize;
        unsafe { std::str::from_utf8_unchecked(&self.raw[s..e]) }
    }

    #[inline]
    fn seq_size(&self, m: SeqMeta) -> &str {
        let s = m.seq_size_off as usize;
        let e = s + m.seq_size_len as usize;
        unsafe { std::str::from_utf8_unchecked(&self.raw[s..e]) }
    }

    #[inline]
    fn len(&self) -> usize {
        self.count
    }
}

#[inline]
fn parse_map_line(line: &str, base_ptr: usize) -> Option<(usize, SeqMeta)> {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return None;
    }
    let mut parts = trimmed.splitn(4, '\t');
    let (p0, p1, p2, p3) = (parts.next()?, parts.next()?, parts.next()?, parts.next()?);
    let id = p0.parse::<usize>().ok()?;
    let mut count_parts = p3.split('|');
    let kmer_count1 = count_parts.next()?.parse::<u32>().ok()?;
    let kmer_count2 = count_parts
        .next()
        .and_then(|s| s.parse::<u32>().ok())
        .unwrap_or(NO_SECOND_MATE);
    let dna_slice = trim_pair_info_str(p1);
    let dna_off = (dna_slice.as_ptr() as usize - base_ptr) as u32;
    let dna_len = dna_slice.len().min(u16::MAX as usize) as u16;
    let size_off = (p2.as_ptr() as usize - base_ptr) as u32;
    let size_len = p2.len().min(u16::MAX as usize) as u16;
    Some((
        id,
        SeqMeta {
            dna_id_off: dna_off,
            dna_id_len: dna_len,
            seq_size_off: size_off,
            seq_size_len: size_len,
            kmer_count1,
            kmer_count2,
        },
    ))
}

fn read_id_to_seq_map_dense<P: AsRef<Path>>(filename: P) -> Result<DenseSeqMap> {
    let raw = std::fs::read(filename)?;
    // Validate UTF-8 once up front so per-read slice access is guaranteed safe
    let text = std::str::from_utf8(&raw)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let base_ptr = text.as_ptr() as usize;

    // Parallel line parsing for large maps (>= 1 MiB); sequential for tiny maps
    if raw.len() >= 1024 * 1024 {
        let bytes = text.as_bytes();
        let n_chunks = rayon::current_num_threads().max(1);
        let approx = bytes.len() / n_chunks;
        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(n_chunks);
        let mut start = 0usize;
        for c in 0..n_chunks {
            if start >= bytes.len() {
                break;
            }
            let end = if c + 1 == n_chunks {
                bytes.len()
            } else {
                let mut pos = (start + approx).min(bytes.len());
                while pos < bytes.len() && bytes[pos] != b'\n' {
                    pos += 1;
                }
                if pos < bytes.len() {
                    pos + 1
                } else {
                    bytes.len()
                }
            };
            if end > start {
                ranges.push((start, end));
            }
            start = end;
        }

        let parsed: Vec<(usize, Vec<(usize, SeqMeta)>)> = ranges
            .par_iter()
            .map(|&(s, e)| {
                let slice = unsafe { std::str::from_utf8_unchecked(&bytes[s..e]) };
                let mut entries = Vec::with_capacity((e - s) / 36 + 16);
                let mut max_id = 0usize;
                for line in slice.lines() {
                    if let Some((id, meta)) = parse_map_line(line, base_ptr) {
                        if id > max_id {
                            max_id = id;
                        }
                        entries.push((id, meta));
                    }
                }
                (max_id, entries)
            })
            .collect();

        let global_max = parsed.iter().map(|(m, _)| *m).max().unwrap_or(0);
        let total_entries: usize = parsed.iter().map(|(_, v)| v.len()).sum();
        let mut items = vec![None; if total_entries > 0 { global_max + 1 } else { 0 }];
        let mut count = 0usize;
        for (_, entries) in parsed {
            for (id, meta) in entries {
                if items[id].is_none() {
                    count += 1;
                }
                items[id] = Some(meta);
            }
        }
        return Ok(DenseSeqMap { raw, items, count });
    }

    let mut items: Vec<Option<SeqMeta>> = Vec::new();
    let mut count = 0usize;
    for line in text.lines() {
        if let Some((id, meta)) = parse_map_line(line, base_ptr) {
            if id >= items.len() {
                items.resize(id + 1, None);
            }
            if items[id].is_none() {
                count += 1;
            }
            items[id] = Some(meta);
        }
    }

    Ok(DenseSeqMap { raw, items, count })
}

#[allow(dead_code)]
pub fn read_id_to_seq_map<P: AsRef<Path>>(
    filename: P,
) -> Result<HashMap<u32, (String, String, usize, Option<usize>)>> {
    let dense = read_id_to_seq_map_dense(filename)?;
    let mut id_map = HashMap::with_capacity(dense.len());
    for (id, meta_opt) in dense.items.iter().enumerate() {
        if let Some(m) = *meta_opt {
            let k2 = if m.kmer_count2 == NO_SECOND_MATE {
                None
            } else {
                Some(m.kmer_count2 as usize)
            };
            id_map.insert(
                id as u32,
                (
                    dense.dna_id(m).to_string(),
                    dense.seq_size(m).to_string(),
                    m.kmer_count1 as usize,
                    k2,
                ),
            );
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

/// Read an entire `.bin` shard directly into a contiguous `Vec<Row>`.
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

/// Group rows contiguously by `seq_id` in O(N) time using counting bucketing when `seq_id`s
/// are dense (the common case for `1..=N` read IDs), falling back to parallel sort if sparse.
fn group_rows_by_seq_id(mut rows: Vec<Row>) -> (Vec<Row>, Vec<(usize, usize)>) {
    let n = rows.len();
    if n == 0 {
        return (rows, Vec::new());
    }

    let mut min_sid = u32::MAX;
    let mut max_sid = 0u32;
    for r in &rows {
        if r.seq_id < min_sid {
            min_sid = r.seq_id;
        }
        if r.seq_id > max_sid {
            max_sid = r.seq_id;
        }
    }

    let range_len = (max_sid - min_sid) as usize + 1;
    // Use O(N) counting bucket when range is dense enough (avoids huge count array on sparse IDs)
    if n >= 2048 && range_len <= n.saturating_mul(4).saturating_add(65_536) {
        let mut counts = vec![0u32; range_len];
        for r in &rows {
            counts[(r.seq_id - min_sid) as usize] += 1;
        }

        let mut offsets = vec![0usize; range_len];
        let mut spans = Vec::new();
        let mut acc = 0usize;
        for i in 0..range_len {
            let c = counts[i] as usize;
            if c > 0 {
                offsets[i] = acc;
                spans.push((acc, acc + c));
                acc += c;
            }
        }

        let mut grouped = vec![Row::new(0, 0, 0); n];
        for r in rows {
            let b = (r.seq_id - min_sid) as usize;
            let dst = offsets[b];
            grouped[dst] = r;
            offsets[b] = dst + 1;
        }

        (grouped, spans)
    } else {
        rows.par_sort_unstable_by_key(|r| ((r.seq_id as u64) << 32) | (r.kmer_id as u64));
        let mut spans = Vec::new();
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
        (rows, spans)
    }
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

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.num_threads.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;

    // Stream formatted chunks to a background writer thread so multi-GB `output_*.txt`
    // writes overlap with CPU resolution instead of buffering the entire output in RAM.
    let (out_tx, out_rx) = mpsc::sync_channel::<String>(16);

    std::thread::scope(|s| -> Result<(TaxonCounters, usize)> {
        let writer_handle = s.spawn(move || -> io::Result<()> {
            for chunk_str in out_rx {
                if !chunk_str.is_empty() {
                    writer.write_all(chunk_str.as_bytes())?;
                }
            }
            writer.flush()
        });

        let per_file_results: Vec<io::Result<(TaxonCounters, usize)>> = pool.install(|| {
            sample_files
                .par_iter()
                .map(|sample_file| {
                    let raw_rows = read_rows_vec_from_file(sample_file)?;
                    if raw_rows.is_empty() {
                        return Ok((TaxonCounters::new(), 0));
                    }

                    let (grouped_rows, spans) = group_rows_by_seq_id(raw_rows);

                    // Per-thread fold + parallel tree reduce: allocates ~1 TaxonCounters per worker
                    // thread instead of thousands of per-chunk HLL+ HashMaps, eliminating massive
                    // HLL+ allocation and serial merge overhead under `-K`.
                    let (merged_counts, merged_classified) = spans
                        .par_chunks(2048)
                        .fold(
                            || {
                                (
                                    TaxonCounters::new(),
                                    0usize,
                                    String::with_capacity(256 * 1024),
                                    String::with_capacity(256),
                                    Vec::<Row>::with_capacity(64),
                                    Vec::<(u32, u64)>::with_capacity(16),
                                )
                            },
                            |(
                                mut local_taxon_counts,
                                mut local_classified,
                                mut output_buf,
                                mut hit_buf,
                                mut read_buf,
                                mut counts,
                            ),
                             span_chunk| {
                                for &(s_idx, e_idx) in span_chunk {
                                    read_buf.clear();
                                    read_buf.extend_from_slice(&grouped_rows[s_idx..e_idx]);
                                    if read_buf.len() > 1 {
                                        read_buf.sort_unstable_by_key(|r| r.kmer_id);
                                    }
                                    let k = read_buf[0].seq_id;
                                    if let Some(item) = id_map.get(k) {
                                        let k1 = item.kmer_count1 as usize;
                                        let range = OptionPair::from((
                                            (0, k1),
                                            if item.kmer_count2 == NO_SECOND_MATE {
                                                None
                                            } else {
                                                Some((k1, item.kmer_count2 as usize + k1))
                                            },
                                        ));
                                        let (status, ext_call, classified) =
                                            classify_and_write_hit_string(
                                                &read_buf,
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
                                            status,
                                            id_map.dna_id(item),
                                            ext_call,
                                            id_map.seq_size(item),
                                            hit_buf
                                        );
                                    } else {
                                        eprintln!("can't find {} in sample_id map file", k);
                                    }
                                }

                                if output_buf.len() >= 256 * 1024 {
                                    let flushed = std::mem::replace(
                                        &mut output_buf,
                                        String::with_capacity(256 * 1024),
                                    );
                                    let _ = out_tx.send(flushed);
                                }

                                (
                                    local_taxon_counts,
                                    local_classified,
                                    output_buf,
                                    hit_buf,
                                    read_buf,
                                    counts,
                                )
                            },
                        )
                        .map(|(lc, cl, output_buf, _, _, _)| {
                            if !output_buf.is_empty() {
                                let _ = out_tx.send(output_buf);
                            }
                            (lc, cl)
                        })
                        .reduce(
                            || (TaxonCounters::new(), 0usize),
                            |(mut a, ca), (b, cb)| {
                                for (key, value) in b {
                                    a.entry(key).or_default().merge(&value).unwrap();
                                }
                                (a, ca + cb)
                            },
                        );

                    Ok((merged_counts, merged_classified))
                })
                .collect()
        });

        drop(out_tx);
        let writer_res = writer_handle.join().unwrap_or_else(|_| {
            Err(io::Error::new(
                io::ErrorKind::Other,
                "resolve writer thread panicked",
            ))
        });

        let mut total_classified: usize = 0;
        let mut sample_taxon_counts = TaxonCounters::new();
        for res in per_file_results {
            let (local_taxon_counts, local_classified) = res?;
            total_classified += local_classified;
            for (key, value) in local_taxon_counts {
                sample_taxon_counts
                    .entry(key)
                    .or_default()
                    .merge(&value)
                    .unwrap();
            }
        }
        writer_res?;

        Ok((sample_taxon_counts, total_classified))
    })
}

pub fn run(args: Args) -> Result<()> {
    let k2d_dir = &args.database;
    let taxonomy_filename = k2d_dir.join("taxo.k2d");
    let taxo = Taxonomy::from_file(taxonomy_filename)?;

    let sample_files = find_and_trans_bin_files(&args.chunk_dir, "sample_file", ".bin", false)?;
    let sample_id_files = find_and_trans_files(&args.chunk_dir, "sample_id", ".map", false)?;

    let hash_config = HashConfig::from_hash_header(&args.database.join("hash_config.k2d"))?;
    let value_mask = hash_config.value_mask;

    let mut total_taxon_counts = TaxonCounters::new();
    let mut total_seqs = 0;
    let mut total_unclassified = 0;

    if let Some(output) = &args.output_dir {
        create_dir_all(output)?;
    }

    let start = Instant::now();
    println!("resolve start...");

    for (i, sam_files) in &sample_files {
        let sample_id_map = read_id_to_seq_map_dense(&sample_id_files[i])?;

        let thread_sequences = sample_id_map.len();
        let mut writer: Box<dyn Write + Send> = match &args.output_dir {
            Some(ref file_path) => {
                let filename = file_path.join(format!("output_{}.txt", i));
                let file = File::create(filename)?;
                Box::new(BufWriter::with_capacity(256 * 1024, file)) as Box<dyn Write + Send>
            }
            None => Box::new(BufWriter::with_capacity(256 * 1024, io::stdout()))
                as Box<dyn Write + Send>,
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

    let duration = start.elapsed();
    println!("resolve took: {:?}", duration);

    for (_, sam_files) in &sample_files {
        for sample_file in sam_files {
            let _ = std::fs::remove_file(sample_file);
        }
    }

    for (_, sample_file) in sample_id_files {
        let _ = std::fs::remove_file(sample_file);
    }
    Ok(())
}

#[allow(dead_code)]
fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Application error: {}", e);
    }
}
