use crate::compact_hash::{Compact, Row};
use crate::readcounts::TaxonCounters;
use crate::taxonomy::Taxonomy;
use crate::HitGroup;
use seqkmer::{OptionPair, SpaceDist};
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Fast slice-based tree resolution avoiding per-read HashMap overhead.
#[inline]
pub fn resolve_tree_slice(
    hit_counts: &[(u32, u64)],
    taxonomy: &Taxonomy,
    required_score: u64,
) -> u32 {
    if hit_counts.is_empty() {
        return 0;
    }

    let mut max_taxon = 0u32;
    let mut max_score = 0u64;

    if hit_counts.len() == 1 {
        max_taxon = hit_counts[0].0;
        max_score = hit_counts[0].1;
    } else {
        for &(taxon, direct_count) in hit_counts {
            let mut score = direct_count;
            for &(taxon2, count2) in hit_counts {
                if taxon2 != taxon && taxonomy.is_a_ancestor_of_b(taxon2, taxon) {
                    score += count2;
                }
            }

            if score > max_score {
                max_score = score;
                max_taxon = taxon;
            } else if score == max_score {
                max_taxon = taxonomy.lca(max_taxon, taxon);
            }
        }
        max_score = hit_counts
            .iter()
            .find(|&&(k, _)| k == max_taxon)
            .map_or(0, |&(_, c)| c);
    }

    while max_taxon != 0 && max_score < required_score {
        max_score = hit_counts
            .iter()
            .filter(|&&(taxon, _)| taxonomy.is_a_ancestor_of_b(max_taxon, taxon))
            .map(|&(_, count)| count)
            .sum();

        if max_score >= required_score {
            break;
        }
        max_taxon = taxonomy.nodes[max_taxon as usize].parent_id as u32;
    }

    max_taxon
}

/// Resolves the taxonomic classification based on hit counts and taxonomy.
pub fn resolve_tree(
    hit_counts: &HashMap<u32, u64>,
    taxonomy: &Taxonomy,
    required_score: u64,
) -> u32 {
    if hit_counts.is_empty() {
        return 0;
    }
    let slice: Vec<(u32, u64)> = hit_counts.iter().map(|(&k, &v)| (k, v)).collect();
    resolve_tree_slice(&slice, taxonomy, required_score)
}

#[inline]
fn flush_space_token(out: &mut String, first: &mut bool, code: u64, count: usize) {
    if !*first {
        out.push(' ');
    }
    *first = false;
    let _ = write!(out, "{}:{}", code, count);
}

#[inline]
fn write_range_space_dist(
    rows: &[Row],
    range: (usize, usize),
    value_mask: usize,
    taxonomy: &Taxonomy,
    out: &mut String,
) {
    let (start, end) = range;
    let mut pos = start;
    let mut run_code = 0u64;
    let mut run_len = 0usize;
    let mut first = true;

    for row in rows {
        let row_pos = row.kmer_id as usize;
        if row_pos <= pos || row_pos > end {
            continue;
        }
        let gap = row_pos - pos - 1;
        if gap > 0 {
            if run_len > 0 {
                flush_space_token(out, &mut first, run_code, run_len);
            }
            run_code = 0;
            run_len = gap;
        }
        let key = row.value.right(value_mask);
        let ext_code = taxonomy.nodes[key as usize].external_id;
        if run_len > 0 && run_code == ext_code {
            run_len += 1;
        } else {
            if run_len > 0 {
                flush_space_token(out, &mut first, run_code, run_len);
            }
            run_code = ext_code;
            run_len = 1;
        }
        pos = row_pos;
    }

    if run_len > 0 {
        flush_space_token(out, &mut first, run_code, run_len);
    }
    if pos < end {
        flush_space_token(out, &mut first, 0, end - pos);
    }
}

/// Zero-allocation classification + direct output formatting into `out`.
/// Accumulates taxon counts into `counts` / `taxon_counts` and writes the exact
/// `SpaceDist` hit string directly into `out` without allocating `SpaceDist` or intermediate `String`s.
pub fn classify_and_write_hit_string(
    rows: &[Row],
    range: &OptionPair<(usize, usize)>,
    taxonomy: &Taxonomy,
    confidence_threshold: f64,
    minimum_hit_groups: usize,
    value_mask: usize,
    report_kmer_data: bool,
    counts: &mut Vec<(u32, u64)>,
    taxon_counts: &mut TaxonCounters,
    out: &mut String,
) -> (&'static str, u64, bool) {
    counts.clear();
    let hit_groups = range.reduce(0, |acc, r| acc + r.1 - r.0);
    let required_score = (confidence_threshold * hit_groups as f64).ceil() as u64;

    // Run-length batching over consecutive identical taxids to eliminate
    // per-kmer HashMap/TaxonCounters lookups.
    let mut i = 0usize;
    while i < rows.len() {
        let key = rows[i].value.right(value_mask);
        let mut run_len = 0u64;

        if report_kmer_data {
            let counter = taxon_counts.entry(key as u64).or_default();
            while i < rows.len() && rows[i].value.right(value_mask) == key {
                counter.add_kmer(rows[i].value as u64);
                run_len += 1;
                i += 1;
            }
        } else {
            while i < rows.len() && rows[i].value.right(value_mask) == key {
                run_len += 1;
                i += 1;
            }
        }

        if let Some(entry) = counts.iter_mut().find(|(k, _)| *k == key) {
            entry.1 += run_len;
        } else {
            counts.push((key, run_len));
        }
    }

    let mut call = resolve_tree_slice(counts, taxonomy, required_score);
    if call > 0 && hit_groups < minimum_hit_groups {
        call = 0;
    }

    let ext_call = taxonomy.nodes[call as usize].external_id;
    let (status, classified) = if call > 0 {
        taxon_counts
            .entry(call as u64)
            .or_default()
            .increment_read_count();
        ("C", true)
    } else {
        ("U", false)
    };

    out.clear();
    match range {
        OptionPair::Single(r) => {
            write_range_space_dist(rows, *r, value_mask, taxonomy, out);
        }
        OptionPair::Pair(r1, r2) => {
            write_range_space_dist(rows, *r1, value_mask, taxonomy, out);
            if !out.is_empty() {
                out.push_str(" |:| ");
            }
            write_range_space_dist(rows, *r2, value_mask, taxonomy, out);
        }
    }

    (status, ext_call, classified)
}

/// Processes hit statistics for a group of hits.
///
/// This function calculates various statistics for a group of hits, including
/// updating hit counts, taxon counters, and computing space distribution.
///
/// # Arguments
///
/// * `hits` - The HitGroup to process.
/// * `counts` - A mutable reference to a HashMap to store hit counts.
/// * `value_mask` - A mask used for processing hit values.
/// * `taxonomy` - The Taxonomy object representing the taxonomic hierarchy.
/// * `cur_taxon_counts` - A mutable reference to TaxonCounters to update.
///
/// # Returns
///
/// Returns a String representing the space distribution of the hits.
fn stat_hits(
    hits: &HitGroup,
    counts: &mut HashMap<u32, u64>,
    value_mask: usize,
    taxonomy: &Taxonomy,
    cur_taxon_counts: &mut TaxonCounters,
    track_kmer_data: bool,
) -> String {
    let mut space_dist = hits.range.apply(|range| SpaceDist::new(*range));
    for row in &hits.rows {
        let value = row.value;
        let key = value.right(value_mask);

        *counts.entry(key).or_insert(0) += 1;

        if track_kmer_data {
            cur_taxon_counts
                .entry(key as u64)
                .or_default()
                .add_kmer(value as u64);
        }

        let ext_code = taxonomy.nodes[key as usize].external_id;
        let pos = row.kmer_id as usize;
        space_dist.add(ext_code, pos);
    }

    space_dist.fill_tail_with_zeros();
    space_dist.reduce_str(" |:| ", |str| str.to_string())
}

/// Fast, allocation-reusing classification helper that accumulates taxon statistics
/// directly into caller-owned batch-local `counts` and `taxon_counts`, skipping
/// `HyperLogLogPlus` work when `report_kmer_data` is false.
pub fn process_hitgroup_into(
    hits: &HitGroup,
    taxonomy: &Taxonomy,
    required_score: u64,
    minimum_hit_groups: usize,
    value_mask: usize,
    report_kmer_data: bool,
    counts: &mut HashMap<u32, u64>,
    taxon_counts: &mut TaxonCounters,
) -> (&'static str, u64, String, bool) {
    counts.clear();
    let hit_groups = hits.capacity();
    let hit_string = stat_hits(
        hits,
        counts,
        value_mask,
        taxonomy,
        taxon_counts,
        report_kmer_data,
    );

    let mut call = resolve_tree(counts, taxonomy, required_score);
    if call > 0 && hit_groups < minimum_hit_groups {
        call = 0;
    }

    let ext_call = taxonomy.nodes[call as usize].external_id;
    if call > 0 {
        taxon_counts
            .entry(call as u64)
            .or_default()
            .increment_read_count();
        ("C", ext_call, hit_string, true)
    } else {
        ("U", ext_call, hit_string, false)
    }
}

/// Processes a hit group to determine classification and gather statistics.
pub fn process_hitgroup(
    hits: &HitGroup,
    taxonomy: &Taxonomy,
    classify_counter: &AtomicUsize,
    required_score: u64,
    minimum_hit_groups: usize,
    value_mask: usize,
) -> (String, u64, String, TaxonCounters) {
    let mut cur_taxon_counts = TaxonCounters::new();
    let mut counts = HashMap::new();
    let (status, ext_call, hit_string, classified) = process_hitgroup_into(
        hits,
        taxonomy,
        required_score,
        minimum_hit_groups,
        value_mask,
        true,
        &mut counts,
        &mut cur_taxon_counts,
    );
    if classified {
        classify_counter.fetch_add(1, Ordering::Relaxed);
    }

    (status.to_owned(), ext_call, hit_string, cur_taxon_counts)
}
