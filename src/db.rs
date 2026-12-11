use crate::compact_hash::{ChunkCell, Compact, FastDivider, HashConfig, Slot};
use crate::taxonomy::{NCBITaxonomy, Taxonomy};
#[cfg(target_endian = "little")]
use bytemuck::cast_slice;
use seqkmer::{read_parallel, BufferFastaReader, Meros};

use crate::utils::open_file;
use byteorder::{LittleEndian, WriteBytesExt};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Result as IOResult, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};

// Define the number of Cells processed per batch
const BATCH_SIZE: usize = 81920;

/// Sets a cell in the page with the given item, handling collisions and LCA calculations.
/// Uses Read-before-CAS to avoid unnecessary atomic writes and cache-line invalidation
/// on probe misses and idempotent duplicate k-mers.
#[inline]
fn set_page_cell(
    taxonomy: &Taxonomy,
    page: &[AtomicU32],
    raw_idx: usize,
    item_value: u32,
    page_size: usize,
    value_bits: usize,
    value_mask: usize,
) {
    let mut idx = if raw_idx < page_size {
        raw_idx
    } else {
        raw_idx % page_size
    };
    let item_taxid: u32 = item_value.right(value_mask).to_u32();
    let compact_key = item_value.left(value_bits);
    let first_idx = idx;

    loop {
        let mut current = page[idx].load(Ordering::Relaxed);
        loop {
            let current_taxid = current.right(value_mask).to_u32();
            if current == 0 || current_taxid == 0 {
                match page[idx].compare_exchange_weak(
                    current,
                    item_value,
                    Ordering::AcqRel,
                    Ordering::Relaxed,
                ) {
                    Ok(_) => return,
                    Err(actual) => {
                        current = actual;
                        continue;
                    }
                }
            }

            let current_key = current.left(value_bits);
            if current_key == compact_key {
                // Fast path: identical (compact_key, taxid) already stored -> zero writes!
                if current_taxid == item_taxid {
                    return;
                }
                let new_taxid = taxonomy.lca(item_taxid, current_taxid);
                if new_taxid == current_taxid {
                    return;
                }
                let new_val = u32::combined(compact_key, new_taxid, value_bits);
                match page[idx].compare_exchange_weak(
                    current,
                    new_val,
                    Ordering::AcqRel,
                    Ordering::Relaxed,
                ) {
                    Ok(_) => return,
                    Err(actual) => {
                        current = actual;
                        continue;
                    }
                }
            }

            // Slot occupied by a different key -> linear probe without triggering CAS
            break;
        }

        idx += 1;
        if idx == page_size {
            idx = 0;
        }
        if idx == first_idx {
            break;
        }
    }
}

/// Writes the hash table to a file using bulk zero-copy writes on little-endian platforms.
fn write_hashtable_to_file(
    page: &[AtomicU32],
    file_path: &PathBuf,
    page_index: u64,
    capacity: u64,
) -> IOResult<usize> {
    let file = File::create(file_path)?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    writer.write_u64::<LittleEndian>(page_index)?;
    writer.write_u64::<LittleEndian>(capacity)?;

    // Safe to view `&[AtomicU32]` as `&[u32]` here because all parallel writers have completed
    // and we hold an immutable borrow with no concurrent mutations.
    let raw_slice: &[u32] =
        unsafe { std::slice::from_raw_parts(page.as_ptr() as *const u32, page.len()) };

    let count = raw_slice.par_iter().filter(|&&v| v != 0).count();

    #[cfg(target_endian = "little")]
    {
        writer.write_all(cast_slice::<u32, u8>(raw_slice))?;
    }

    #[cfg(not(target_endian = "little"))]
    {
        for &value in raw_slice {
            writer.write_u32::<LittleEndian>(value)?;
        }
    }

    writer.flush()?;
    Ok(count)
}

/// Processes a k2 file and updates the hash table, reusing a caller-supplied `page_buf`
/// to avoid repeated multi-GB OS allocations across partitions.
pub fn process_k2file_with_buf(
    config: HashConfig,
    database: &PathBuf,
    chunk_file: &PathBuf,
    taxonomy: &Taxonomy,
    page_size: usize,
    page_index: usize,
    page_buf: &mut Vec<AtomicU32>,
) -> IOResult<usize> {
    let value_mask = config.value_mask;
    let value_bits = config.value_bits;

    let start_index = (page_index - 1) * page_size;
    let end_index = std::cmp::min(page_index * page_size, config.capacity);

    let capacity = end_index - start_index;
    let page_file = database.join(format!("hash_{}.k2d", page_index));

    // Reuse page_buf across partitions: zero existing slice and grow only if needed
    let existing = page_buf.len().min(capacity);
    if existing > 0 {
        page_buf[..existing]
            .par_iter()
            .for_each(|cell| cell.store(0, Ordering::Relaxed));
    }
    if page_buf.len() < capacity {
        page_buf.resize_with(capacity, || AtomicU32::new(0));
    }
    let page: &[AtomicU32] = &page_buf[..capacity];

    let file = open_file(&chunk_file)?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    if page_size <= u32::MAX as usize {
        // Standard path (shard <= 16 GiB): 8-byte ChunkCell
        let cell_size = std::mem::size_of::<ChunkCell>();
        let mut batch_buf = vec![ChunkCell::new(0, 0); BATCH_SIZE];
        let mut leftover = 0usize;

        loop {
            let raw_bytes = unsafe {
                std::slice::from_raw_parts_mut(
                    batch_buf.as_mut_ptr() as *mut u8,
                    BATCH_SIZE * cell_size,
                )
            };
            let bytes_read = reader.read(&mut raw_bytes[leftover..])?;
            if bytes_read == 0 {
                break;
            }

            let total_bytes = leftover + bytes_read;
            let cells_in_batch = total_bytes / cell_size;
            let consumed_bytes = cells_in_batch * cell_size;

            if cells_in_batch > 0 {
                batch_buf[..cells_in_batch].par_iter().for_each(|item| {
                    set_page_cell(
                        taxonomy,
                        page,
                        item.idx as usize,
                        item.value,
                        capacity,
                        value_bits,
                        value_mask,
                    );
                });
            }

            leftover = total_bytes - consumed_bytes;
            if leftover > 0 {
                let raw_bytes = unsafe {
                    std::slice::from_raw_parts_mut(
                        batch_buf.as_mut_ptr() as *mut u8,
                        BATCH_SIZE * cell_size,
                    )
                };
                raw_bytes.copy_within(consumed_bytes..total_bytes, 0);
            }
        }
    } else {
        // Large-shard fallback (shard > 16 GiB, e.g. 32 GiB / 64 GiB): 16-byte Slot<u32>
        let cell_size = std::mem::size_of::<Slot<u32>>();
        let mut batch_buf = vec![Slot::new(0usize, 0u32); BATCH_SIZE];
        let mut leftover = 0usize;

        loop {
            let raw_bytes = unsafe {
                std::slice::from_raw_parts_mut(
                    batch_buf.as_mut_ptr() as *mut u8,
                    BATCH_SIZE * cell_size,
                )
            };
            let bytes_read = reader.read(&mut raw_bytes[leftover..])?;
            if bytes_read == 0 {
                break;
            }

            let total_bytes = leftover + bytes_read;
            let cells_in_batch = total_bytes / cell_size;
            let consumed_bytes = cells_in_batch * cell_size;

            if cells_in_batch > 0 {
                batch_buf[..cells_in_batch].par_iter().for_each(|item| {
                    set_page_cell(
                        taxonomy,
                        page,
                        item.idx,
                        item.value,
                        capacity,
                        value_bits,
                        value_mask,
                    );
                });
            }

            leftover = total_bytes - consumed_bytes;
            if leftover > 0 {
                let raw_bytes = unsafe {
                    std::slice::from_raw_parts_mut(
                        batch_buf.as_mut_ptr() as *mut u8,
                        BATCH_SIZE * cell_size,
                    )
                };
                raw_bytes.copy_within(consumed_bytes..total_bytes, 0);
            }
        }
    }

    let size_count =
        write_hashtable_to_file(page, &page_file, page_index as u64, capacity as u64)?;
    Ok(size_count)
}

/// Processes a k2 file and updates the hash table.
pub fn process_k2file(
    config: HashConfig,
    database: &PathBuf,
    chunk_file: &PathBuf,
    taxonomy: &Taxonomy,
    page_size: usize,
    page_index: usize,
) -> IOResult<usize> {
    let mut page_buf = Vec::new();
    process_k2file_with_buf(
        config,
        database,
        chunk_file,
        taxonomy,
        page_size,
        page_index,
        &mut page_buf,
    )
}

/// Generates a taxonomy tree file
///
/// # Arguments
///
/// * `ncbi_taxonomy_directory` - The directory containing NCBI taxonomy files
/// * `taxonomy_filename` - The output filename for the generated taxonomy
/// * `id_map` - A map of string IDs to u64 IDs
///
/// # Returns
///
/// The generated Taxonomy
pub fn generate_taxonomy(
    ncbi_taxonomy_directory: &PathBuf,
    taxonomy_filename: &PathBuf,
    id_map: &HashMap<String, u64>,
) -> IOResult<Taxonomy> {
    let nodes_filename = ncbi_taxonomy_directory.join("nodes.dmp");
    let names_filename = ncbi_taxonomy_directory.join("names.dmp");
    let mut ncbi = NCBITaxonomy::from_ncbi(nodes_filename, names_filename)?;

    for (_, id) in id_map.into_iter() {
        ncbi.mark_node(*id);
    }
    let mut taxo = ncbi.convert_to_kraken_taxonomy();
    taxo.generate_external_to_internal_id_map();
    taxo.build_path_cache();
    taxo.write_to_disk(&taxonomy_filename)?;

    Ok(taxo)
}

/// Calculates the number of bits required to store the maximum internal taxid
///
/// # Arguments
///
/// * `requested_bits_for_taxid` - The requested number of bits for taxid storage
/// * `node_count` - The number of nodes in the taxonomy
///
/// # Returns
///
/// The number of bits required for taxid storage
pub fn get_bits_for_taxid(
    requested_bits_for_taxid: usize,
    node_count: f64,
) -> Result<usize, String> {
    // Calculate the minimum number of bits needed to store the taxonomy node count
    let bits_needed_for_value = (node_count.log2().ceil() as usize).max(1);

    // Check if more bits are required for storing taxid
    if requested_bits_for_taxid > 0 && bits_needed_for_value > requested_bits_for_taxid as usize {
        return Err("more bits required for storing taxid".to_string());
    }

    Ok(bits_needed_for_value.max(requested_bits_for_taxid))
}

/// Converts an FNA file to the k2 format temporary file
///
/// # Arguments
///
/// * `fna_file` - The input FNA file path
/// * `meros` - The Meros instance for k-mer processing
/// * `taxonomy` - The taxonomy used for processing
/// * `id_to_taxon_map` - A map of string IDs to taxon IDs
/// * `hash_config` - The HashConfig for the process
/// * `writers` - A vector of BufWriters for output
/// * `chunk_size` - The size of each chunk
/// * `threads` - The number of threads to use for processing
pub fn convert_fna_to_k2_format<P: AsRef<Path>>(
    fna_file: P,
    meros: Meros,
    taxonomy: &Taxonomy,
    id_to_taxon_map: &HashMap<String, u64>,
    hash_config: HashConfig,
    writers: &mut Vec<BufWriter<File>>,
    chunk_size: usize,
    threads: usize,
) {
    let mut reader = BufferFastaReader::from_path(fna_file, 1).unwrap();
    let value_bits = hash_config.value_bits;
    let chunk_div = FastDivider::new(chunk_size as u64);
    let num_partitions = writers.len();

    if chunk_size <= u32::MAX as usize {
        // Standard path (shard <= 16 GiB): 8-byte ChunkCell (-50% disk I/O)
        let cell_size = std::mem::size_of::<ChunkCell>();
        read_parallel(
            &mut reader,
            threads,
            &meros,
            |seqs| {
                let mut buckets: Vec<Vec<ChunkCell>> =
                    (0..num_partitions).map(|_| Vec::new()).collect();

                for record in seqs {
                    let header = &record.header;
                    if let Some(ext_taxid) = id_to_taxon_map.get(&header.id) {
                        let taxid = taxonomy.get_internal_id(*ext_taxid);
                        record.body.apply_mut(|m_iter| {
                            for (_, hash_key) in m_iter {
                                let index: usize = hash_config.index(hash_key);
                                let (partition_index, idx) = chunk_div.div_rem(index as u64);
                                let cell = ChunkCell::new(
                                    idx as u32,
                                    u32::hash_value(hash_key, value_bits, taxid),
                                );
                                if let Some(bucket) = buckets.get_mut(partition_index as usize) {
                                    bucket.push(cell);
                                }
                            }
                        });
                    }
                }

                buckets
            },
            |record_sets| {
                while let Some(data) = record_sets.next() {
                    let buckets = data.unwrap();
                    for (partition_index, bucket) in buckets.into_iter().enumerate() {
                        if bucket.is_empty() {
                            continue;
                        }
                        if let Some(writer) = writers.get_mut(partition_index) {
                            let bytes = unsafe {
                                std::slice::from_raw_parts(
                                    bucket.as_ptr() as *const u8,
                                    bucket.len() * cell_size,
                                )
                            };
                            writer.write_all(bytes).unwrap();
                        }
                    }
                }
            },
        )
        .expect("failed");
    } else {
        // Large-shard fallback (shard > 16 GiB, e.g. 32 GiB / 64 GiB): 16-byte Slot<u32>
        let cell_size = std::mem::size_of::<Slot<u32>>();
        read_parallel(
            &mut reader,
            threads,
            &meros,
            |seqs| {
                let mut buckets: Vec<Vec<Slot<u32>>> =
                    (0..num_partitions).map(|_| Vec::new()).collect();

                for record in seqs {
                    let header = &record.header;
                    if let Some(ext_taxid) = id_to_taxon_map.get(&header.id) {
                        let taxid = taxonomy.get_internal_id(*ext_taxid);
                        record.body.apply_mut(|m_iter| {
                            for (_, hash_key) in m_iter {
                                let index: usize = hash_config.index(hash_key);
                                let (partition_index, idx) = chunk_div.div_rem(index as u64);
                                let cell = Slot::new(
                                    idx as usize,
                                    u32::hash_value(hash_key, value_bits, taxid),
                                );
                                if let Some(bucket) = buckets.get_mut(partition_index as usize) {
                                    bucket.push(cell);
                                }
                            }
                        });
                    }
                }

                buckets
            },
            |record_sets| {
                while let Some(data) = record_sets.next() {
                    let buckets = data.unwrap();
                    for (partition_index, bucket) in buckets.into_iter().enumerate() {
                        if bucket.is_empty() {
                            continue;
                        }
                        if let Some(writer) = writers.get_mut(partition_index) {
                            let bytes = unsafe {
                                std::slice::from_raw_parts(
                                    bucket.as_ptr() as *const u8,
                                    bucket.len() * cell_size,
                                )
                            };
                            writer.write_all(bytes).unwrap();
                        }
                    }
                }
            },
        )
        .expect("failed");
    }
}
