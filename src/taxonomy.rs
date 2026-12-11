use crate::utils::open_file;
use std::collections::{HashMap, HashSet, VecDeque};
use std::fmt::Debug;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Error, ErrorKind, Read, Result, Write};
use std::path::Path;

/// Fast internal parser for NCBI `nodes.dmp`:
/// - Reuses a single line buffer (zero per-line String allocation)
/// - Avoids per-line `Vec` allocation when splitting
/// - Interns rank strings into `u16` IDs (eliminating millions of duplicate `String` clones)
/// - Stores children in `Vec<u64>` instead of hundreds of thousands of `HashSet<u64>`s
fn parse_nodes_file_fast<P: AsRef<Path>>(
    nodes_filename: P,
) -> Result<(
    HashMap<u64, u64>,
    HashMap<u64, Vec<u64>>,
    HashMap<u64, u16>,
    Vec<String>,
)> {
    let nodes_file = open_file(nodes_filename)?;
    let mut reader = BufReader::with_capacity(256 * 1024, nodes_file);

    let mut parent_map = HashMap::new();
    let mut child_map: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut rank_id_map: HashMap<u64, u16> = HashMap::new();
    let mut rank_to_id: HashMap<String, u16> = HashMap::new();
    let mut ranks: Vec<String> = Vec::new();

    let mut line = String::with_capacity(256);
    while reader.read_line(&mut line)? != 0 {
        let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }

        let mut parts = trimmed.split("\t|\t");
        let f0 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let f1 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let f2 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };

        let node_id = f0
            .parse::<u64>()
            .map_err(|_| Error::new(ErrorKind::InvalidData, "node_id"))?;
        let parent_id = if node_id == 1 {
            0
        } else {
            f1.parse::<u64>()
                .map_err(|_| Error::new(ErrorKind::InvalidData, "parent_id"))?
        };

        let rank_id = if let Some(&id) = rank_to_id.get(f2) {
            id
        } else {
            let id = ranks.len() as u16;
            let owned = f2.to_string();
            ranks.push(owned.clone());
            rank_to_id.insert(owned, id);
            id
        };

        parent_map.insert(node_id, parent_id);
        child_map.entry(parent_id).or_default().push(node_id);
        rank_id_map.insert(node_id, rank_id);

        line.clear();
    }

    Ok((parent_map, child_map, rank_id_map, ranks))
}

/// Parse the NCBI taxonomy nodes file
///
/// # Arguments
///
/// * `nodes_filename` - Path to the nodes file
///
/// # Returns
///
/// A tuple containing:
/// - HashMap of node ID to parent ID
/// - HashMap of parent ID to set of child IDs
/// - HashMap of node ID to rank
/// - HashSet of known ranks
pub fn parse_nodes_file<P: AsRef<Path>>(
    nodes_filename: P,
) -> Result<(
    HashMap<u64, u64>,
    HashMap<u64, HashSet<u64>>,
    HashMap<u64, String>,
    HashSet<String>,
)> {
    let nodes_file = open_file(nodes_filename)?;
    let reader = BufReader::new(nodes_file);

    let mut parent_map = HashMap::new();
    let mut child_map = HashMap::new();
    let mut rank_map = HashMap::new();
    let mut known_ranks = HashSet::new();

    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        let fields: Vec<_> = line.split("\t|\t").collect();
        if fields.len() < 3 {
            continue;
        }

        let node_id = fields[0]
            .parse::<u64>()
            .map_err(|_| Error::new(ErrorKind::InvalidData, "node_id"))?;

        let parent_id = if node_id == 1 {
            0
        } else {
            fields[1]
                .parse::<u64>()
                .map_err(|_| Error::new(ErrorKind::InvalidData, "parent_id"))?
        };

        let rank = fields[2].to_string();

        parent_map.insert(node_id, parent_id);
        child_map
            .entry(parent_id)
            .or_insert_with(HashSet::new)
            .insert(node_id);
        rank_map.insert(node_id, rank.clone());
        known_ranks.insert(rank);
    }

    Ok((parent_map, child_map, rank_map, known_ranks))
}

/// Parse the NCBI taxonomy names file
///
/// # Arguments
///
/// * `names_filename` - Path to the names file
///
/// # Returns
///
/// A HashMap of node ID to scientific name
pub fn parse_names_file<P: AsRef<Path>>(names_filename: P) -> Result<HashMap<u64, String>> {
    let names_file = open_file(names_filename)?;
    let mut reader = BufReader::with_capacity(256 * 1024, names_file);

    let mut name_map = HashMap::new();
    let mut line = String::with_capacity(256);

    while reader.read_line(&mut line)? != 0 {
        let trimmed = line.trim_end_matches(|c| c == '\t' || c == '|' || c == '\n' || c == '\r');
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let mut parts = trimmed.split("\t|\t");
        let f0 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let f1 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let _f2 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let f3 = match parts.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };

        // Check name_type BEFORE allocating `String` for `name` (skips ~60%+ non-scientific lines)
        if f3 == "scientific name" {
            let node_id = f0.parse::<u64>().unwrap_or(0);
            name_map.insert(node_id, f1.to_string());
        }

        line.clear();
    }

    Ok(name_map)
}

/// Represents a node in the taxonomy
#[derive(Debug)]
pub struct TaxonomyNode {
    pub parent_id: u64,
    pub first_child: u64,
    pub child_count: u64,
    pub name_offset: u64,
    pub rank_offset: u64,
    pub external_id: u64,
    pub godparent_id: u64,
}

impl Default for TaxonomyNode {
    fn default() -> Self {
        Self {
            parent_id: 0,
            first_child: 0,
            child_count: 0,
            name_offset: 0,
            rank_offset: 0,
            external_id: 0,
            godparent_id: 0,
        }
    }
}

// NCBITaxonomy struct definition
pub struct NCBITaxonomy {
    parent_map: HashMap<u64, u64>,
    name_map: HashMap<u64, String>,
    rank_id_map: HashMap<u64, u16>,
    child_map: HashMap<u64, Vec<u64>>,
    marked_nodes: HashSet<u64>,
    ranks: Vec<String>,
}

impl NCBITaxonomy {
    /// Create a new NCBITaxonomy from NCBI taxonomy files, parsing `nodes.dmp` and `names.dmp`
    /// concurrently.
    pub fn from_ncbi<P: AsRef<Path>>(nodes_filename: P, names_filename: P) -> Result<Self> {
        let nodes_path = nodes_filename.as_ref();
        let names_path = names_filename.as_ref();
        let (nodes_res, names_res) = rayon::join(
            || parse_nodes_file_fast(nodes_path),
            || parse_names_file(names_path),
        );
        let (parent_map, child_map, rank_id_map, ranks) = nodes_res?;
        let name_map = names_res?;

        let mut marked_nodes = HashSet::new();
        marked_nodes.insert(1); // Mark the root node

        Ok(NCBITaxonomy {
            parent_map,
            name_map,
            rank_id_map,
            child_map,
            ranks,
            marked_nodes,
        })
    }

    /// Mark a node and all its ancestors in the taxonomy
    pub fn mark_node(&mut self, taxid: u64) {
        let mut current_taxid = taxid;
        while !self.marked_nodes.contains(&current_taxid) {
            self.marked_nodes.insert(current_taxid);
            if let Some(&parent_id) = self.parent_map.get(&current_taxid) {
                current_taxid = parent_id;
            } else {
                break;
            }
        }
    }

    /// Get rank offset data for the taxonomy
    pub fn get_rank_offset_data(&self) -> (Vec<u64>, String) {
        let mut rank_data = String::new();
        let mut sorted_indices: Vec<usize> = (0..self.ranks.len()).collect();
        sorted_indices.sort_unstable_by(|&a, &b| self.ranks[a].cmp(&self.ranks[b]));

        let mut rank_offsets = vec![0u64; self.ranks.len()];
        for idx in sorted_indices {
            rank_offsets[idx] = rank_data.len() as u64;
            rank_data.push_str(&self.ranks[idx]);
            rank_data.push('\0');
        }

        (rank_offsets, rank_data)
    }

    /// Convert the NCBITaxonomy to a Kraken-style Taxonomy
    pub fn convert_to_kraken_taxonomy(&self) -> Taxonomy {
        let mut taxo = Taxonomy::default();
        // Preallocate memory
        taxo.nodes.reserve(self.marked_nodes.len() + 1);
        taxo.nodes.push(TaxonomyNode::default());

        let mut name_data = String::new();
        let (rank_offsets, rank_data) = self.get_rank_offset_data();

        let mut bfs_queue = VecDeque::new();
        bfs_queue.push_back(1);
        let mut external_id_map = HashMap::with_capacity(self.marked_nodes.len() + 2);
        external_id_map.insert(0, 0);
        external_id_map.insert(1, 1);
        let mut internal_node_id = 0;

        while let Some(external_node_id) = bfs_queue.pop_front() {
            internal_node_id += 1;
            external_id_map.insert(external_node_id, internal_node_id);

            let mut node = TaxonomyNode::default();
            node.parent_id = *external_id_map
                .get(&self.parent_map[&external_node_id])
                .unwrap();
            node.external_id = external_node_id;
            let rank_id = self.rank_id_map[&external_node_id] as usize;
            node.rank_offset = rank_offsets[rank_id];
            node.name_offset = name_data.len() as u64;

            let name = self.name_map.get(&external_node_id).unwrap();
            name_data.push_str(name);
            name_data.push('\0');

            node.first_child = internal_node_id + bfs_queue.len() as u64 + 1;

            if let Some(children) = self.child_map.get(&external_node_id) {
                let mut sorted_children: Vec<u64> = children
                    .iter()
                    .copied()
                    .filter(|c| self.marked_nodes.contains(c))
                    .collect();
                sorted_children.sort_unstable();
                sorted_children.dedup();

                for child_node in sorted_children {
                    bfs_queue.push_back(child_node);
                    node.child_count += 1;
                }
            }
            taxo.nodes.push(node);
        }

        taxo.name_data = name_data.into_bytes();
        taxo.rank_data = rank_data.into_bytes();

        taxo
    }
}

// Taxonomy struct definition
#[derive(Debug)]
pub struct Taxonomy {
    /// Legacy field kept empty by default to avoid huge per-node Vec allocations.
    /// Use `is_a_ancestor_of_b`, `lca`, or `get_path` instead.
    pub path_cache: HashMap<u32, Vec<u32>>,
    pub nodes: Vec<TaxonomyNode>,
    pub name_data: Vec<u8>, // String data stored as Vec<u8>
    pub rank_data: Vec<u8>, // String data stored as Vec<u8>
    external_to_internal_id_map: HashMap<u64, u32>,
    tin: Vec<u32>,
    tout: Vec<u32>,
    bfs_ordered: bool,
}

impl Default for Taxonomy {
    fn default() -> Self {
        Taxonomy {
            path_cache: HashMap::new(),
            nodes: Vec::new(),
            name_data: Vec::new(),
            rank_data: Vec::new(),
            external_to_internal_id_map: HashMap::new(),
            tin: Vec::new(),
            tout: Vec::new(),
            bfs_ordered: false,
        }
    }
}

impl Taxonomy {
    const MAGIC: &'static [u8] = b"K2TAXDAT"; // Replace with actual magic bytes

    /// Create a new Taxonomy from a file
    ///
    /// # Arguments
    ///
    /// * `filename` - Path to the taxonomy file
    ///
    /// # Returns
    ///
    /// A Result containing the new Taxonomy or an error
    pub fn from_file<P: AsRef<Path> + Debug>(filename: P) -> Result<Taxonomy> {
        let raw_file = open_file(&filename)?;
        let mut file = BufReader::with_capacity(64 * 1024, raw_file);

        let mut magic = [0u8; 8];
        file.read_exact(&mut magic)?;
        if &magic != Self::MAGIC {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("Malformed taxonomy file {:?}", &filename),
            ));
        }

        let mut header = [0u8; 24];
        file.read_exact(&mut header)?;
        let node_count = u64::from_le_bytes(header[0..8].try_into().unwrap());
        let name_data_len = u64::from_le_bytes(header[8..16].try_into().unwrap());
        let rank_data_len = u64::from_le_bytes(header[16..24].try_into().unwrap());

        let mut nodes = Vec::with_capacity(node_count as usize);
        let mut buffer = [0u8; 56];
        for _ in 0..node_count {
            file.read_exact(&mut buffer)?;
            let parent_id = u64::from_le_bytes(buffer[0..8].try_into().unwrap());
            let first_child = u64::from_le_bytes(buffer[8..16].try_into().unwrap());
            let child_count = u64::from_le_bytes(buffer[16..24].try_into().unwrap());
            let name_offset = u64::from_le_bytes(buffer[24..32].try_into().unwrap());
            let rank_offset = u64::from_le_bytes(buffer[32..40].try_into().unwrap());
            let external_id = u64::from_le_bytes(buffer[40..48].try_into().unwrap());
            let godparent_id = u64::from_le_bytes(buffer[48..56].try_into().unwrap());

            nodes.push(TaxonomyNode {
                parent_id,
                first_child,
                child_count,
                name_offset,
                rank_offset,
                external_id,
                godparent_id,
            });
        }

        let mut name_data = vec![0; name_data_len as usize];
        file.read_exact(&mut name_data)?;

        let mut rank_data = vec![0; rank_data_len as usize];
        file.read_exact(&mut rank_data)?;

        let mut external_to_internal_id_map = HashMap::with_capacity(nodes.len());
        for (internal_id, node) in nodes.iter().enumerate() {
            let external_id = node.external_id;
            external_to_internal_id_map.insert(external_id, internal_id as u32);
        }

        let mut taxo = Taxonomy {
            path_cache: HashMap::new(),
            nodes,
            name_data,
            rank_data,
            external_to_internal_id_map,
            tin: Vec::new(),
            tout: Vec::new(),
            bfs_ordered: false,
        };
        taxo.build_path_cache();
        Ok(taxo)
    }

    /// Check if node A is an ancestor of node B in O(1) time using DFS Euler tour timestamps.
    #[inline]
    pub fn is_a_ancestor_of_b(&self, a: u32, b: u32) -> bool {
        if a == 0 || b == 0 {
            return false;
        }
        let a_idx = a as usize;
        let b_idx = b as usize;
        if a_idx >= self.tin.len() || b_idx >= self.tin.len() {
            return false;
        }
        let ta = self.tin[a_idx];
        let tb = self.tin[b_idx];
        ta != 0 && tb != 0 && ta <= tb && self.tout[b_idx] <= self.tout[a_idx]
    }

    /// Find the lowest common ancestor of two nodes with zero heap allocations.
    #[inline]
    pub fn lca(&self, mut a: u32, mut b: u32) -> u32 {
        if a == 0 || b == 0 || a == b {
            return if a != 0 { a } else { b };
        }
        if self.bfs_ordered {
            while a != b {
                if a > b {
                    a = self.nodes[a as usize].parent_id as u32;
                } else {
                    b = self.nodes[b as usize].parent_id as u32;
                }
            }
            return a;
        }
        // Fallback for non-BFS trees using O(1) ancestor checks
        while a != 0 && !self.is_a_ancestor_of_b(a, b) {
            a = self.nodes[a as usize].parent_id as u32;
        }
        a
    }

    /// Return the root-to-node internal ID path for inspection/debugging tools.
    pub fn get_path(&self, internal_id: u32) -> Vec<u32> {
        let mut path = Vec::new();
        let mut cur = internal_id;
        while cur != 0 && (cur as usize) < self.nodes.len() {
            path.push(cur);
            cur = self.nodes[cur as usize].parent_id as u32;
        }
        path.reverse();
        path
    }

    /// Build compact DFS Euler tour arrays (`tin`/`tout`) for O(1) ancestor lookups
    /// and check BFS ordering for zero-allocation two-pointer LCA.
    pub fn build_path_cache(&mut self) {
        let n = self.nodes.len();
        let mut tin = vec![0u32; n];
        let mut tout = vec![0u32; n];

        let root_external_id = 1u64;
        if let Some(&root_internal_id) = self.external_to_internal_id_map.get(&root_external_id) {
            // Iterative DFS to avoid stack overflow on very deep taxonomies
            let mut stack: Vec<(u32, bool)> = Vec::with_capacity(64);
            stack.push((root_internal_id, false));
            let mut timer: u32 = 0;

            while let Some((node_id, visited)) = stack.pop() {
                let idx = node_id as usize;
                if idx >= n {
                    continue;
                }
                if visited {
                    tout[idx] = timer;
                } else {
                    timer += 1;
                    tin[idx] = timer;
                    stack.push((node_id, true));

                    let node = &self.nodes[idx];
                    let first_child_id = node.first_child as u32;
                    let child_count = node.child_count as u32;
                    // Push children in reverse so they are visited in natural order
                    for i in (0..child_count).rev() {
                        stack.push((first_child_id + i, false));
                    }
                }
            }
        }

        // Check whether BFS parent invariant (parent_id < node_id for all node_id >= 2) holds
        let bfs_ordered = n <= 2
            || (2..n).all(|i| {
                let pid = self.nodes[i].parent_id as usize;
                pid < i
            }) && self.nodes.get(1).map_or(true, |r| r.parent_id == 0);

        self.tin = tin;
        self.tout = tout;
        self.bfs_ordered = bfs_ordered;
    }

    /// Get the number of nodes in the taxonomy
    ///
    /// # Returns
    ///
    /// The number of nodes
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    /// Get the internal ID for a given external ID
    ///
    /// # Arguments
    ///
    /// * `external_id` - The external ID to look up
    ///
    /// # Returns
    ///
    /// The corresponding internal ID, or 0 if not found
    pub fn get_internal_id(&self, external_id: u64) -> u32 {
        *self
            .external_to_internal_id_map
            .get(&external_id)
            .unwrap_or(&0)
    }

    /// Generate the mapping from external to internal IDs
    pub fn generate_external_to_internal_id_map(&mut self) {
        self.external_to_internal_id_map.clear();
        self.external_to_internal_id_map.insert(0, 0);

        for (i, node) in self.nodes.iter().enumerate() {
            self.external_to_internal_id_map
                .insert(node.external_id, i as u32);
        }
    }

    /// Write the taxonomy to disk
    ///
    /// # Arguments
    ///
    /// * `filename` - Path to write the taxonomy file
    ///
    /// # Returns
    ///
    /// A Result indicating success or failure
    pub fn write_to_disk<P: AsRef<Path>>(&self, filename: P) -> Result<()> {
        let raw_file = File::create(filename)?;
        let mut file = BufWriter::with_capacity(64 * 1024, raw_file);

        // Write file magic
        file.write_all(Taxonomy::MAGIC)?;

        // Write node count, name data length, and rank data length
        let node_count = self.nodes.len() as u64;
        let name_data_len = self.name_data.len() as u64;
        let rank_data_len = self.rank_data.len() as u64;
        file.write_all(&node_count.to_le_bytes())?;
        file.write_all(&name_data_len.to_le_bytes())?;
        file.write_all(&rank_data_len.to_le_bytes())?;

        // Write nodes as binary data
        for node in &self.nodes {
            file.write_all(&node.parent_id.to_le_bytes())?;
            file.write_all(&node.first_child.to_le_bytes())?;
            file.write_all(&node.child_count.to_le_bytes())?;
            file.write_all(&node.name_offset.to_le_bytes())?;
            file.write_all(&node.rank_offset.to_le_bytes())?;
            file.write_all(&node.external_id.to_le_bytes())?;
            file.write_all(&node.godparent_id.to_le_bytes())?;
        }

        // Write name data and rank data
        file.write_all(&self.name_data)?;
        file.write_all(&self.rank_data)?;
        file.flush()?;

        Ok(())
    }
}
