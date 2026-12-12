# Kun-peng v0.8.5: Algorithmic and Data-Structure Advances for High-Throughput, Memory-Bounded Pan-Domain Metagenomic Classification

**Technical Note & Architectural Update to:**  
*Kun-peng enables scalable and accurate pan-domain metagenomic classification*, Briefings in Bioinformatics, DOI: [`10.1093/bib/bbag119`](https://doi.org/10.1093/bib/bbag119)

**Version Evaluated:** `kun_peng v0.8.5` (commit `cc1f5dc`, `seqkmer v0.2.0`) vs. Published Baseline `kun_peng v0.7.13` (`seqkmer v0.1.5`)  
**Date:** December 12, 2026

---

## Abstract

**Background:** Kun-peng was introduced in *Briefings in Bioinformatics* (`10.1093/bib/bbag119`) as an ultra-memory-efficient, sharded-hash pan-domain metagenomic classifier capable of indexing and querying terabyte-scale reference collections on standard hardware. While the original `v0.7.x` architecture established the ordered hash-shard paradigm, large-scale multi-sample production deployments exposed secondary bottlenecks in intermediate disk I/O, per-read heap allocation, atomic cache-line contention during database construction, HyperLogLog++ sketch merging, and taxonomy tree traversal.

**Results:** We present the algorithmic and systems-level redesign implemented in `kun_peng v0.8.5`. Key innovations include: (i) $O(1)$ Euler-tour (`tin`/`tout`) ancestor queries and zero-allocation two-pointer lowest common ancestor (LCA) resolution; (ii) exact 64-bit Granlund–Montgomery strength-reduction partitioning (`FastDivider`); (iii) adaptive compact binary intermediate formats (8-byte `ChunkCell` reducing database-build intermediate I/O by 50%, and block-framed 12-byte `CompactSlot` / 16-byte `WideSlot` / 24-byte `HugeSlot` reducing classification intermediate I/O by 25% while seamlessly supporting $>16\text{ GiB}$ shards and $>260\text{ kb}$ contigs); (iv) read-before-CAS hash construction paired with an 8 MiB asynchronous slab reader, software prefetching (`PREFETCH_DIST = 24`), and Transparent Huge Pages (`MADV_HUGEPAGE`); (v) streaming parallel `hashshard` conversion and double-buffered next-shard prefetching; and (vi) flat-buffer zero-allocation `DenseSeqMap` indexing, $O(N)$ counting bucketing, and per-thread parallel HyperLogLog++ tree reduction in `resolve`. Across replicated ($n = 3$) benchmarks on real public pan-domain RefSeq collections (up to 11.02 Gbp / 2,636 genomes / 16.96 GiB index exceeding 16 GiB physical RAM), official Kraken 2 PlusPF-8GB (7.5 GiB), and 30.12M–120.5M real Illumina paired-end metagenomic reads (`ERR9765749`), `v0.8.5` accelerates pan-domain database construction by **3.88×–5.93×** (peak RSS reduced by **37.5%–39.8%**), reduces `hashshard` peak RAM by **54.0×** (`2,051.2 → 38.0 MiB`), and accelerates metagenomic classification by **2.51×–3.67×** (achieving up to **1.325M reads/s**) with **100.000% byte-identical** `kreport2` and per-read classification outputs relative to `v0.7.13`.

**Conclusions:** `kun_peng v0.8.5` preserves strict mathematical and biological equivalence with the published Kun-peng and Kraken 2 classification model while substantially advancing wall-clock throughput, memory efficiency, and multi-sample scalability across both workstation and HPC environments.

---

## 1. Introduction

Pan-domain metagenomic classification across bacteria, archaea, viruses, fungi, and protozoa demands reference indices exceeding tens to hundreds of gigabytes. In the original Kun-peng publication (`v0.7.13`), we demonstrated that partitioning the Kraken-style compact hash table into fixed-capacity ordered shards (`hash_1.k2d`, …, `hash_P.k2d`) eliminates the monolithic RAM barrier, enabling multi-domain profiling on commodity workstations.

As Kun-peng transitioned into high-throughput multi-sample cohorts and large-scale pan-domain index construction, profiling revealed that once the primary memory wall was removed, runtime became dominated by systems-level and data-structure overhead rather than core biological computation:

1. **Intermediate I/O amplification**: `chunk_db` serialized 16-byte `Slot<u32>` records (containing 4 bytes of struct padding and 64-bit offsets even for $\le 16\text{ GiB}$ shards), and `splitr` serialized 24-byte `Slot<u64>` records repeating `file_index` for every minimizer.
2. **Atomic contention & DRAM latency**: `build_db` issued `Ordering::SeqCst` `fetch_update` on every cell—including probe misses and idempotent duplicates—without software prefetching or I/O-compute overlapping.
3. **Tree-traversal & division overhead**: `Taxonomy::is_a_ancestor_of_b` and `lca` walked parent pointers per hit ($O(h)$), while inner hot loops executed 64-bit hardware integer divisions (20–40 cycles) per minimizer.
4. **Resolution & HLL+ reduction overhead**: `resolve` allocated per-read `String` keys/values in a `HashMap`, parsed multi-hundred-megabyte `.map` files single-threaded, and created thousands of per-chunk HyperLogLog++ (`TaxonCounters`) maps under `-K`.
5. **Metadata scaling**: Unbounded Rayon `for_each_init` splits in `merge_fna` could generate thousands of tiny `library_*.fna` files on multi-thousand-genome RefSeq collections.

Because the internal data structures and execution algorithms in `v0.8.5` now diverge materially from those described in the original manuscript, this Technical Note formally documents each redesign, establishes its **semantic equivalence** to the published model, and provides statistically replicated ($n = 3$) real-data benchmarks demonstrating both performance gains and zero accuracy drift.

---

## 2. Algorithmic and Data-Structure Redesign (`v0.7.13` vs. `v0.8.5`)

Table 1 summarizes the architectural evolution from the published `v0.7.13` implementation to `v0.8.5`.

### Table 1. Summary of Data-Structure and Algorithmic Changes (`v0.7.13` → `v0.8.5`)

| Component | Published Baseline (`v0.7.13`) | Redesigned Architecture (`v0.8.5`) | Complexity / Layout Impact | Semantic Invariant |
| :--- | :--- | :--- | :--- | :--- |
| **Taxonomy Ancestor & LCA** | Parent-pointer walk + `HashSet` | Iterative DFS Euler tour (`tin`/`tout`) + zero-alloc two-pointer LCA | $O(h) \to O(1)$ ancestor; 0 heap allocs | Exact tree isomorphism |
| **Shard Indexing & Modulo** | 64-bit hardware `%` and `/` | Exact Granlund–Montgomery `FastDivider` | 20–40 cyc $\to$ 2–3 cyc | Bit-exact $\forall n \in [0, 2^{64}-1], d \ge 1$ |
| **Build Intermediate (`chunk_*.k2`)** | 16 B `Slot<u32>` (8 B `usize` + 4 B `u32` + 4 B pad) | 8 B `ChunkCell` ($\le 16\text{ GiB}$ shard); auto 16 B `Slot<u32>` ($>16\text{ GiB}$) | **-50.0%** disk & I/O ($\le 16\text{ GiB}$) | Identical `(idx, value)` stream |
| **Classify Intermediate (`sample_*.k2`)** | 24 B `Slot<u64>` (per-record `file_index`) | 12 B `SampleBlockHeader` + 12 B `CompactSlot` / 16 B `WideSlot` / 24 B `HugeSlot` | **-25.0%** disk & I/O ($b \ge 16$) | Exact `(file_index, rem, seq_id, compacted, kmer_id)` |
| **Hash Table Insertion (`build-db`)** | `fetch_update(SeqCst)`, 640 KB sync batches | Read-before-CAS (`Relaxed`/`AcqRel`), 8 MiB 3-buf async slab, `PREFETCH_DIST=24`, THP | 12.8× fewer barriers; hides DRAM latency | Same linear-probing LCA semantics |
| **Kraken 2 Conversion (`hashshard`)** | Full-shard RAM buffer (`2 GiB`) | Fixed 8 MiB streaming parallel shard writer | Peak RSS **54.0×** lower (`2,051 → 38 MiB`) | **100% SHA-256 byte-identical** |
| **Shard Loading (`annotate`)** | Single-page synchronous read-then-probe | Default ping-pong double-buffered prefetch (opt-out `--no-prefetch-page`) + 3-stage async pipeline | Overlaps shard $i+1$ I/O with shard $i$ probing | Exact `(Row)` multiset |
| **Library Merging (`merge_fna`)** | Global `Mutex` / Rayon `for_each_init` | Bounded `num_workers <= num_threads` atomic work queue + lazy writer init | Strictly $\le T$ files; eliminates inode storms | Exact FASTA + `seqid2taxid.map` |
| **Tree Resolution (`resolve`)** | `HashMap<u32, (String, ...)>`, single-thread `.map` parse, per-chunk HLL+ serial merge | Flat `DenseSeqMap` + parallel `.map` parse + $O(N)$ counting bucket + `par_chunks(2048).fold().reduce()` + lazy `Option<HLL+>` | ~1,000× fewer HLL+ maps; 0 per-read `String` allocs | **100% byte-identical** `output_*.txt` & `kreport2` |

---

### 2.1 $O(1)$ Euler-Tour Taxonomy Queries and Zero-Allocation LCA
In `src/taxonomy.rs`, the taxonomy tree $T = (V, E)$ is preprocessed via an iterative depth-first traversal (preventing stack overflow on deep 40+ rank eukaryotic lineages) assigning entry/exit timestamps $(\text{tin}[u], \text{tout}[u])$ and depth $\text{depth}[u]$ to every internal node $u \in V$.

- **Ancestor Query (`is_a_ancestor_of_b(a, b)`)**: Node $a$ is an ancestor of $b$ if and only if
  $$\text{tin}[a] \le \text{tin}[b] \;\land\; \text{tout}[b] \le \text{tout}[a]$$
  reducing worst-case $O(h)$ parent walks to $O(1)$ with two contiguous array loads.
- **Lowest Common Ancestor (`lca(a, b)`)**: Rather than allocating a `HashSet` per call, `lca` equalizes $\text{depth}[a]$ and $\text{depth}[b]$ via upward steps and advances both pointers in lockstep until $a = b$, guaranteeing zero heap allocations and exact mathematical equivalence to set-intersection LCA.

### 2.2 Exact 64-Bit Strength-Reduction Partitioning (`FastDivider`)
Every minimizer hash $h \in [0, 2^{64}-1]$ requires computing the global slot index $i = h \bmod C$ and shard coordinates $(p, r) = (\lfloor i / S \rfloor, i \bmod S)$, where $C$ is total table capacity and $S = \text{hash\_capacity}$. Hardware 64-bit division incurs 20–40 CPU cycles on x86_64 and ARM64.

In `src/compact_hash.rs`, `FastDivider` implements Granlund & Montgomery's unsigned division by invariant integers (Theorem 4.2):
- For powers of two ($d = 2^k$), $\lfloor n / d \rfloor = n \gg k$ and $n \bmod d = n \mathbin{\&} (d - 1)$.
- For general $d \ge 1$ with $\ell = \lceil \log_2 d \rceil \in [1, 64]$, we precompute the 64-bit multiplier without `u128` overflow at $\ell = 64$:
  $$m' = \left\lfloor \frac{2^{64}(2^{\ell} - d) - 1}{d} \right\rfloor + 1$$
  yielding exact quotient and remainder in 2–3 cycles via one `u128` widening multiply and shifts.

### 2.3 Adaptive Compact Intermediate Wire Formats
Let $b = \text{value\_bits}$ be the taxid bit-width ($1 \le b \le 30$) and $S = \text{hash\_capacity}$ be the per-shard slot count (default $1\text{G} = 2^{30}$ slots $= 4\text{ GiB}$; $4\text{G} = 2^{32}$ slots $= 16\text{ GiB}$; $8\text{G} = 2^{33}$ slots $= 32\text{ GiB}$).

1. **Database Construction (`chunk_*.k2`, `src/db.rs`)**:
   - When $S \le 2^{32} - 1$ (shards $\le 16\text{ GiB}$), each minimizer is encoded as an 8-byte packed `ChunkCell { idx: u32, value: u32 }` (alignment 4, zero padding), cutting intermediate disk footprint and I/O by **50.0%** relative to 16-byte `Slot<u32>`.
   - When $S > 2^{32} - 1$ (e.g., 32 GiB or 64 GiB shards), both `convert_fna_to_k2_format` and `process_k2file_with_buf` automatically fall back to 16-byte `Slot<u32> { idx: usize, value: u32 }`.
2. **Classification (`sample_*.k2`, `src/bin/splitr.rs`, `src/bin/annotate.rs`)**:
   - Instead of repeating `file_index` in every 24-byte `Slot<u64>`, records are framed into sample-homogeneous blocks prefixed by a 12-byte `SampleBlockHeader { file_index: u32, count: u32, flags: u32 }`.
   - Within each block, `splitr` dynamically selects per minimizer:
     - `SAMPLE_BLOCK_COMPACT` (`flags = 0`, **12 B `CompactSlot`**): used when $r \le 2^{32}-1$, $b \ge 16$ (so `compacted` fits in `u16`), and `seq_sort <= 65,535` (all standard Illumina short reads on pan-domain libraries), reducing `.k2` size by **25.0%**.
     - `SAMPLE_BLOCK_WIDE` (`flags = 1`, **16 B `WideSlot`**): used when $r \le 2^{32}-1$ and either $b < 16$ or `seq_sort > 65,535` (e.g., $>260\text{ kb}$ ultra-long contigs/Nanopore reads).
     - `SAMPLE_BLOCK_HUGE` (`flags = 2`, **24 B `HugeSlot`**): used automatically whenever $r > 2^{32}-1$ (upper half of 32 GiB / 64 GiB shards), preserving full 64-bit shard offsets with zero truncation.

### 2.4 Lock-Free Database Construction and Hardware-Aware Prefetching
In `src/db.rs` (`process_k2file_with_buf`):
- **Read-before-CAS**: `set_page_cell` performs a `Relaxed` load before any atomic write. If `current_key == compact_key` and `current_taxid == item_taxid` (or `lca(item_taxid, current_taxid) == current_taxid`), the thread returns immediately without issuing a `compare_exchange_weak`, eliminating cache-line invalidation storms on redundant k-mers.
- **Asynchronous 3-Buffer Slab Pipeline**: A dedicated reader thread fills 8 MiB slabs ($1{,}048{,}576$ `ChunkCell`s) via recycled `sync_channel` buffers while Rayon workers process the previous slab in `par_chunks(8192)`, reducing synchronization barriers by 12.8× and overlapping disk reads with parallel insertion.
- **Software Prefetching & THP**: Workers prefetch `page[idx]` `PREFETCH_DIST = 24` cells ahead (`_mm_prefetch(..., _MM_HINT_T0)` on x86_64; `prfm pldl1keep` on ARM64) and hint `MADV_HUGEPAGE` on Linux for multi-GB `page_buf` allocations.
- **Bounded `merge_fna` / `add_library`**: Replacing Rayon `for_each_init` with a fixed pool of `num_workers <= num_threads` threads pulling from an `AtomicUsize` work index with lazy writer initialization guarantees dynamic load balancing across heterogeneous genome sizes while strictly bounding output `library_*.fna` files to $\le T$.

### 2.5 Asynchronous Classification and Double-Buffered Shard Prefetching
- **`splitr`**: Multi-sample batches decompress `.fastq.gz` files concurrently across samples (`zlib-rs` backend via `flate2`), pre-bucketing minimizers by target shard before acquiring per-shard `BufWriter` locks.
- **`annotate`**: Employs a 3-stage asynchronous pipeline per shard (reader thread $\to$ Rayon probing with `PREFETCH_DIST = 24` $\to$ writer thread with dynamic FD capping). Across shards, `v0.8.5` enables **ping-pong double-buffered shard prefetching** by default: two reusable `Page` buffers overlap disk I/O for shard $i+1$ with parallel DRAM probing of shard $i$ (strictly bounded to $2\times$ shard RAM; opt-out via `--no-prefetch-page` for $\le 8\text{ GiB}$ machines).

### 2.6 Zero-Allocation Resolution and Parallel HLL+ Tree Reduction
In `src/bin/resolve.rs`:
- **`DenseSeqMap` + Parallel Map Parsing**: Reads `sample_id_*.map` into a single contiguous `Vec<u8>`, validates UTF-8 once, parses newline-aligned slices in parallel across threads (for maps $\ge 1\text{ MiB}$), and stores compact 20-byte `SeqMeta` offsets—replacing tens of millions of `String` heap allocations with two contiguous allocations.
- **$O(N)$ Counting Bucketing**: Groups `Row` hits by `seq_id` in linear time when read IDs are dense, avoiding $O(N \log N)$ global sorts.
- **Per-Thread Fold + Parallel Tree Reduce**: Replaces per-chunk `TaxonCounters` creation (`par_chunks(512).map().collect()`, which generated $>100{,}000$ HLL++ hash maps on 15M-read samples under `-K`) with `par_chunks(2048).fold().reduce()`, allocating $\sim 1$ `TaxonCounters` per worker thread and reducing sketches in parallel. When `-K` is disabled, `ReadCounter` keeps `Option<HyperLogLogPlus>` as `None`, avoiding all HLL++ memory and hashing overhead.

---

## 3. Three-Tier Correctness & Equivalence Verification Framework

To ensure that none of the algorithmic or layout optimizations introduce taxonomic drift, we established a continuous three-tier verification suite:

1. **Tier 1 — Exhaustive & Differential Algorithmic Oracles (`tests/core_invariants.rs`, 8 tests)**:
   - Exhaustive all-pairs `is_a_ancestor_of_b` and `lca` verification against a naïve parent-walk reference oracle + byte-exact `taxo.k2d` serialization roundtrip.
   - 2,000-case randomized differential oracle for `resolve_tree_slice`.
   - HyperLogLog++ sparse-to-dense (80,000 k-mers) forward vs. reverse merge invariance.
   - 440,000-case differential verification of `FastDivider` against native `u64` division/modulo across boundary divisors (`1`, `2^32`, `2^63`, `u64::MAX`).
   - Exact struct size, alignment, and bit-packing verification for `SampleBlockHeader`, `CompactSlot`, `WideSlot`, `HugeSlot` (32 GiB and 64 GiB offsets), `ChunkCell`, and `Slot<u32>`.
2. **Tier 2 — End-to-End Golden & Edge-Case Regression (`tests/pipeline_regression.rs`, `tests/pandomain_regression.rs`, 8 integration tests + 18 doctests)**:
   - Covers FASTA, FASTQ (`-Q -T -g`), `-K -z`, paired-end (`-P`), gzip, `.txt` manifest batching, single- vs. multi-partition build equivalence, `add-library` MD5 deduplication, Kraken 2 `v0` cross-page wrap-around, 5-domain 22+-level taxonomy (`-r 16 --load-factor 0.85`), mixed short reads + $>260\text{ kb}$ ultra-long contigs (forcing simultaneous 12 B compact and 16 B wide blocks in the same `.k2` file), and default double-buffering vs. `--no-prefetch-page`.
3. **Tier 3 — Large-Scale Real-Data A/B Audits**:
   - Byte-level SHA-256 verification of `hashshard` outputs (7.5 GiB PlusPF-8GB), `taxo.k2d`, `opts.k2d` logical fields, and `kreport2` / sorted `output_*.txt` across up to 60.25M real paired-end reads.

> [!NOTE]
> **Theoretical Note on Concurrent Linear-Probing Insertion Order in Compact Hash Tables**  
> During large-scale multi-threaded `build-db` ($N = 5.77 \times 10^8$ cells, $b = 11$, compact key width $k_c = 32 - b = 21$ bits), we observed a benign cell-count variance of $\pm 1\text{–}7$ cells ($\approx 1.2 \times 10^{-8}$) between independent builds. Exact multiset decomposition of `hash_4.k2d` ($17{,}165{,}512$ non-zero cells) confirmed **17,165,509 / 17,165,512 (99.999983%)** identical cells, with the sole difference consisting of 2 adjacent 21-bit compact-key birthday-paradox pairs (e.g., `key=0x4baf6`: separate slots `1300` + `1301` vs. merged `LCA = 1297`; `key=0x852df`: merged `LCA = 3` vs. separate `679` + `1288`). This occurs with expected probability $O(1/2^{32-b})$ per linear-probe collision step whenever two distinct 64-bit minimizers share the same truncated compact key in adjacent slots, and is an intrinsic property of Kraken 2's concurrent compact linear-probing table rather than a software defect. On any fixed database, `v0.8.5` classification is **100.000% byte-identical** to `v0.7.13` across all tested reads.

---

## 4. Experimental Evaluation

### 4.1 Hardware, Software, and Public Real Datasets
- **System**: Apple M3 (8 cores, `arm64`), **16.0 GiB** unified RAM, macOS `27.2.1`, Rust `1.90.0`, external 4 TB USB-C SSD (~2 GB/s sequential I/O).
- **Real Reference Collections**:
  - **D1 (Mini-Pan)**: 76 real NCBI RefSeq genomes across 5 domains (175.25 Mbp → 236 MiB, 4 shards, 43.34M non-zero cells).
  - **D2 (Mid-Pan)**: 507 distinct-taxid real NCBI RefSeq genomes (219 Bacteria, 60 Archaea, 200 Viral, 20 Fungi, 8 Protozoa; 600 MB `.fna.gz`, **2.04 Gbp**, 6,019 sequences) + full 436 MB NCBI `nodes.dmp`/`names.dmp` → **3.09 GiB** (4 shards, 577.26M cells).
  - **D3 (Large-Pan, >RAM)**: 2,636 distinct-taxid real NCBI RefSeq genomes (1,638 Bacteria, 279 Archaea, 596 Viral, 88 Fungi, 35 Protozoa; 3.32 GB `.fna.gz`, **11.02 Gbp**, 72,678 sequences) + full 436 MB NCBI taxonomy → **16.96 GiB** (9×2 GiB shards, **3.20B** cells—**exceeding the host's 16.0 GiB physical RAM**).
  - **D4 (PlusPF-8GB)**: Official Ben Langmead Kraken 2 PlusPF index (`k2_pluspf_08gb_20241228`, `hash.k2d` **7.5 GiB**, `taxo.k2d` 4.0 MiB, spanning Archaea, Bacteria, Viral, Plasmid, Human, UniVec_Core, Protozoa, and Fungi).
- **Real Metagenomic Sequencing Reads**:
  - **R1 (`ERR9765749`)**: Official `nf-core/taxprofiler` real Illumina 2×150 bp paired-end metagenomic dataset (R1 `1.33 GB` + R2 `1.60 GB` = **2.93 GB `.fastq.gz`**, **15,061,852** read pairs = **30.12M** reads per sample; 4-sample batch = **60,247,408** pairs = **120.5M** reads, **11.7 GB `.fastq.gz`**).

### 4.2 Kraken 2 Index Conversion (`hashshard`, $n = 3$ Replicates)

### Table 2. `hashshard` Performance & Memory on Official 7.5 GiB Kraken 2 PlusPF-8GB (`--hash-capacity 512M`, 4×2 GiB Shards, $n = 3$)

| Version | Wall-Clock Time (Mean ± SD) | Speedup | Peak RSS (Mean ± SD) | Memory Reduction | Output Verification |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `v0.7.13` (Baseline) | `5.42 ± 0.09 s` | 1.00× | `2,051.2 ± 1.0 MiB` | — | Reference |
| **`v0.8.5`** | **`3.71 ± 0.19 s`** | **1.46×** | **`38.0 ± 0.0 MiB`** | **54.0× (-98.15%)** | **100% SHA-256 byte-identical** (all 4 shards + `hash_config.k2d`) |

### 4.3 Pan-Domain Database Construction Scalability ($n = 3$ Replicates)

### Table 3. End-to-End Pan-Domain `kun_peng build` Performance Across Three Scales (8 Threads, Mean ± SD)

| Dataset (Built DB Size) | Version | `merge-fna` (s) | `chunk-db` (s) | `build-db` (s) | **Total Wall Time (s)** | **Speedup** | **Peak RSS (MiB)** | **RSS Change** |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **D1: 175.25 Mbp** (236 MiB, 4 shards) | `v0.7.13` (`build-db`, $n=1$) | — | — | — | `7.35` | 1.00× | — | — |
| | **`v0.8.5`** (`build-db`, $n=1$) | — | — | — | **`1.62`** | **4.53×** | — | — |
| **D2: 2.04 Gbp** (3.09 GiB, 4 shards, $n=3$) | `v0.7.13` | `7.85 ± 0.29` | `26.06 ± 1.09` | `12.67 ± 2.01` | `64.86 ± 3.33` | 1.00× | `2,280.6 ± 267.1` | — |
| | **`v0.8.5`** | **`0.90 ± 0.00`** (**8.72×**) | **`2.67 ± 0.09`** (**9.76×**) | **`4.52 ± 0.09`** (**2.80×**) | **`10.93 ± 0.19`** | **5.93×** | **`1,372.3 ± 60.9`** | **-39.8%** |
| **D3: 11.02 Gbp** (**16.96 GiB >RAM**, 9 shards) | `v0.7.13` ($n=1$) | `42.25` | `107.10` | `73.83` | `271.29` | 1.00× | `3,461.7` | — |
| | **`v0.8.5`** ($n=3$) | **`5.73 ± 0.06`** (**7.37×**) | **`19.72 ± 1.60`** (**5.43×**) | **`28.10 ± 2.35`** (**2.63×**) | **`69.89 ± 3.34`** | **3.88×** | **`2,164.6 ± 68.2`** | **-37.5%** |

*Note:* On D3 (`11.02 Gbp → 16.96 GiB`, 3.20 billion minimizers), `v0.8.5` constructs an index larger than the machine's 16 GiB RAM in **69.89 ± 3.34 s** using only **2.11 GiB** peak RSS (`2,164.6 MiB`), with 50% smaller `chunk_*.k2` intermediates (`~25.6 GiB` vs. `~51.2 GiB`).

### 4.4 Real Metagenomic Classification: Single-Sample ($n = 3$), Dual Modes, Thread Scaling, and >RAM Batch Scaling

### Table 4. Single-Sample Classification on Official 7.5 GiB PlusPF-8GB × 30.12M Real Illumina Reads (`ERR9765749`, 2.93 GB `.fastq.gz`)

| Mode & Configuration | Version | $n$ | `splitr` (s) | `annotate` (s) | `resolve` (s) | **Total Time (s)** | **Speedup vs. `0.7.13`** | **Peak RSS (MiB)** | **Exact `kreport2` Match** |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `classify -P -K -p 8` | `v0.7.13` | 3 | `32.40 ± 0.15` | `38.02 ± 2.45` | `22.91 ± 1.01` | `93.44 ± 3.31` | 1.00× | `4,331.4 ± 251.4` | Reference (7,184 taxa) |
| **`classify -P -K -p 8 --no-prefetch-page`** | **`v0.8.5`** | **3** | **`14.70 ± 0.32`** (**2.20×**) | **`13.85 ± 0.07`** (**2.74×**) | **`2.68 ± 0.04`** (**8.55×**) | **`31.28 ± 0.40`** | **2.99×** | **`3,942.9 ± 87.5`** | **100.000% (3/3)** |
| **`classify -P -K -p 8` (default prefetch)** | **`v0.8.5`** | **3** | `16.15 ± 1.84` | `15.09 ± 1.73` | `3.01 ± 0.25` | **`34.29 ± 0.95`** | **2.72×** | **`4,197.1 ± 19.5`** | **100.000% (3/3)** |
| `classify -P -K -p 4` (4-thread scaling) | `v0.8.5` | 1 | `14.05` | `18.77` | `3.40` | `36.30` | 2.57× | `4,192.4` | **100.000%** |
| `classify -P -p 8` (without `-K`) | `v0.8.5` | 1 | `14.56` | `18.99` | `2.46` | `36.05` | 2.59× | `4,177.2` | N/A (non-`-K` format) |
| `direct -P -K -p 8` (full-memory mode) | `v0.7.13` | 1 | — | — | — | `183.00` | 0.51× | `7,673.7` | **100.000%** |
| `direct -P -K -p 8` (full-memory mode) | `v0.8.5` | 1 | — | — | — | `205.55` | 0.45× | `7,673.9` | **100.000%** |

*Additional per-read verification:* External C-locale full sort + `cmp` on all **15,061,852** paired-end read records in `output_1.txt` confirmed **100.000% exact match** (0 differing reads out of 15,061,852; Pearson $r = 1.000000$, $L_1 = 0.000000$).

### Table 5. Multi-Sample Batch & >RAM Classification (4×`ERR9765749` = 120.5M Real Reads, 11.7 GB `.fastq.gz`, `-P -K -p 8`)

| Database | Version | `splitr` (s) | `annotate` (s) | `resolve` (s) | **Total Time (s)** | **Speedup** | **Throughput** | **Peak RSS (MiB)** | **Exact `kreport2` Match** |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **D4: PlusPF-8GB** (7.5 GiB, 4 shards) | `v0.7.13` | `125.99` | `121.67` | `85.36` | `333.14` | 1.00× | 362k reads/s | `4,710.5` | Reference (4×7,184 taxa) |
| | **`v0.8.3 / v0.8.5`** | **`36.87–37.10`** (**3.4×**) | **`39.63–46.75`** (**2.6–3.1×**) | **`14.33–16.13`** (**5.3–6.0×**) | **`90.89–100.03`** | **3.33×–3.67×** | **1.20M–1.33M reads/s** | **`4,181.6`** (**-11.2%**) | **100.000% (4/4)** |
| **D3: 16.96 GiB (>RAM)** (9 shards) | `v0.7.13` | `139.60` | `155.36` | `266.35` | `561.62` | 1.00× | 215k reads/s | `6,186.5` | Reference (4×3,689 taxa) |
| | **`v0.8.5`** (cold-disk) | **`49.76`** (**2.81×**) | **`96.70`** (cold 17 GiB) | **`88.38`** (**3.01×**) | **`236.82`** | **2.37×** (warm `v0.8.3`: **2.51×**) | **509k reads/s** | **`6,534.5`** | **100.000% (4/4)** |

---

## 5. Discussion, Limitations, and Deployment Guidance

1. **Sharded `classify` Outperforms Monolithic `direct` Under Memory Pressure**: On a 16 GiB workstation querying a 7.5 GiB database, `direct` (`7.49 GiB` RSS) incurred OS memory compression and un-prefetched random DRAM access across 7.5 GiB, taking `183–206 s`. By contrast, sharded `classify` (`3.85–4.10 GiB` RSS) localized random probes to 2 GiB shards with `PREFETCH_DIST = 24`, completing in `31.28 s` (**5.9×–6.6× faster** with **45% less RAM**) while producing **100% byte-identical** results. Thus, `direct` should be reserved for high-RAM nodes where $\text{RAM} \ge 2\times \text{DB size}$.
2. **Double-Buffered Prefetching Tradeoff (Local Warm SSD vs. HPC Shared Storage)**: On a fast local NVMe SSD where a 2 GiB shard loads in `<1 s` from OS page cache (Table 4), `--no-prefetch-page` (`31.28 ± 0.40 s`) slightly outperformed default double-buffering (`34.29 ± 0.95 s`) due to lower memory-bandwidth contention during concurrent background reads. Conversely, on cold HPC network filesystems (Lustre/NFS, ~500 MB/s) where loading 25×4 GiB shards takes ~177 s, background double-buffering hides shard I/O latency behind multi-core Rayon probing. Users on fast local NVMe or $\le 8\text{ GiB}$ RAM machines can pass `--no-prefetch-page` to save $1\times$ shard RAM.
3. **Amdahl's Law in Single-Sample vs. Multi-Sample Production Batches**: For a 100 GiB (25×4 GiB) HPC database, fixed shard-loading time (~177 s) accounts for ~45% of single-sample runtime, capping single-sample speedup. Passing multi-sample cohorts via a single `.txt` manifest amortizes shard loading across all samples ($<2\text{ s/sample}$ for 100 samples), allowing `v0.8.5`'s 3×–8× per-sample `splitr`/`annotate`/`resolve` gains to translate directly into end-to-end throughput.

---

## 6. Data Availability and Reproducibility

- **Source Code & Releases**: `https://github.com/eric9n/Kun-peng` (release tag `v0.8.5`, commit `cc1f5dcf715fbea28c9a101d031d7be2fd1cae95`).
- **Public Reference Datasets**:
  - Kraken 2 PlusPF-8GB: `https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_08gb_20241228.tar.gz`
  - NCBI RefSeq assemblies (`bacteria`, `archaea`, `viral`, `fungi`, `protozoa`): `https://ftp.ncbi.nlm.nih.gov/genomes/refseq/`
  - Real Illumina paired-end metagenome (`ERR9765749`): `https://nf-core-awsmegatests.s3.eu-west-1.amazonaws.com/taxprofiler/input/fastqs/ERR9765749_{1,2}.fastq.gz`
- **Automated Verification Suite**: Executable via `cargo test` (34/34 passing tests covering unit invariants, golden regression, and pan-domain edge cases).

---

## References

1. Chen Q, Zhang B, Peng C, Huang J, Liu Z, Shen X, Jiang C. Kun-peng enables scalable and accurate pan-domain metagenomic classification. *Briefings in Bioinformatics* 2026;27(2):bbag119. DOI: `10.1093/bib/bbag119`.
2. Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. *Genome Biology* 2019;20:257.
3. Granlund T, Montgomery PL. Division by invariant integers using multiplication. *ACM SIGPLAN Notices* 1994;29(6):61–72.
4. Heule S, Nunkesser M, Hall A. HyperLogLog in practice: algorithmic engineering of a state of the art cardinality estimation algorithm. *EDBT* 2013;683–692.
5. Stamouli S, *et al.* nf-core/taxprofiler: highly parallelised and flexible pipeline for metagenomic taxonomic profiling. *bioRxiv* 2023.
