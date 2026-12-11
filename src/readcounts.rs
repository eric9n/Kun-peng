use crate::KBuildHasher;
use dashmap::DashMap;
use hyperloglogplus::{HyperLogLog, HyperLogLogPlus};
use std::collections::{HashMap, HashSet};
use std::fmt;
use std::hash::BuildHasher;

type TaxId = u32;
pub const TAXID_MAX: TaxId = TaxId::MAX;
pub type TaxonCounts = HashMap<TaxId, u64>;

#[derive(Debug)]
pub struct UnionError;

impl fmt::Display for UnionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Failed to union HyperLogLogPlus instances")
    }
}

pub trait Unionable {
    type Error;
    fn new_empty() -> Self;
    fn union(&mut self, other: &Self) -> Result<(), Self::Error>;
    fn distinct_count(&mut self) -> usize;
    fn add_kmer(&mut self, kmer: u64);
}

impl<B> Unionable for HyperLogLogPlus<u64, B>
where
    B: BuildHasher + Default,
{
    type Error = UnionError;

    fn new_empty() -> Self {
        HyperLogLogPlus::new(16, B::default()).unwrap()
    }

    fn union(&mut self, other: &Self) -> Result<(), Self::Error> {
        self.merge(other).map_err(|_| UnionError)
    }

    fn distinct_count(&mut self) -> usize {
        self.count().round() as usize
    }

    fn add_kmer(&mut self, kmer: u64) {
        self.insert(&kmer);
    }
}

impl Unionable for HashSet<u64> {
    type Error = UnionError;

    fn new_empty() -> Self {
        HashSet::new()
    }

    fn union(&mut self, other: &Self) -> Result<(), Self::Error> {
        self.extend(other.iter().cloned());
        Ok(())
    }

    fn distinct_count(&mut self) -> usize {
        self.len()
    }

    fn add_kmer(&mut self, kmer: u64) {
        self.insert(kmer);
    }
}

#[derive(Debug)]
pub struct ReadCounts<T>
where
    T: Unionable,
{
    n_reads: u64,
    n_kmers: u64,
    kmers: Option<T>,
}

impl<T> ReadCounts<T>
where
    T: Unionable,
{
    pub fn with_capacity(kmers: T, n_reads: u64, n_kmers: u64) -> Self {
        ReadCounts {
            n_reads,
            n_kmers,
            kmers: Some(kmers),
        }
    }

    #[inline]
    pub fn without_kmers(n_reads: u64, n_kmers: u64) -> Self {
        ReadCounts {
            n_reads,
            n_kmers,
            kmers: None,
        }
    }

    #[inline]
    pub fn read_count(&self) -> u64 {
        self.n_reads
    }

    #[inline]
    pub fn increment_read_count(&mut self) {
        self.n_reads += 1;
    }

    #[inline]
    pub fn kmer_count(&self) -> u64 {
        self.n_kmers
    }

    #[inline]
    pub fn increment_kmer_count(&mut self) {
        self.n_kmers += 1;
    }

    pub fn distinct_kmer_count(&mut self) -> usize {
        match self.kmers.as_mut() {
            Some(k) => k.distinct_count(),
            None => 0,
        }
    }

    #[inline]
    pub fn add_kmer(&mut self, kmer: u64) {
        self.n_kmers += 1;
        self.kmers
            .get_or_insert_with(T::new_empty)
            .add_kmer(kmer);
    }

    pub fn merge(&mut self, other: &ReadCounts<T>) -> Result<(), UnionError> {
        self.n_reads += other.n_reads;
        self.n_kmers += other.n_kmers;
        if let Some(other_kmers) = &other.kmers {
            self.kmers
                .get_or_insert_with(T::new_empty)
                .union(other_kmers)
                .map_err(|_| UnionError)?;
        }
        Ok(())
    }
}

#[cfg(feature = "exact_counting")]
pub type ReadCounter = ReadCounts<HashSet<u64>>;

#[cfg(feature = "exact_counting")]
impl Default for ReadCounter {
    #[inline]
    fn default() -> Self {
        ReadCounts::without_kmers(0, 0)
    }
}

#[cfg(not(feature = "exact_counting"))]
pub type ReadCounter = ReadCounts<HyperLogLogPlus<u64, KBuildHasher>>;

#[cfg(not(feature = "exact_counting"))]
impl Default for ReadCounter {
    #[inline]
    fn default() -> Self {
        ReadCounts::without_kmers(0, 0)
    }
}

#[cfg(not(feature = "exact_counting"))]
impl ReadCounter {
    #[inline]
    pub fn new(n_reads: u64, n_kmers: u64) -> Self {
        ReadCounts::without_kmers(n_reads, n_kmers)
    }
}

pub type TaxonCounters = HashMap<u64, ReadCounter>;
pub type TaxonCountersDash = DashMap<u64, ReadCounter>;
