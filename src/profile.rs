use crate::barcode::{BarcodeRules, Layout, Rejection, MIN_BASE_QUALITY};
use crate::fastq::Fastq;
use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::OnceLock;
use std::time::Instant;

/// Fixed analysis thresholds. They are deliberately not CLI options.
pub const TOP_BARCODES: usize = 10_000;
pub const MIN_DISTINCT_BARCODES: usize = 100;
const MAX_AUTO_PROBE_RECORDS: usize = 10_000;

const DENSE_PROMOTE_THRESHOLD: usize = 350_000;
const DENSE_DEMOTE_THRESHOLD: usize = 175_000;
const LOG_LUT_SIZE: usize = 65_536;

/// Fast non-cryptographic integer hasher for trusted whitelisted barcode keys.
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

impl FxHasher {
    const K: u64 = 0x517cc1b727220a95;

    #[inline]
    fn mix(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(5) ^ word).wrapping_mul(Self::K);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash ^ (self.hash >> 32)
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            self.mix(u64::from_ne_bytes(chunk.try_into().unwrap()));
        }
        let rem = chunks.remainder();
        if !rem.is_empty() {
            let mut buf = [0u8; 8];
            buf[..rem.len()].copy_from_slice(rem);
            self.mix(u64::from_ne_bytes(buf));
        }
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.mix(u64::from(i));
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.mix(i);
    }
}

pub type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

#[inline]
pub fn log_weight(count: u32) -> u64 {
    static LOG_LUT: OnceLock<Box<[u64; LOG_LUT_SIZE]>> = OnceLock::new();
    let lut = LOG_LUT.get_or_init(|| {
        let mut table = vec![0u64; LOG_LUT_SIZE];
        for (i, slot) in table.iter_mut().enumerate() {
            *slot = ((i as f64).ln_1p() * 1_000_000_000.0).round() as u64;
        }
        table.into_boxed_slice().try_into().unwrap()
    });
    if (count as usize) < LOG_LUT_SIZE {
        lut[count as usize]
    } else {
        ((f64::from(count)).ln_1p() * 1_000_000_000.0).round() as u64
    }
}

/// Hybrid barcode count table: sparse `FastMap<u32, u32>` for low/moderate
/// complexity and fixed-size `Vec<u32>` for saturated C4 libraries.
pub enum CountTable {
    Sparse(FastMap<u32, u32>),
    Dense { counts: Vec<u32>, non_zero: usize },
}

impl Default for CountTable {
    fn default() -> Self {
        Self::new()
    }
}

impl CountTable {
    pub fn new() -> Self {
        Self::Sparse(FastMap::default())
    }

    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Sparse(map) => map.len(),
            Self::Dense { non_zero, .. } => *non_zero,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn clear(&mut self) {
        *self = Self::new();
    }

    fn promote_to_dense(&mut self, capacity: usize) {
        if let Self::Sparse(map) = self {
            let mut counts = vec![0u32; capacity];
            let mut non_zero = 0;
            for (&key, &val) in map.iter() {
                if val > 0 {
                    counts[key as usize] = val;
                    non_zero += 1;
                }
            }
            *self = Self::Dense { counts, non_zero };
        }
    }

    #[inline]
    pub fn increment(&mut self, key: u32, dense_capacity: Option<usize>) {
        match self {
            Self::Sparse(map) => {
                let slot = map.entry(key).or_insert(0);
                *slot = slot.saturating_add(1);
                if let Some(cap) = dense_capacity {
                    if map.len() >= DENSE_PROMOTE_THRESHOLD && (key as usize) < cap {
                        self.promote_to_dense(cap);
                    }
                }
            }
            Self::Dense { counts, non_zero } => {
                let slot = &mut counts[key as usize];
                if *slot == 0 {
                    *non_zero += 1;
                }
                *slot = slot.saturating_add(1);
            }
        }
    }

    pub fn merge_from(&mut self, other: CountTable, dense_capacity: Option<usize>) {
        if other.is_empty() {
            return;
        }
        if self.is_empty() {
            *self = other;
            return;
        }
        match (self, other) {
            (
                Self::Dense { counts, non_zero },
                Self::Dense {
                    counts: other_counts,
                    ..
                },
            ) => {
                for (dst, src) in counts.iter_mut().zip(other_counts) {
                    if src > 0 {
                        if *dst == 0 {
                            *non_zero += 1;
                        }
                        *dst = dst.saturating_add(src);
                    }
                }
            }
            (Self::Dense { counts, non_zero }, Self::Sparse(other_map)) => {
                for (key, src) in other_map {
                    if src > 0 {
                        let dst = &mut counts[key as usize];
                        if *dst == 0 {
                            *non_zero += 1;
                        }
                        *dst = dst.saturating_add(src);
                    }
                }
            }
            (
                this @ Self::Sparse(_),
                Self::Dense {
                    mut counts,
                    mut non_zero,
                },
            ) => {
                let Self::Sparse(map) = std::mem::take(this) else {
                    unreachable!();
                };
                for (key, src) in map {
                    if src > 0 {
                        let dst = &mut counts[key as usize];
                        if *dst == 0 {
                            non_zero += 1;
                        }
                        *dst = dst.saturating_add(src);
                    }
                }
                *this = Self::Dense { counts, non_zero };
            }
            (this @ Self::Sparse(_), Self::Sparse(other_map)) => {
                let combined_upper = this.len() + other_map.len();
                if let Some(cap) = dense_capacity {
                    if combined_upper >= DENSE_PROMOTE_THRESHOLD {
                        this.promote_to_dense(cap);
                        this.merge_from(Self::Sparse(other_map), dense_capacity);
                        return;
                    }
                }
                if let Self::Sparse(map) = this {
                    for (key, src) in other_map {
                        let dst = map.entry(key).or_insert(0);
                        *dst = dst.saturating_add(src);
                    }
                }
            }
        }
    }

    pub fn retain_min_support(&mut self, min_support: u64) {
        if min_support > u64::from(u32::MAX) {
            self.clear();
            return;
        }
        let min = min_support as u32;
        match self {
            Self::Sparse(map) => {
                map.retain(|_, count| *count >= min);
                if map.is_empty() {
                    *map = FastMap::default();
                } else if map.len() < map.capacity() / 3 {
                    map.shrink_to_fit();
                }
            }
            Self::Dense { counts, non_zero } => {
                for slot in counts.iter_mut() {
                    if *slot > 0 && *slot < min {
                        *slot = 0;
                        *non_zero -= 1;
                    }
                }
                if *non_zero == 0 {
                    *self = Self::new();
                } else if *non_zero < DENSE_DEMOTE_THRESHOLD {
                    let mut map = FastMap::with_capacity_and_hasher(*non_zero, Default::default());
                    for (idx, &val) in counts.iter().enumerate() {
                        if val > 0 {
                            map.insert(idx as u32, val);
                        }
                    }
                    *self = Self::Sparse(map);
                }
            }
        }
    }

    #[inline]
    pub fn for_each(&self, mut f: impl FnMut(u32, u32)) {
        match self {
            Self::Sparse(map) => {
                for (&k, &v) in map {
                    f(k, v);
                }
            }
            Self::Dense { counts, .. } => {
                for (idx, &v) in counts.iter().enumerate() {
                    if v > 0 {
                        f(idx as u32, v);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, Serialize)]
pub struct Settings {
    /// 0 = analyse every read; otherwise stop after this many reads per file.
    pub reads_per_file: usize,
    pub min_support: u64,
}

#[derive(Serialize)]
pub struct FileStats {
    pub path: PathBuf,
    pub layout: Layout,
    pub auto_probe_records: usize,
    pub auto_standard_hits: usize,
    pub auto_dark_hits: usize,
    pub scanned_records: u64,
    pub input_fully_scanned: bool,
    pub valid_records: u64,
    pub too_short: u64,
    pub ambiguous_barcode: u64,
    pub low_quality_barcode: u64,
    pub outside_whitelist: u64,
    /// The cap ended the scan before EOF could be verified.
    pub record_limit_reached: bool,
}

#[derive(Serialize)]
pub struct Profile {
    pub name: String,
    pub sample: String,
    pub role: &'static str,
    pub directory: PathBuf,
    pub files: Vec<FileStats>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r1_files: Option<Vec<PathBuf>>,
    pub r2_files: Vec<PathBuf>,
    pub observed_barcodes: usize,
    pub supported_barcodes: usize,
    pub supported_reads: u64,
    #[serde(skip)]
    pub counts: CountTable,
    #[serde(skip)]
    pub norm: f64,
    #[serde(skip)]
    pub log_norm: f64,
    #[serde(skip)]
    pub uniform_count: Option<u32>,
    pub abundance_tiers: Vec<AbundanceTier>,
    /// (sum counts)^2 / sum(count^2); near barcode count means flat abundance.
    pub count_effective_barcodes: Option<f64>,
    pub largest_barcode_read_fraction: Option<f64>,
}

impl Profile {
    pub fn clear_counts(&mut self) {
        self.counts.clear();
    }
}

#[derive(Serialize)]
pub struct AbundanceTier {
    pub requested_top: usize,
    pub minimum_count: u64,
    pub included_barcodes: usize,
}

pub fn log_norm_for(counts: &CountTable) -> f64 {
    let mut norm_squared = 0u128;
    counts.for_each(|_, count| {
        let weight = log_weight(count) as u128;
        norm_squared += weight * weight;
    });
    (norm_squared as f64).sqrt()
}

fn top_counts(counts: &CountTable, n: usize) -> Vec<u32> {
    let mut heap = BinaryHeap::new();
    counts.for_each(|_, count| {
        if heap.len() < n {
            heap.push(Reverse(count));
        } else if heap.peek().is_some_and(|smallest| count > smallest.0) {
            heap.pop();
            heap.push(Reverse(count));
        }
    });
    let mut values: Vec<u32> = heap.into_iter().map(|Reverse(c)| c).collect();
    values.sort_unstable_by(|a, b| b.cmp(a));
    values
}

fn abundance_tiers(counts: &CountTable) -> Vec<AbundanceTier> {
    let values = top_counts(counts, TOP_BARCODES);
    [100, 1000, TOP_BARCODES]
        .into_iter()
        .map(|requested_top| {
            let minimum_count = u64::from(
                values
                    .get(requested_top.min(values.len()).saturating_sub(1))
                    .copied()
                    .unwrap_or(0),
            );
            let mut included_barcodes = 0usize;
            counts.for_each(|_, n| {
                if u64::from(n) >= minimum_count {
                    included_barcodes += 1;
                }
            });
            AbundanceTier {
                requested_top,
                minimum_count,
                included_barcodes,
            }
        })
        .collect()
}

// Rejection codes are kept in the same u32 stream as compact barcode keys so
// that every record is accounted for exactly once.
const SHORT: u32 = u32::MAX;
const AMBIGUOUS: u32 = u32::MAX - 1;
const LOW_QUALITY: u32 = u32::MAX - 2;
const OUTSIDE: u32 = u32::MAX - 3;

#[inline]
fn to_code(res: Result<u32, Rejection>) -> u32 {
    match res {
        Ok(key) => key,
        Err(Rejection::TooShort) => SHORT,
        Err(Rejection::Ambiguous) => AMBIGUOUS,
        Err(Rejection::LowQuality) => LOW_QUALITY,
        Err(Rejection::OutsideWhitelist) => OUTSIDE,
    }
}

#[inline]
fn accumulate(
    code: u32,
    stats: &mut FileStats,
    counts: &mut CountTable,
    dense_capacity: Option<usize>,
) {
    match code {
        SHORT => stats.too_short += 1,
        AMBIGUOUS => stats.ambiguous_barcode += 1,
        LOW_QUALITY => stats.low_quality_barcode += 1,
        OUTSIDE => stats.outside_whitelist += 1,
        key => {
            counts.increment(key, dense_capacity);
            stats.valid_records += 1;
        }
    }
}

pub struct LibrarySpec {
    pub name: String,
    pub sample: String,
    pub role: &'static str,
    pub directory: PathBuf,
    pub paths: Vec<PathBuf>,
    pub r1_files: Option<Vec<PathBuf>>,
    pub r2_files: Vec<PathBuf>,
    pub layout: Layout,
}

#[derive(Clone)]
struct FileJob {
    library: usize,
    name: String,
    path: PathBuf,
    layout: Layout,
    bytes: u64,
}

#[derive(Clone, Serialize)]
pub struct FileTiming {
    pub library: String,
    pub path: PathBuf,
    pub detect_seconds: f64,
    pub read_seconds: f64,
    pub scan_seconds: f64,
    pub scanned_records: u64,
}

#[derive(Serialize)]
pub struct BuildTimings {
    pub scan_wall_seconds: f64,
    pub merge_seconds: f64,
    pub files: Vec<FileTiming>,
}

/// Live counters are separate from the final per-file statistics.
#[derive(Default)]
pub struct ScanProgress {
    completed_files: AtomicUsize,
    scanned_reads: AtomicU64,
}

impl ScanProgress {
    // Batch updates so concurrent scanners do not contend on every read.
    const READ_BATCH: u64 = 1 << 14;

    pub fn snapshot(&self) -> (usize, u64) {
        (
            self.completed_files.load(Ordering::Acquire),
            self.scanned_reads.load(Ordering::Relaxed),
        )
    }

    #[inline]
    fn record_batch(&self, records: u64) {
        if records.is_multiple_of(Self::READ_BATCH) {
            self.scanned_reads
                .fetch_add(Self::READ_BATCH, Ordering::Relaxed);
        }
    }

    fn finish_file(&self, records: u64) {
        self.scanned_reads
            .fetch_add(records % Self::READ_BATCH, Ordering::Relaxed);
        self.completed_files.fetch_add(1, Ordering::Release);
    }
}

type ScanResult = Result<(FileStats, CountTable, FileTiming)>;

/// Scan one FASTQ file in a single pass. Each file is independent, so parallel
/// execution gives the same counts as a serial run (merging is integer addition).
fn scan_file(
    job: &FileJob,
    settings: Settings,
    rules: &BarcodeRules,
    progress: &ScanProgress,
) -> ScanResult {
    let name = &job.name;
    let path = &job.path;
    let dense_capacity = rules.dense_capacity();
    let started = Instant::now();
    let mut reader = Fastq::open(path)?;
    let mut counts = CountTable::new();
    let mut stats = FileStats {
        path: path.to_path_buf(),
        layout: job.layout,
        auto_probe_records: 0,
        auto_standard_hits: 0,
        auto_dark_hits: 0,
        scanned_records: 0,
        input_fully_scanned: false,
        valid_records: 0,
        too_short: 0,
        ambiguous_barcode: 0,
        low_quality_barcode: 0,
        outside_whitelist: 0,
        record_limit_reached: false,
    };

    let (layout, detect_seconds, read_started) = if job.layout == Layout::Auto {
        let detect_started = Instant::now();
        let limit = if settings.reads_per_file == 0 {
            MAX_AUTO_PROBE_RECORDS
        } else {
            settings.reads_per_file.min(MAX_AUTO_PROBE_RECORDS)
        };
        let mut probe_codes = Vec::with_capacity(limit.min(MAX_AUTO_PROBE_RECORDS));
        let (mut n, mut standard, mut dark) = (0usize, 0usize, 0usize);
        let mut eof_during_probe = false;
        while n < limit {
            let Some((seq, qual)) = reader
                .next()
                .with_context(|| format!("library {name}, {}", path.display()))?
            else {
                eof_during_probe = true;
                break;
            };
            n += 1;
            progress.record_batch(n as u64);
            let std_code = to_code(rules.extract(seq, qual, Layout::Standard, MIN_BASE_QUALITY));
            let dark_code = to_code(rules.extract(seq, qual, Layout::Dark, MIN_BASE_QUALITY));
            if std_code < OUTSIDE {
                standard += 1;
            }
            if dark_code < OUTSIDE {
                dark += 1;
            }
            probe_codes.push((std_code, dark_code));
        }
        let best = standard.max(dark);
        let second = standard.min(dark);
        if n == 0
            || best < n.min(20)
            || (best as f64) / (n as f64) < 0.1
            || best < second.saturating_mul(3).max(1)
        {
            bail!(
                "library {name}, {}: layout detection inconclusive: {n} records, standard={standard}, dark={dark}; check quality/chemistry or specify the layout explicitly",
                path.display()
            );
        }
        let resolved = if standard > dark {
            Layout::Standard
        } else {
            Layout::Dark
        };
        let detect_seconds = detect_started.elapsed().as_secs_f64();
        let read_started = Instant::now();
        stats.layout = resolved;
        stats.auto_probe_records = n;
        stats.auto_standard_hits = standard;
        stats.auto_dark_hits = dark;
        for (std_code, dark_code) in probe_codes {
            stats.scanned_records += 1;
            let code = if resolved == Layout::Standard {
                std_code
            } else {
                dark_code
            };
            accumulate(code, &mut stats, &mut counts, dense_capacity);
        }
        if eof_during_probe {
            stats.input_fully_scanned = true;
        }
        (resolved, detect_seconds, read_started)
    } else {
        (job.layout, 0.0, Instant::now())
    };

    if !stats.input_fully_scanned {
        loop {
            if settings.reads_per_file > 0
                && stats.scanned_records >= settings.reads_per_file as u64
            {
                break;
            }
            let Some((seq, qual)) = reader
                .next()
                .with_context(|| format!("library {name}, {}", path.display()))?
            else {
                stats.input_fully_scanned = true;
                break;
            };
            stats.scanned_records += 1;
            let code = to_code(rules.extract(seq, qual, layout, MIN_BASE_QUALITY));
            accumulate(code, &mut stats, &mut counts, dense_capacity);
            progress.record_batch(stats.scanned_records);
        }
    }
    if !stats.input_fully_scanned {
        // Check the boundary without parsing another record. Errors from the
        // unread tail leave the capped scan unconfirmed.
        stats.input_fully_scanned = reader.at_eof().unwrap_or(false);
        stats.record_limit_reached = !stats.input_fully_scanned;
    }
    let read_seconds = read_started.elapsed().as_secs_f64();
    let timing = FileTiming {
        library: job.name.clone(),
        path: path.to_path_buf(),
        detect_seconds,
        read_seconds,
        scan_seconds: started.elapsed().as_secs_f64(),
        scanned_records: stats.scanned_records,
    };
    progress.finish_file(stats.scanned_records);
    Ok((stats, counts, timing))
}

/// Default worker count is bounded so that per-file count tables do not
/// multiply peak memory without an explicit --threads value.
pub fn auto_threads(file_count: usize) -> usize {
    let cpus = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    cpus.min(file_count).clamp(1, 8)
}

#[allow(clippy::too_many_arguments)]
fn absorb_and_finalize(
    index: usize,
    outcome: ScanResult,
    jobs: &[FileJob],
    libraries: &[LibrarySpec],
    per_library: &[Vec<usize>],
    stats_slots: &mut [Option<FileStats>],
    merged: &mut [CountTable],
    errors: &mut [Option<anyhow::Error>],
    timing_slots: &mut [Option<FileTiming>],
    remaining_files: &mut [usize],
    library_failed: &mut [bool],
    profile_slots: &mut [Option<Profile>],
    settings: Settings,
    dense_capacity: Option<usize>,
) {
    let lib = jobs[index].library;
    match outcome {
        Ok((stats, local, timing)) => {
            stats_slots[index] = Some(stats);
            timing_slots[index] = Some(timing);
            merged[lib].merge_from(local, dense_capacity);
        }
        Err(error) => {
            errors[index] = Some(error);
            library_failed[lib] = true;
        }
    }
    remaining_files[lib] -= 1;
    if remaining_files[lib] == 0 && !library_failed[lib] {
        let mut files = Vec::with_capacity(per_library[lib].len());
        for &job_index in &per_library[lib] {
            if let Some(stats) = stats_slots[job_index].take() {
                files.push(stats);
            }
        }
        let counts = std::mem::take(&mut merged[lib]);
        profile_slots[lib] = Some(assemble(&libraries[lib], files, counts, settings));
    }
}

/// Scan every FASTQ file with a bounded thread pool (grouped by library and
/// ordered largest-first to reduce tail latency), merging and finalizing each
/// library as soon as its last lane completes.
pub fn build_all(
    libraries: Vec<LibrarySpec>,
    settings: Settings,
    rules: &BarcodeRules,
    threads: usize,
    progress: &ScanProgress,
) -> Result<(Vec<Profile>, BuildTimings)> {
    let build_started = Instant::now();
    let dense_capacity = rules.dense_capacity();
    let mut jobs: Vec<FileJob> = Vec::new();
    for (index, library) in libraries.iter().enumerate() {
        for path in &library.paths {
            let bytes = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
            jobs.push(FileJob {
                library: index,
                name: library.name.clone(),
                path: path.clone(),
                layout: library.layout,
                bytes,
            });
        }
    }
    let mut per_library: Vec<Vec<usize>> = (0..libraries.len()).map(|_| Vec::new()).collect();
    let mut library_bytes: Vec<u64> = vec![0; libraries.len()];
    for (index, job) in jobs.iter().enumerate() {
        per_library[job.library].push(index);
        library_bytes[job.library] = library_bytes[job.library].saturating_add(job.bytes);
    }
    let mut lib_order: Vec<usize> = (0..libraries.len()).collect();
    lib_order.sort_by(|&a, &b| library_bytes[b].cmp(&library_bytes[a]).then(a.cmp(&b)));
    let mut schedule = Vec::with_capacity(jobs.len());
    for lib in lib_order {
        let mut lib_jobs = per_library[lib].clone();
        lib_jobs.sort_by(|&a, &b| jobs[b].bytes.cmp(&jobs[a].bytes).then(a.cmp(&b)));
        schedule.extend(lib_jobs);
    }

    let mut stats_slots: Vec<Option<FileStats>> = (0..jobs.len()).map(|_| None).collect();
    let mut merged: Vec<CountTable> = (0..libraries.len()).map(|_| CountTable::new()).collect();
    let mut errors: Vec<Option<anyhow::Error>> = (0..jobs.len()).map(|_| None).collect();
    let mut timing_slots: Vec<Option<FileTiming>> = (0..jobs.len()).map(|_| None).collect();
    let mut remaining_files: Vec<usize> = per_library.iter().map(Vec::len).collect();
    let mut library_failed: Vec<bool> = vec![false; libraries.len()];
    let mut profile_slots: Vec<Option<Profile>> = (0..libraries.len()).map(|_| None).collect();
    let mut merge_seconds = 0.0;

    if threads <= 1 || jobs.len() <= 1 {
        for index in schedule {
            let outcome = scan_file(&jobs[index], settings, rules, progress);
            let merge_started = Instant::now();
            absorb_and_finalize(
                index,
                outcome,
                &jobs,
                &libraries,
                &per_library,
                &mut stats_slots,
                &mut merged,
                &mut errors,
                &mut timing_slots,
                &mut remaining_files,
                &mut library_failed,
                &mut profile_slots,
                settings,
                dense_capacity,
            );
            merge_seconds += merge_started.elapsed().as_secs_f64();
        }
    } else {
        use std::collections::VecDeque;
        use std::sync::{mpsc, Mutex};
        let pending: Mutex<VecDeque<usize>> = Mutex::new(schedule.into());
        // Rendezvous: workers retain at most one local table each; completed
        // tables cannot accumulate in an unbounded result queue.
        let (tx, rx) = mpsc::sync_channel(0);
        std::thread::scope(|scope| {
            for _ in 0..threads.min(jobs.len()) {
                let tx = tx.clone();
                let pending = &pending;
                let jobs = &jobs;
                scope.spawn(move || loop {
                    let next = pending
                        .lock()
                        .unwrap_or_else(|error| error.into_inner())
                        .pop_front();
                    let Some(index) = next else { break };
                    let outcome = scan_file(&jobs[index], settings, rules, progress);
                    if tx.send((index, outcome)).is_err() {
                        break;
                    }
                });
            }
            drop(tx);
            for (index, outcome) in rx {
                let merge_started = Instant::now();
                absorb_and_finalize(
                    index,
                    outcome,
                    &jobs,
                    &libraries,
                    &per_library,
                    &mut stats_slots,
                    &mut merged,
                    &mut errors,
                    &mut timing_slots,
                    &mut remaining_files,
                    &mut library_failed,
                    &mut profile_slots,
                    settings,
                    dense_capacity,
                );
                merge_seconds += merge_started.elapsed().as_secs_f64();
            }
        });
    }

    for (index, library_jobs) in per_library.iter().enumerate() {
        for &job_index in library_jobs {
            if let Some(error) = errors[job_index].take() {
                return Err(error);
            }
        }
        if profile_slots[index].is_none() {
            let mut files = Vec::new();
            for &job_index in library_jobs {
                files.push(
                    stats_slots[job_index].take().ok_or_else(|| {
                        anyhow::anyhow!("missing scan result for job {job_index}")
                    })?,
                );
            }
            let counts = std::mem::take(&mut merged[index]);
            profile_slots[index] = Some(assemble(&libraries[index], files, counts, settings));
        }
    }

    let profiles: Vec<Profile> = profile_slots
        .into_iter()
        .map(|slot| slot.expect("assembled profile"))
        .collect();
    Ok((
        profiles,
        BuildTimings {
            scan_wall_seconds: build_started.elapsed().as_secs_f64(),
            merge_seconds,
            files: timing_slots.into_iter().flatten().collect(),
        },
    ))
}

fn assemble(
    library: &LibrarySpec,
    files: Vec<FileStats>,
    mut counts: CountTable,
    settings: Settings,
) -> Profile {
    let observed_barcodes = counts.len();
    counts.retain_min_support(settings.min_support);
    let mut supported_reads = 0u64;
    let mut norm_sq = 0u128;
    let mut max_count = 0u32;
    let mut first_count = None;
    let mut uniform = true;
    counts.for_each(|_, count| {
        supported_reads += u64::from(count);
        let c = u128::from(count);
        norm_sq += c * c;
        if count > max_count {
            max_count = count;
        }
        match first_count {
            None => first_count = Some(count),
            Some(first) if first != count => uniform = false,
            _ => {}
        }
    });
    let uniform_count = if uniform { first_count } else { None };
    let norm = (norm_sq as f64).sqrt();
    let log_norm = log_norm_for(&counts);
    let abundance_tiers = abundance_tiers(&counts);
    let count_effective_barcodes = (norm > 0.0).then(|| {
        (supported_reads as f64 / norm)
            .powi(2)
            .min(counts.len() as f64)
    });
    let largest_barcode_read_fraction =
        (supported_reads > 0).then(|| f64::from(max_count) / supported_reads as f64);
    Profile {
        name: library.name.clone(),
        sample: library.sample.clone(),
        role: library.role,
        directory: library.directory.clone(),
        files,
        r1_files: library.r1_files.clone(),
        r2_files: library.r2_files.clone(),
        observed_barcodes,
        supported_barcodes: counts.len(),
        supported_reads,
        counts,
        norm,
        log_norm,
        uniform_count,
        abundance_tiers,
        count_effective_barcodes,
        largest_barcode_read_fraction,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scan_progress_combines_full_batches_and_file_remainders() {
        let progress = ScanProgress::default();
        let batch = ScanProgress::READ_BATCH;
        progress.record_batch(batch - 1);
        assert_eq!(progress.snapshot(), (0, 0));
        progress.record_batch(batch);
        assert_eq!(progress.snapshot(), (0, batch));
        progress.finish_file(7);
        assert_eq!(progress.snapshot(), (1, batch + 7));
        progress.finish_file(batch + 3);
        assert_eq!(progress.snapshot(), (2, batch + 10));
    }

    #[test]
    fn abundance_cutoffs_include_all_boundary_ties_and_empty_is_safe() {
        let mut counts = CountTable::new();
        for i in 0..1200u32 {
            let copies = if i < 20 { 30 } else { 3 };
            for _ in 0..copies {
                counts.increment(i, None);
            }
        }
        let tiers = abundance_tiers(&counts);
        assert_eq!(tiers[0].minimum_count, 3);
        assert_eq!(tiers[0].included_barcodes, 1200);
        let empty = CountTable::new();
        assert!(abundance_tiers(&empty)
            .iter()
            .all(|t| t.included_barcodes == 0));
        assert_eq!(log_norm_for(&empty), 0.0);
    }

    #[test]
    fn top_counts_matches_full_sort_including_ties() {
        let mut counts = CountTable::new();
        let mut expected = Vec::new();
        for i in 0..1000u32 {
            let val = i % 7;
            if val > 0 {
                for _ in 0..val {
                    counts.increment(i, None);
                }
                expected.push(val);
            }
        }
        expected.sort_unstable_by(|a, b| b.cmp(a));
        for n in [1, 17, 1000, 2000] {
            assert_eq!(
                top_counts(&counts, n),
                expected.iter().take(n).copied().collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn count_table_promotes_merges_and_demotes_cleanly() {
        let cap = DENSE_PROMOTE_THRESHOLD + 1000;
        let mut a = CountTable::new();
        for i in 0..DENSE_PROMOTE_THRESHOLD as u32 {
            a.increment(i, Some(cap));
        }
        assert!(matches!(a, CountTable::Dense { .. }));
        assert_eq!(a.len(), DENSE_PROMOTE_THRESHOLD);

        let mut b = CountTable::new();
        for i in 0..10u32 {
            b.increment(i, Some(cap));
            b.increment(i, Some(cap));
            b.increment(i, Some(cap));
        }
        a.merge_from(b, Some(cap));
        a.retain_min_support(3);
        assert!(matches!(a, CountTable::Sparse(_)));
        assert_eq!(a.len(), 10);
    }
}
