use crate::input::{library_name, OLIGO_ROLE};
use crate::profile::{log_weight, CountTable, Profile};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

fn fraction(n: f64, d: f64) -> Option<f64> {
    (d > 0.0).then(|| (n / d).clamp(0.0, 1.0))
}

#[derive(Deserialize, Serialize)]
pub struct Pair {
    pub cdna: String,
    pub oligo: String,
    /// True when both libraries come from the same sample directory.
    pub expected_pair: bool,
    pub shared_barcodes: usize,
    pub barcode_jaccard: Option<f64>,
    #[serde(default)]
    pub top_barcode_jaccard: Option<f64>,
    pub cdna_barcode_coverage: Option<f64>,
    pub oligo_barcode_coverage: Option<f64>,
    pub cdna_read_coverage: Option<f64>,
    pub oligo_read_coverage: Option<f64>,
    pub count_cosine: Option<f64>,
    pub log_count_cosine: Option<f64>,
    pub abundance_overlaps: Vec<AbundanceOverlap>,
    pub sufficient_barcode_count: bool,
    pub partial_sampling: bool,
    /// Quantity safeguard only, not a calibrated compatibility threshold.
    pub sufficient_shared_barcode_count: bool,
    #[serde(default)]
    pub random_baseline: Option<RandomBaseline>,
}

impl Pair {
    /// Top-K (10,000) barcode Jaccard when abundance tiers are present,
    /// falling back to full-set `barcode_jaccard` for synthetic/tierless inputs.
    pub fn effective_top_jaccard(&self) -> Option<f64> {
        if self.top_barcode_jaccard.is_some() {
            return self.top_barcode_jaccard;
        }
        if let Some(a) = self
            .abundance_overlaps
            .iter()
            .find(|a| a.requested_top == crate::profile::TOP_BARCODES)
        {
            let union = (a.cdna_barcodes + a.oligo_barcodes).saturating_sub(a.shared_barcodes);
            return fraction(a.shared_barcodes as f64, union as f64);
        }
        self.barcode_jaccard
    }
}

pub const TOTAL_BARCODE_COMBINATIONS: usize =
    crate::barcode::WHITELIST_SEGMENTS * crate::barcode::WHITELIST_SEGMENTS; // 2,359,296

/// Random uniform baseline under the null hypothesis of independent barcode allocation.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
pub struct RandomBaseline {
    pub total_combinations: usize,
    pub expected_shared_barcodes: f64,
    pub standard_deviation: f64,
    pub z_score: Option<f64>,
    pub fold_enrichment: Option<f64>,
    pub minimum_shared_barcodes: usize,
    pub maximum_shared_barcodes: usize,
    pub maximum_fold_enrichment: f64,
    pub overlap_is_deterministic: bool,
}

pub fn compute_random_baseline(
    cdna_supported: usize,
    oligo_supported: usize,
    shared_barcodes: usize,
) -> Option<RandomBaseline> {
    let universe = TOTAL_BARCODE_COMBINATIONS;
    if cdna_supported == 0
        || oligo_supported == 0
        || cdna_supported > universe
        || oligo_supported > universe
    {
        return None;
    }
    let minimum_shared = (cdna_supported + oligo_supported).saturating_sub(universe);
    let maximum_shared = cdna_supported.min(oligo_supported);
    if shared_barcodes < minimum_shared || shared_barcodes > maximum_shared {
        return None;
    }
    let total = TOTAL_BARCODE_COMBINATIONS as f64;
    let k = cdna_supported as f64;
    let n = oligo_supported as f64;
    let expected = (k * n) / total;
    let variance = (k * n * (total - k) * (total - n)) / (total * total * (total - 1.0));
    let sd = variance.max(0.0).sqrt();
    let fold_enrichment = (expected > 0.0).then(|| shared_barcodes as f64 / expected);
    let z_score = (sd > 0.0).then(|| (shared_barcodes as f64 - expected) / sd);

    Some(RandomBaseline {
        total_combinations: TOTAL_BARCODE_COMBINATIONS,
        expected_shared_barcodes: expected,
        standard_deviation: sd,
        z_score,
        fold_enrichment,
        minimum_shared_barcodes: minimum_shared,
        maximum_shared_barcodes: maximum_shared,
        maximum_fold_enrichment: maximum_shared as f64 / expected,
        overlap_is_deterministic: minimum_shared == maximum_shared,
    })
}

#[derive(Deserialize, Serialize)]
pub struct AbundanceOverlap {
    pub requested_top: usize,
    pub cdna_barcodes: usize,
    pub oligo_barcodes: usize,
    pub shared_barcodes: usize,
    pub overlap: Option<f64>,
}

pub fn compare(cdna: &Profile, oligo: &Profile, min_distinct: usize, c4_baseline: bool) -> Pair {
    let mut shared = 0;
    let mut log_dot = 0u128;
    let mut tier_shared = vec![0; cdna.abundance_tiers.len()];
    let tier_filters: Vec<_> = cdna
        .abundance_tiers
        .iter()
        .zip(&oligo.abundance_tiers)
        .enumerate()
        .filter(|(_, (c, o))| {
            c.included_barcodes != cdna.counts.len() || o.included_barcodes != oligo.counts.len()
        })
        .map(|(index, (c, o))| (index, c.minimum_count, o.minimum_count))
        .collect();
    let uniform_log_weights = match (cdna.uniform_count, oligo.uniform_count) {
        (Some(l), Some(r)) => Some((log_weight(l), log_weight(r))),
        _ => None,
    };
    let (mut cdna_reads, mut oligo_reads, mut dot) = (0u64, 0u64, 0u128);
    let mut accumulate_pair = |left: u32, right: u32| {
        shared += 1;
        cdna_reads += u64::from(left);
        oligo_reads += u64::from(right);
        dot += u128::from(left) * u128::from(right);
        if uniform_log_weights.is_none() {
            log_dot += u128::from(log_weight(left)) * u128::from(log_weight(right));
        }
        for &(index, minimum_left, minimum_right) in &tier_filters {
            if u64::from(left) >= minimum_left && u64::from(right) >= minimum_right {
                tier_shared[index] += 1;
            }
        }
    };
    match (&cdna.counts, &oligo.counts) {
        (CountTable::Dense { counts: a, .. }, CountTable::Dense { counts: b, .. }) => {
            for (&left, &right) in a.iter().zip(b.iter()) {
                if left > 0 && right > 0 {
                    accumulate_pair(left, right);
                }
            }
        }
        (CountTable::Sparse(s), CountTable::Dense { counts: d, .. }) => {
            for (&key, &left) in s {
                let right = d[key as usize];
                if right > 0 {
                    accumulate_pair(left, right);
                }
            }
        }
        (CountTable::Dense { counts: d, .. }, CountTable::Sparse(s)) => {
            for (&key, &right) in s {
                let left = d[key as usize];
                if left > 0 {
                    accumulate_pair(left, right);
                }
            }
        }
        (CountTable::Sparse(a), CountTable::Sparse(b)) => {
            if a.len() <= b.len() {
                for (key, &left) in a {
                    if let Some(&right) = b.get(key) {
                        accumulate_pair(left, right);
                    }
                }
            } else {
                for (key, &right) in b {
                    if let Some(&left) = a.get(key) {
                        accumulate_pair(left, right);
                    }
                }
            }
        }
    }
    if let Some((left, right)) = uniform_log_weights {
        log_dot = shared as u128 * u128::from(left) * u128::from(right);
    }
    for (index, (c, o)) in cdna
        .abundance_tiers
        .iter()
        .zip(&oligo.abundance_tiers)
        .enumerate()
    {
        if c.included_barcodes == cdna.counts.len() && o.included_barcodes == oligo.counts.len() {
            tier_shared[index] = shared;
        }
    }
    let barcode_jaccard = fraction(
        shared as f64,
        (cdna.counts.len() + oligo.counts.len() - shared) as f64,
    );
    let abundance_overlaps: Vec<AbundanceOverlap> = cdna
        .abundance_tiers
        .iter()
        .zip(&oligo.abundance_tiers)
        .enumerate()
        .map(|(i, (c, o))| AbundanceOverlap {
            requested_top: c.requested_top,
            cdna_barcodes: c.included_barcodes,
            oligo_barcodes: o.included_barcodes,
            shared_barcodes: tier_shared[i],
            overlap: fraction(
                tier_shared[i] as f64,
                c.included_barcodes.min(o.included_barcodes) as f64,
            ),
        })
        .collect();
    let top_barcode_jaccard = abundance_overlaps
        .iter()
        .find(|a| a.requested_top == crate::profile::TOP_BARCODES)
        .and_then(|a| {
            let union = (a.cdna_barcodes + a.oligo_barcodes).saturating_sub(a.shared_barcodes);
            fraction(a.shared_barcodes as f64, union as f64)
        })
        .or(barcode_jaccard);
    Pair {
        cdna: cdna.name.clone(),
        oligo: oligo.name.clone(),
        expected_pair: cdna.sample == oligo.sample && cdna.role != oligo.role,
        shared_barcodes: shared,
        sufficient_shared_barcode_count: shared >= min_distinct,
        barcode_jaccard,
        top_barcode_jaccard,
        cdna_barcode_coverage: fraction(shared as f64, cdna.counts.len() as f64),
        oligo_barcode_coverage: fraction(shared as f64, oligo.counts.len() as f64),
        cdna_read_coverage: fraction(cdna_reads as f64, cdna.supported_reads as f64),
        oligo_read_coverage: fraction(oligo_reads as f64, oligo.supported_reads as f64),
        count_cosine: fraction(dot as f64, cdna.norm * oligo.norm),
        log_count_cosine: fraction(log_dot as f64, cdna.log_norm * oligo.log_norm),
        abundance_overlaps,
        partial_sampling: cdna
            .files
            .iter()
            .chain(&oligo.files)
            .any(|f| !f.input_fully_scanned),
        sufficient_barcode_count: cdna.counts.len() >= min_distinct
            && oligo.counts.len() >= min_distinct,
        random_baseline: if c4_baseline {
            compute_random_baseline(cdna.counts.len(), oligo.counts.len(), shared)
        } else {
            None
        },
    }
}

#[derive(Serialize)]
pub struct Ranking {
    pub cdna: String,
    pub status: &'static str,
    pub eligible_candidates: Vec<String>,
    pub metric_leaders: BTreeMap<&'static str, Vec<String>>,
    pub preferred_candidate: Option<String>,
    /// Descriptive unique count_cosine leader across >= 2 eligible candidates; not confirmation.
    pub count_cosine_leader: Option<String>,
    /// A tie containing the count_cosine leader is compatible (true), not unique support.
    pub overlap_agrees: Option<bool>,
    pub coverage_agrees: Option<bool>,
    pub log_cosine_agrees: Option<bool>,
    pub diagnostic_warnings: Vec<&'static str>,
    pub coverage_margin: Option<f64>,
    /// Metrics with a non-tied candidate spread; descriptive for one candidate.
    pub informative_metrics: Vec<&'static str>,
    pub ranking_basis: &'static str,
    pub count_cosine_margin: Option<f64>,
    pub count_cosine_ratio: Option<f64>,
    pub log_count_cosine_margin: Option<f64>,
    /// `<sample>/oligo` implied by the sample directory, when it exists.
    pub expected_candidate: Option<String>,
    pub expected_pair_assessment: &'static str,
}

type Metric = (&'static str, fn(&Pair) -> f64);

pub fn rank(cdna_name: &str, sample: &str, pairs: &[Pair]) -> Ranking {
    let mut eligible: Vec<_> = pairs
        .iter()
        .filter(|p| p.cdna == cdna_name && p.sufficient_barcode_count)
        .collect();
    eligible.sort_by(|a, b| a.oligo.cmp(&b.oligo));
    let mut leaders = BTreeMap::new();
    let metrics: [Metric; 4] = [
        ("cdna_read_coverage", |p| {
            p.cdna_read_coverage.unwrap_or(0.0)
        }),
        ("top_barcode_jaccard", |p| {
            p.effective_top_jaccard().unwrap_or(0.0)
        }),
        ("count_cosine", |p| p.count_cosine.unwrap_or(0.0)),
        ("log_count_cosine", |p| p.log_count_cosine.unwrap_or(0.0)),
    ];
    let mut coverage_margin = None;
    let mut count_cosine_margin = None;
    let mut count_cosine_ratio = None;
    let mut log_count_cosine_margin = None;
    let mut informative_metrics = Vec::new();
    for (name, value) in metrics {
        let mut sorted = eligible.clone();
        sorted.sort_by(|a, b| value(b).total_cmp(&value(a)).then(a.oligo.cmp(&b.oligo)));
        let top = sorted.first().map(|p| value(p));
        let tied: Vec<_> = sorted
            .iter()
            .filter(|p| top.is_some_and(|best| (value(p) - best).abs() <= 1e-12))
            .map(|p| p.oligo.clone())
            .collect();
        if name == "cdna_read_coverage" && sorted.len() >= 2 {
            coverage_margin = Some(value(sorted[0]) - value(sorted[1]));
        }
        if sorted.len() >= 2 {
            let margin = Some(value(sorted[0]) - value(sorted[1]));
            if name == "count_cosine" {
                count_cosine_margin = margin;
                let top_val = value(sorted[0]);
                let second_val = value(sorted[1]);
                count_cosine_ratio = (second_val > 0.0).then(|| top_val / second_val);
            }
            if name == "log_count_cosine" {
                log_count_cosine_margin = margin;
            }
            if tied.len() < sorted.len() {
                informative_metrics.push(name);
            }
        }
        leaders.insert(name, tied);
    }
    let ranking_basis = if eligible.len() < 2 {
        "descriptive_only"
    } else if leaders["count_cosine"].len() == eligible.len() {
        "no_discriminating_abundance_metrics"
    } else {
        "abundance_only"
    };
    // Primary decision: count_cosine (raw count cosine similarity).
    // Log-count cosine, Jaccard, and read coverage are diagnostics.
    let count_leaders = &leaders["count_cosine"];
    let count_cosine_leader =
        (eligible.len() >= 2 && count_leaders.len() == 1).then(|| count_leaders[0].clone());

    let overlap_agrees = count_cosine_leader
        .as_ref()
        .map(|candidate| leaders["top_barcode_jaccard"].contains(candidate));
    let coverage_agrees = count_cosine_leader
        .as_ref()
        .map(|candidate| leaders["cdna_read_coverage"].contains(candidate));
    let log_cosine_agrees = count_cosine_leader
        .as_ref()
        .map(|candidate| leaders["log_count_cosine"].contains(candidate));

    let mut diagnostic_warnings = Vec::new();
    if log_cosine_agrees == Some(false) {
        diagnostic_warnings.push("log_cosine_disagrees_with_count_cosine");
    }
    if overlap_agrees == Some(false) {
        diagnostic_warnings.push("top_jaccard_disagrees_with_count_cosine");
    }
    if coverage_agrees == Some(false) {
        diagnostic_warnings.push("read_coverage_disagrees_with_count_cosine");
    }
    let single_baseline = (eligible.len() == 1)
        .then(|| eligible[0].random_baseline)
        .flatten();
    if single_baseline.is_some_and(|baseline| baseline.overlap_is_deterministic) {
        diagnostic_warnings.push("random_baseline_no_discrimination");
    }
    let status = if eligible.is_empty() {
        "insufficient_data"
    } else if !eligible.iter().any(|p| p.shared_barcodes > 0) {
        "no_shared_barcodes"
    } else if eligible.len() == 1 {
        "single_candidate_unresolved"
    } else if count_leaders.len() > 1 {
        "tied_candidates"
    } else if !eligible
        .iter()
        .any(|p| p.oligo == count_leaders[0] && p.sufficient_shared_barcode_count)
    {
        "insufficient_shared_barcodes"
    } else if eligible.iter().any(|p| p.partial_sampling) {
        "cosine_preferred_sampled_unconfirmed"
    } else {
        "cosine_preferred_unvalidated"
    };
    let preferred = if status == "cosine_preferred_unvalidated" {
        count_leaders.first().cloned()
    } else {
        None
    };
    let expected = library_name(sample, OLIGO_ROLE);
    let expected_present = pairs
        .iter()
        .any(|p| p.cdna == cdna_name && p.oligo == expected);
    let expected_pair_assessment = match (expected_present, preferred.as_deref()) {
        (false, _) => "expected_candidate_missing",
        (true, Some(chosen)) if chosen == expected => "expected_pair_supported",
        (true, Some(_)) => "suspected_cross_sample_pairing",
        (true, None) => "unresolved",
    };
    Ranking {
        cdna: cdna_name.to_owned(),
        status,
        eligible_candidates: eligible.iter().map(|p| p.oligo.clone()).collect(),
        metric_leaders: leaders,
        preferred_candidate: preferred,
        count_cosine_leader,
        overlap_agrees,
        coverage_agrees,
        log_cosine_agrees,
        diagnostic_warnings,
        coverage_margin,
        informative_metrics,
        ranking_basis,
        count_cosine_margin,
        count_cosine_ratio,
        log_count_cosine_margin,
        expected_candidate: expected_present.then_some(expected),
        expected_pair_assessment,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::CDNA_ROLE;
    use crate::profile::FastMap;
    fn compare(cdna: &Profile, oligo: &Profile, min_distinct: usize) -> Pair {
        super::compare(cdna, oligo, min_distinct, true)
    }

    fn rank(cdna: &Profile, pairs: &[Pair]) -> Ranking {
        super::rank(&cdna.name, &cdna.sample, pairs)
    }
    fn profile(name: &str, sample: &str, role: &'static str, items: &[(u64, u64)]) -> Profile {
        let map: FastMap<u32, u32> = items.iter().map(|&(k, v)| (k as u32, v as u32)).collect();
        let supported_reads = map.values().map(|&v| u64::from(v)).sum();
        let norm = (map
            .values()
            .map(|&n| u128::from(n) * u128::from(n))
            .sum::<u128>() as f64)
            .sqrt();
        let mut first = None;
        let mut uniform = true;
        for &v in map.values() {
            match first {
                None => first = Some(v),
                Some(f) if f != v => uniform = false,
                _ => {}
            }
        }
        let counts = CountTable::Sparse(map);
        let log_norm = crate::profile::log_norm_for(&counts);
        Profile {
            name: name.into(),
            sample: sample.into(),
            role,
            directory: std::path::PathBuf::new(),
            files: vec![],
            r1_files: None,
            r2_files: vec![],
            observed_barcodes: counts.len(),
            supported_barcodes: counts.len(),
            supported_reads,
            norm,
            log_norm,
            uniform_count: if uniform { first } else { None },
            abundance_tiers: vec![],
            count_effective_barcodes: None,
            largest_barcode_read_fraction: None,
            counts,
        }
    }

    #[test]
    fn dense_and_sparse_compare_produce_identical_pairs() {
        let items_c = [(1, 100), (2, 10), (5, 7), (9, 3)];
        let items_o = [(1, 20), (2, 50), (5, 1), (12, 8)];
        let to_dense = |mut p: Profile, cap: usize| {
            let mut dense = vec![0u32; cap];
            let mut nz = 0;
            p.counts.for_each(|k, v| {
                dense[k as usize] = v;
                nz += 1;
            });
            p.counts = CountTable::Dense {
                counts: dense,
                non_zero: nz,
            };
            p
        };
        let cs = profile("c/cDNA", "c", CDNA_ROLE, &items_c);
        let os = profile("o/oligo", "o", OLIGO_ROLE, &items_o);
        let cd = to_dense(profile("c/cDNA", "c", CDNA_ROLE, &items_c), 32);
        let od = to_dense(profile("o/oligo", "o", OLIGO_ROLE, &items_o), 32);
        let base = serde_json::to_value(compare(&cs, &os, 1)).unwrap();
        for pair in [
            compare(&cs, &od, 1),
            compare(&cd, &os, 1),
            compare(&cd, &od, 1),
        ] {
            assert_eq!(serde_json::to_value(pair).unwrap(), base);
        }
    }
    #[test]
    fn weighted_coverage_rank_and_ties() {
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 90), (2, 10)]);
        let good = profile("good", "good", OLIGO_ROLE, &[(1, 20)]);
        let bad = profile("bad", "bad", OLIGO_ROLE, &[(2, 20)]);
        let pairs = vec![compare(&c, &bad, 1), compare(&c, &good, 1)];
        assert_eq!(pairs[1].cdna_read_coverage, Some(0.9));
        assert_eq!(pairs[1].barcode_jaccard, Some(0.5));
        assert!(!pairs[0].expected_pair);
        let ranking = rank(&c, &pairs);
        assert_eq!(ranking.preferred_candidate.as_deref(), Some("good"));
        assert!((ranking.coverage_margin.unwrap() - 0.8).abs() < 1e-12);
        let ties = vec![
            compare(&c, &good, 1),
            compare(
                &c,
                &profile("also_good", "also_good", OLIGO_ROLE, &[(1, 30)]),
                1,
            ),
        ];
        assert_eq!(rank(&c, &ties).metric_leaders["count_cosine"].len(), 2);
    }
    #[test]
    fn broad_background_is_not_automatically_selected() {
        let c = profile(
            "c/cDNA",
            "c",
            CDNA_ROLE,
            &(0..200).map(|i| (i, 3)).collect::<Vec<_>>(),
        );
        let expected = profile(
            "expected",
            "expected",
            OLIGO_ROLE,
            &(0..180).map(|i| (i, 3)).collect::<Vec<_>>(),
        );
        let broad = profile(
            "broad",
            "broad",
            OLIGO_ROLE,
            &(0..2000).map(|i| (i, 3)).collect::<Vec<_>>(),
        );
        let pairs = vec![compare(&c, &expected, 100), compare(&c, &broad, 100)];
        let result = rank(&c, &pairs);
        assert_eq!(result.status, "cosine_preferred_unvalidated");
        assert_eq!(result.preferred_candidate.as_deref(), Some("expected"));
        assert_eq!(result.overlap_agrees, Some(true));
        assert_eq!(result.coverage_agrees, Some(false));
        assert_eq!(
            result.diagnostic_warnings,
            ["read_coverage_disagrees_with_count_cosine"]
        );
        assert_eq!(result.metric_leaders["cdna_read_coverage"], ["broad"]);
        assert_eq!(result.metric_leaders["top_barcode_jaccard"], ["expected"]);
    }
    #[test]
    fn partial_sampling_does_not_confirm_preference_even_when_metrics_agree() {
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let expected = profile("expected", "expected", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let wrong = profile("wrong", "wrong", OLIGO_ROLE, &[(3, 3), (4, 3)]);
        let mut pairs = vec![compare(&c, &expected, 2), compare(&c, &wrong, 2)];
        pairs[0].partial_sampling = true;
        let result = rank(&c, &pairs);
        assert_eq!(result.status, "cosine_preferred_sampled_unconfirmed");
        assert!(result.preferred_candidate.is_none());
        assert_eq!(result.metric_leaders["count_cosine"], ["expected"]);
    }
    #[test]
    fn no_overlap_and_ties_never_select_a_preferred_candidate() {
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let a = profile("a", "a", OLIGO_ROLE, &[(3, 3), (4, 3)]);
        let b = profile("b", "b", OLIGO_ROLE, &[(5, 3), (6, 3)]);
        let no_overlap = rank(&c, &[compare(&c, &a, 2), compare(&c, &b, 2)]);
        assert_eq!(no_overlap.status, "no_shared_barcodes");
        assert!(no_overlap.preferred_candidate.is_none());
        let identical = profile("a", "a", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let also_identical = profile("b", "b", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let tied = rank(
            &c,
            &[compare(&c, &identical, 2), compare(&c, &also_identical, 2)],
        );
        assert_eq!(tied.status, "tied_candidates");
        assert!(tied.preferred_candidate.is_none());
    }
    #[test]
    fn directory_pairing_is_assessed_against_the_expected_oligo() {
        let c = profile("S1/cDNA", "S1", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let own = profile("S1/oligo", "S1", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let other = profile("S2/oligo", "S2", OLIGO_ROLE, &[(3, 3), (4, 3)]);
        let pairs = vec![compare(&c, &own, 2), compare(&c, &other, 2)];
        assert!(pairs[0].expected_pair);
        assert!(!pairs[1].expected_pair);
        let ranking = rank(&c, &pairs);
        assert_eq!(ranking.expected_candidate.as_deref(), Some("S1/oligo"));
        assert_eq!(ranking.preferred_candidate.as_deref(), Some("S1/oligo"));
        assert_eq!(ranking.expected_pair_assessment, "expected_pair_supported");

        let swapped_own = profile("S1/oligo", "S1", OLIGO_ROLE, &[(3, 3), (4, 3)]);
        let swapped_other = profile("S2/oligo", "S2", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let swapped = vec![compare(&c, &swapped_own, 2), compare(&c, &swapped_other, 2)];
        let ranking = rank(&c, &swapped);
        assert_eq!(ranking.preferred_candidate.as_deref(), Some("S2/oligo"));
        assert_eq!(
            ranking.expected_pair_assessment,
            "suspected_cross_sample_pairing"
        );

        let missing = rank(&c, &[compare(&c, &other, 2)]);
        assert_eq!(missing.expected_candidate, None);
        assert_eq!(
            missing.expected_pair_assessment,
            "expected_candidate_missing"
        );
    }
    #[test]
    fn weak_consensus_is_rejected_and_shared_floor_is_inclusive() {
        let items = |start, count| (start..start + count).map(|i| (i, 3)).collect::<Vec<_>>();
        let c = profile("S1/cDNA", "S1", CDNA_ROLE, &items(0, 200));
        let wrong = profile("S2/oligo", "S2", OLIGO_ROLE, &items(1000, 200));
        for shared in [1, 99, 100] {
            let mut own_items = items(0, shared);
            own_items.extend(items(300, 200 - shared));
            let own = profile("S1/oligo", "S1", OLIGO_ROLE, &own_items);
            let pairs = [compare(&c, &own, 100), compare(&c, &wrong, 100)];
            let ranked = rank(&c, &pairs);
            assert_eq!(ranked.metric_leaders["count_cosine"], ["S1/oligo"]);
            if shared < 100 {
                assert_eq!(ranked.status, "insufficient_shared_barcodes");
                assert!(ranked.preferred_candidate.is_none());
                assert_eq!(ranked.expected_pair_assessment, "unresolved");
            } else {
                assert_eq!(ranked.status, "cosine_preferred_unvalidated");
            }
            assert_eq!(rank(&c, &pairs[..1]).status, "single_candidate_unresolved");
        }
    }

    #[test]
    fn smaller_set_iteration_preserves_directional_read_coverages() {
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 90), (2, 10), (3, 100)]);
        let o = profile("o/oligo", "o", OLIGO_ROLE, &[(1, 4), (4, 6)]);
        let pair = compare(&c, &o, 1);
        assert_eq!(pair.shared_barcodes, 1);
        assert_eq!(pair.cdna_read_coverage, Some(0.45));
        assert_eq!(pair.oligo_read_coverage, Some(0.4));
        assert_eq!(pair.barcode_jaccard, Some(0.25));
        let reversed = compare(&o, &c, 1);
        assert_eq!(reversed.cdna_read_coverage, pair.oligo_read_coverage);
        assert_eq!(reversed.oligo_read_coverage, pair.cdna_read_coverage);
        assert_eq!(reversed.count_cosine, pair.count_cosine);
    }

    #[test]
    fn identical_sets_are_ranked_by_abundance_and_flat_profiles_stay_tied() {
        let weights: Vec<_> = (0..120)
            .map(|i| (i, if i == 0 { 300 } else { 3 }))
            .collect();
        let c = profile("S/cDNA", "S", CDNA_ROLE, &weights);
        let good = profile("S/oligo", "S", OLIGO_ROLE, &weights);
        let mut swapped = weights.clone();
        swapped[0].1 = 3;
        swapped[1].1 = 300;
        let bad = profile("B/oligo", "B", OLIGO_ROLE, &swapped);
        let pairs = [compare(&c, &good, 100), compare(&c, &bad, 100)];
        assert!(pairs
            .iter()
            .all(|p| p.barcode_jaccard == Some(1.0) && p.cdna_read_coverage == Some(1.0)));
        let ranking = rank(&c, &pairs);
        assert_eq!(ranking.ranking_basis, "abundance_only");
        assert_eq!(
            ranking.informative_metrics,
            ["count_cosine", "log_count_cosine"]
        );
        assert_eq!(ranking.preferred_candidate.as_deref(), Some("S/oligo"));
        assert!(ranking.count_cosine_margin.unwrap() > 0.9);
        assert!(ranking.log_count_cosine_margin.unwrap() > 0.0);
        let flat: Vec<_> = (0..120).map(|i| (i, 3)).collect();
        let c = profile("S/cDNA", "S", CDNA_ROLE, &flat);
        let a = profile("S/oligo", "S", OLIGO_ROLE, &flat);
        let b = profile("B/oligo", "B", OLIGO_ROLE, &flat);
        let ranking = rank(&c, &[compare(&c, &a, 100), compare(&c, &b, 100)]);
        assert_eq!(ranking.ranking_basis, "no_discriminating_abundance_metrics");
        assert_eq!(ranking.status, "tied_candidates");
        assert!(ranking.preferred_candidate.is_none());
    }

    #[test]
    fn raw_and_log_abundance_disagreement_selects_raw_and_warns() {
        let c = profile("S/cDNA", "S", CDNA_ROLE, &[(1, 100), (2, 10), (3, 1)]);
        let a = profile("S/oligo", "S", OLIGO_ROLE, &[(1, 1000), (2, 1), (3, 1)]);
        let b = profile("B/oligo", "B", OLIGO_ROLE, &[(1, 10), (2, 4), (3, 1)]);
        let ranking = rank(&c, &[compare(&c, &a, 1), compare(&c, &b, 1)]);
        assert_eq!(ranking.ranking_basis, "abundance_only");
        assert_eq!(ranking.metric_leaders["count_cosine"], ["S/oligo"]);
        assert_eq!(ranking.metric_leaders["log_count_cosine"], ["B/oligo"]);
        assert_eq!(ranking.status, "cosine_preferred_unvalidated");
        assert_eq!(ranking.preferred_candidate.as_deref(), Some("S/oligo"));
        assert_eq!(ranking.log_cosine_agrees, Some(false));
        assert_eq!(
            ranking.diagnostic_warnings,
            ["log_cosine_disagrees_with_count_cosine"]
        );
    }

    #[test]
    fn saved_deep_sequencing_metrics_keep_set_conflicts_as_diagnostics() {
        let fixture: serde_json::Value =
            serde_json::from_str(include_str!("../tests/fixtures/deep-sequencing-pairs.json"))
                .unwrap();
        let pairs: Vec<Pair> = serde_json::from_value(fixture["pairs"].clone()).unwrap();
        assert_eq!(pairs.len(), 121);
        for suffix in 11..=21 {
            let sample = format!("deep_{suffix}");
            let name = format!("{sample}/cDNA");
            let expected = format!("{sample}/oligo");
            let ranked = super::rank(&name, &sample, &pairs);
            assert_eq!(ranked.status, "cosine_preferred_unvalidated");
            assert_eq!(
                ranked.preferred_candidate.as_deref(),
                Some(expected.as_str())
            );
            assert_eq!(ranked.log_cosine_agrees, Some(true));
            assert!(ranked.count_cosine_ratio.unwrap() > 3.0);
            assert_eq!(ranked.coverage_agrees, Some(true));
            assert_eq!(ranked.expected_pair_assessment, "expected_pair_supported");
            assert_eq!(ranked.overlap_agrees, Some(true));
            assert_eq!(ranked.metric_leaders["top_barcode_jaccard"], [expected]);
            assert!(ranked.diagnostic_warnings.is_empty());
        }
    }

    #[test]
    fn top_jaccard_disagreement_warns_without_vetoing_cosine() {
        let c = profile("S/cDNA", "S", CDNA_ROLE, &[(1, 100), (2, 10)]);
        let a = profile("S/oligo", "S", OLIGO_ROLE, &[(1, 100), (2, 1)]);
        let b = profile("B/oligo", "B", OLIGO_ROLE, &[(1, 10), (2, 100)]);
        let mut pairs = [compare(&c, &a, 1), compare(&c, &b, 1)];
        pairs[0].top_barcode_jaccard = Some(0.05);
        pairs[1].top_barcode_jaccard = Some(0.50);
        let ranked = rank(&c, &pairs);
        assert_eq!(ranked.preferred_candidate.as_deref(), Some("S/oligo"));
        assert_eq!(ranked.overlap_agrees, Some(false));
        assert_eq!(
            ranked.diagnostic_warnings,
            ["top_jaccard_disagrees_with_count_cosine"]
        );
    }

    #[test]
    fn overlap_cannot_break_an_abundance_tie_and_tied_diagnostics_are_compatible() {
        let c = profile("S/cDNA", "S", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let a = profile("S/oligo", "S", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let b = profile("B/oligo", "B", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let mut pairs = [compare(&c, &a, 1), compare(&c, &b, 1)];
        // Isolate ranking behavior: only the diagnostic values disagree.
        pairs[1].top_barcode_jaccard = Some(0.5);
        let ranked = rank(&c, &pairs);
        assert_eq!(ranked.status, "tied_candidates");
        assert!(ranked.count_cosine_leader.is_none());
        assert_eq!(ranked.overlap_agrees, None);
        assert_eq!(ranked.coverage_agrees, None);
        assert!(ranked.preferred_candidate.is_none());
        pairs[1].count_cosine = Some(0.5);
        pairs[1].log_count_cosine = Some(0.5);
        pairs[1].top_barcode_jaccard = pairs[0].top_barcode_jaccard;
        let ranked = rank(&c, &pairs);
        assert!(ranked.metric_leaders["top_barcode_jaccard"].len() > 1);
        assert_eq!(ranked.overlap_agrees, Some(true));
        assert_eq!(ranked.coverage_agrees, Some(true));
        assert!(ranked.diagnostic_warnings.is_empty());
    }

    #[test]
    fn log_cosine_matches_direct_formula_and_keeps_empty_null() {
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 100), (2, 1), (3, 1)]);
        let o = profile("o/oligo", "o", OLIGO_ROLE, &[(1, 1), (2, 100), (3, 1)]);
        let pair = compare(&c, &o, 1);
        let (hi, lo) = (101f64.ln(), 2f64.ln());
        let expected = (2.0 * hi * lo + lo * lo) / (hi * hi + 2.0 * lo * lo);
        assert!((pair.log_count_cosine.unwrap() - expected).abs() < 1e-9);
        let reverse = compare(&o, &c, 1);
        assert_eq!(pair.log_count_cosine, reverse.log_count_cosine);
        let scaled = profile(
            "scaled",
            "scaled",
            OLIGO_ROLE,
            &[(1, 1000), (2, 10), (3, 10)],
        );
        let scaled_pair = compare(&c, &scaled, 1);
        assert!((scaled_pair.count_cosine.unwrap() - 1.0).abs() < 1e-12);
        assert!(scaled_pair.log_count_cosine.unwrap() < 0.99);
        let empty = profile("empty", "empty", OLIGO_ROLE, &[]);
        assert_eq!(compare(&c, &empty, 1).log_count_cosine, None);
    }

    #[test]
    fn empty_and_insufficient_data_are_not_matches() {
        let empty = profile("empty/cDNA", "empty", CDNA_ROLE, &[]);
        let pair = compare(&empty, &empty, 1);
        assert_eq!(pair.cdna_read_coverage, None);
        assert_eq!(pair.count_cosine, None);
        assert_eq!(rank(&empty, &[pair]).status, "insufficient_data");
    }

    #[test]
    fn baseline_handles_high_occupancy_deterministic_and_invalid_sets() {
        let n = TOTAL_BARCODE_COMBINATIONS;
        let high = compute_random_baseline(n - 1000, 100_000, 100_000).unwrap();
        assert!(high.maximum_fold_enrichment < 1.001);
        assert!(high.fold_enrichment.unwrap() < 2.0);
        assert!(!high.overlap_is_deterministic);
        let full = compute_random_baseline(n, 100_000, 100_000).unwrap();
        assert_eq!(full.minimum_shared_barcodes, 100_000);
        assert_eq!(full.maximum_shared_barcodes, 100_000);
        assert!(full.overlap_is_deterministic);
        assert_eq!(full.standard_deviation, 0.0);
        assert_eq!(full.z_score, None);
        assert_eq!(full.fold_enrichment, Some(1.0));
        assert_eq!(compute_random_baseline(100_000, n, 100_000), Some(full));
        assert!(compute_random_baseline(n + 1, 100, 100).is_none());
        assert!(compute_random_baseline(n, 100, 99).is_none());
        assert!(compute_random_baseline(100, 100, 101).is_none());
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let o = profile("o/oligo", "o", OLIGO_ROLE, &[(1, 3), (2, 3)]);
        let mut pair = compare(&c, &o, 1);
        pair.random_baseline = Some(high);
        assert!(rank(&c, &[pair]).diagnostic_warnings.is_empty());
        let mut pair = compare(&c, &o, 1);
        pair.random_baseline = Some(full);
        let ranked = rank(&c, &[pair]);
        assert_eq!(
            ranked.diagnostic_warnings,
            ["random_baseline_no_discrimination"]
        );
        assert_eq!(ranked.status, "single_candidate_unresolved");
        assert!(ranked.preferred_candidate.is_none());
    }

    #[test]
    fn random_baseline_computes_hypergeometric_expectation_and_enrichment() {
        let baseline = compute_random_baseline(1000, 1000, 50).unwrap();
        assert_eq!(baseline.total_combinations, 2_359_296);
        assert!((baseline.expected_shared_barcodes - 0.423855).abs() < 1e-4);
        assert!(baseline.standard_deviation > 0.0);
        assert!(baseline.fold_enrichment.unwrap() > 100.0);
        assert!(baseline.z_score.unwrap() > 50.0);

        let empty = compute_random_baseline(0, 100, 0);
        assert_eq!(empty, None);

        // A single candidate remains unresolved; the baseline is descriptive.
        let c = profile("c/cDNA", "c", CDNA_ROLE, &[(1, 3), (2, 3)]);
        let o = profile("o/oligo", "o", OLIGO_ROLE, &[(3, 3), (4, 3)]);
        let pair = compare(&c, &o, 1); // 0 shared barcodes
        let ranked = rank(&c, &[pair]);
        assert_eq!(ranked.status, "no_shared_barcodes");

        let o_shared = profile("o/oligo", "o", OLIGO_ROLE, &[(1, 3)]); // 1 shared barcode, expected ~0
        let pair_shared = compare(&c, &o_shared, 1);
        assert!(pair_shared.random_baseline.is_some());
        let ranked_shared = rank(&c, &[pair_shared]);
        assert_eq!(ranked_shared.status, "single_candidate_unresolved");
    }
}
