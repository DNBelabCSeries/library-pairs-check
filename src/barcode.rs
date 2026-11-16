use anyhow::{bail, Result};
use clap::ValueEnum;
use serde::Serialize;

/// Fixed minimum Phred+33 quality at every barcode base (Q20).
pub const MIN_BASE_QUALITY: u8 = 20;
pub const WHITELIST_SEGMENTS: usize = 1536;

/// Number of possible 10-bp encodings: 4^10 = 1,048,576.
pub const WHITELIST_CAPACITY: usize = 1 << 20;
const WORDS: usize = WHITELIST_CAPACITY / 64; // 16,384

/// 128 KiB bitset of valid 10-bp barcode segments.
/// Direct indexed membership lookup avoids hashing; cache behavior depends on hardware.
#[derive(Clone)]
pub struct Whitelist {
    bits: Box<[u64; WORDS]>,
    count: usize,
}

impl Whitelist {
    pub fn new() -> Self {
        Self {
            bits: vec![0u64; WORDS].into_boxed_slice().try_into().unwrap(),
            count: 0,
        }
    }

    #[inline]
    pub fn insert(&mut self, key: u32) {
        let idx = key as usize;
        if idx < WHITELIST_CAPACITY {
            let word = idx >> 6;
            let bit = idx & 63;
            if (self.bits[word] & (1u64 << bit)) == 0 {
                self.bits[word] |= 1u64 << bit;
                self.count += 1;
            }
        }
    }

    #[inline]
    pub fn contains(&self, key: u32) -> bool {
        let idx = key as usize;
        if idx >= WHITELIST_CAPACITY {
            return false;
        }
        (self.bits[idx >> 6] & (1u64 << (idx & 63))) != 0
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.count
    }
}

impl Default for Whitelist {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Layout {
    Auto,
    Standard,
    Dark,
}

impl Layout {
    pub fn offsets(self) -> (usize, usize) {
        match self {
            Self::Standard => (6, 22),
            Self::Dark => (0, 10),
            Self::Auto => unreachable!("auto must be resolved before counting"),
        }
    }
}

pub fn encode(seq: &[u8]) -> Option<u32> {
    seq.iter().try_fold(0, |n, b| {
        Some(
            (n << 2)
                | match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => return None,
                },
        )
    })
}

pub fn whitelist() -> Result<Whitelist> {
    let mut result = Whitelist::new();
    for line in include_str!("../assets/barcode_whitelist.txt").lines() {
        if line.len() != 10 {
            bail!("invalid bundled whitelist length");
        }
        let code = encode(line.as_bytes())
            .ok_or_else(|| anyhow::anyhow!("invalid bundled whitelist sequence"))?;
        result.insert(code);
    }
    if result.len() != WHITELIST_SEGMENTS {
        bail!("bundled whitelist must contain {WHITELIST_SEGMENTS} distinct segments");
    }
    Ok(result)
}

#[derive(Debug, PartialEq, Eq)]
pub enum Rejection {
    TooShort,
    Ambiguous,
    LowQuality,
    OutsideWhitelist,
}

pub fn extract(
    seq: &[u8],
    qual: &[u8],
    layout: Layout,
    min_quality: u8,
    whitelist: &Whitelist,
) -> Result<u64, Rejection> {
    let (a, b) = layout.offsets();
    if seq.len() < b + 10 {
        return Err(Rejection::TooShort);
    }
    let left = encode(&seq[a..a + 10]).ok_or(Rejection::Ambiguous)?;
    let right = encode(&seq[b..b + 10]).ok_or(Rejection::Ambiguous)?;
    if qual[a..a + 10]
        .iter()
        .chain(&qual[b..b + 10])
        .any(|q| q - 33 < min_quality)
    {
        return Err(Rejection::LowQuality);
    }
    if !whitelist.contains(left) || !whitelist.contains(right) {
        return Err(Rejection::OutsideWhitelist);
    }
    Ok(((left as u64) << 20) | right as u64)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bitset_matches_reference_for_the_entire_encoding_space() -> anyhow::Result<()> {
        let white = whitelist()?;
        let reference: std::collections::HashSet<_> =
            include_str!("../assets/barcode_whitelist.txt")
                .lines()
                .map(|line| encode(line.as_bytes()).unwrap())
                .collect();
        assert_eq!(white.len(), WHITELIST_SEGMENTS);
        for key in 0..WHITELIST_CAPACITY as u32 {
            assert_eq!(white.contains(key), reference.contains(&key));
        }
        assert!(!white.contains(WHITELIST_CAPACITY as u32));
        assert!(!white.contains(u32::MAX));
        let mut edges = Whitelist::new();
        for key in [0, 63, 64, WHITELIST_CAPACITY as u32 - 1] {
            edges.insert(key);
            edges.insert(key);
            assert!(edges.contains(key));
        }
        assert_eq!(edges.len(), 4);
        Ok(())
    }

    #[test]
    fn layouts_agree_and_quality_and_n_are_rejected() -> anyhow::Result<()> {
        let white = whitelist()?;
        let left = "TAACAGCCAA";
        let right = "CTAAGAGTCC";
        let dark = format!("{left}{right}");
        let standard = format!("TCTGCG{left}CCTTCC{right}");
        assert_eq!(
            extract(dark.as_bytes(), &[b'I'; 20], Layout::Dark, 20, &white),
            extract(
                standard.as_bytes(),
                &[b'I'; 32],
                Layout::Standard,
                20,
                &white
            )
        );
        assert_eq!(
            extract(dark.as_bytes(), &[b'!'; 20], Layout::Dark, 20, &white),
            Err(Rejection::LowQuality)
        );
        assert_eq!(
            extract(
                b"NAACAGCCAACTAAGAGTCC",
                &[b'I'; 20],
                Layout::Dark,
                20,
                &white
            ),
            Err(Rejection::Ambiguous)
        );
        Ok(())
    }
}
