use anyhow::{bail, Result};
use clap::ValueEnum;
use serde::Serialize;

/// Fixed minimum Phred+33 quality at every barcode base (Q20).
pub const MIN_BASE_QUALITY: u8 = 20;
pub const WHITELIST_SEGMENTS: usize = 1536;

/// Number of possible 10-bp encodings: 4^10 = 1,048,576.
pub const WHITELIST_CAPACITY: usize = 1 << 20;

const BASE_LUT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
};

/// 2 MiB direct-indexed lookup table mapping valid 10-bp encodings to compact
/// indices `0..count` (`u16::MAX` marks absent entries).
#[derive(Clone)]
pub struct Whitelist {
    indices: Box<[u16; WHITELIST_CAPACITY]>,
    count: usize,
}

impl Whitelist {
    pub fn new() -> Self {
        Self {
            indices: vec![u16::MAX; WHITELIST_CAPACITY]
                .into_boxed_slice()
                .try_into()
                .unwrap(),
            count: 0,
        }
    }

    #[inline]
    pub fn insert(&mut self, key: u32) {
        let idx = key as usize;
        if idx < WHITELIST_CAPACITY && self.indices[idx] == u16::MAX {
            self.indices[idx] = self.count as u16;
            self.count += 1;
        }
    }

    #[inline]
    pub fn index_of(&self, key: u32) -> Option<u16> {
        let idx = key as usize;
        if idx >= WHITELIST_CAPACITY {
            return None;
        }
        let slot = self.indices[idx];
        (slot != u16::MAX).then_some(slot)
    }

    #[cfg(test)]
    #[inline]
    pub fn contains(&self, key: u32) -> bool {
        self.index_of(key).is_some()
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

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Chemistry {
    #[default]
    C4,
    C6,
}

pub enum BarcodeRules {
    C4(Whitelist),
    C6([Whitelist; 3]),
}

impl BarcodeRules {
    pub fn load(chemistry: Chemistry) -> Result<Self> {
        match chemistry {
            Chemistry::C4 => Ok(Self::C4(load_whitelist(
                include_str!("../assets/barcode_whitelist.txt"),
                WHITELIST_SEGMENTS,
            )?)),
            Chemistry::C6 => Ok(Self::C6([
                load_whitelist(include_str!("../assets/c6_barcode_segment_1.txt"), 384)?,
                load_whitelist(include_str!("../assets/c6_barcode_segment_2.txt"), 384)?,
                load_whitelist(include_str!("../assets/c6_barcode_segment_3.txt"), 384)?,
            ])),
        }
    }

    pub fn whitelist_size_per_segment(&self) -> usize {
        match self {
            Self::C4(white) => white.len(),
            Self::C6(white) => white[0].len(),
        }
    }

    /// Number of possible full-barcode combinations when small enough for a
    /// dense flat count table (C4: 1536^2 = 2,359,296).
    pub fn dense_capacity(&self) -> Option<usize> {
        match self {
            Self::C4(_) => Some(WHITELIST_SEGMENTS * WHITELIST_SEGMENTS),
            Self::C6(_) => None,
        }
    }

    #[inline]
    pub fn extract(
        &self,
        seq: &[u8],
        qual: &[u8],
        layout: Layout,
        min_quality: u8,
    ) -> Result<u32, Rejection> {
        match (self, layout) {
            (Self::C4(white), Layout::Standard) => extract_segments(
                seq,
                qual,
                [6, 22],
                [white; 2],
                WHITELIST_SEGMENTS as u32,
                min_quality,
            ),
            (Self::C4(white), Layout::Dark) => extract_segments(
                seq,
                qual,
                [0, 10],
                [white; 2],
                WHITELIST_SEGMENTS as u32,
                min_quality,
            ),
            (Self::C6([a, b, c]), Layout::Standard) => {
                extract_segments(seq, qual, [0, 13, 26], [a, b, c], 384, min_quality)
            }
            (Self::C6([a, b, c]), Layout::Dark) => {
                extract_segments(seq, qual, [0, 10, 20], [a, b, c], 384, min_quality)
            }
            (_, Layout::Auto) => unreachable!("auto must be resolved before counting"),
        }
    }
}

#[inline]
pub fn encode(seq: &[u8]) -> Option<u32> {
    let mut n = 0u32;
    for &b in seq {
        let v = BASE_LUT[b as usize];
        if v > 3 {
            return None;
        }
        n = (n << 2) | u32::from(v);
    }
    Some(n)
}

fn load_whitelist(contents: &str, expected_size: usize) -> Result<Whitelist> {
    let mut codes = Vec::with_capacity(expected_size);
    for line in contents.lines() {
        if line.len() != 10 {
            bail!("invalid bundled whitelist length");
        }
        codes.push(
            encode(line.as_bytes())
                .ok_or_else(|| anyhow::anyhow!("invalid bundled whitelist sequence"))?,
        );
    }
    codes.sort_unstable();
    codes.dedup();
    if codes.len() != expected_size {
        bail!("bundled whitelist must contain {expected_size} distinct segments");
    }
    let mut result = Whitelist::new();
    for code in codes {
        result.insert(code);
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

// Compact u32 keys fit both C4 (<= 2.36M) and C6 (<= 56.6M), leaving high
// u32::MAX - 3..=u32::MAX reserved for scanner rejection codes.
#[inline]
fn extract_segments<const N: usize>(
    seq: &[u8],
    qual: &[u8],
    offsets: [usize; N],
    whitelists: [&Whitelist; N],
    radix: u32,
    min_quality: u8,
) -> Result<u32, Rejection> {
    let end = offsets[N - 1] + 10;
    if seq.len() < end || qual.len() < end {
        return Err(Rejection::TooShort);
    }
    let mut segments = [0; N];
    for (&offset, segment) in offsets.iter().zip(&mut segments) {
        *segment = encode(&seq[offset..offset + 10]).ok_or(Rejection::Ambiguous)?;
    }
    for offset in offsets {
        if qual[offset..offset + 10]
            .iter()
            .any(|&q| q < min_quality + 33)
        {
            return Err(Rejection::LowQuality);
        }
    }
    let mut key = 0u32;
    for (segment, whitelist) in segments.into_iter().zip(whitelists) {
        let idx = whitelist
            .index_of(segment)
            .ok_or(Rejection::OutsideWhitelist)?;
        key = key * radix + u32::from(idx);
    }
    Ok(key)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c6_whitelist_loads_with_crlf_line_endings() -> Result<()> {
        for contents in [
            include_str!("../assets/c6_barcode_segment_1.txt"),
            include_str!("../assets/c6_barcode_segment_2.txt"),
            include_str!("../assets/c6_barcode_segment_3.txt"),
        ] {
            let crlf = contents.lines().collect::<Vec<_>>().join("\r\n") + "\r\n";
            let whitelist = load_whitelist(&crlf, 384)?;
            assert_eq!(whitelist.len(), 384);
            for line in contents.lines() {
                assert!(whitelist
                    .index_of(encode(line.as_bytes()).unwrap())
                    .is_some());
            }
        }
        Ok(())
    }

    #[test]
    fn bitset_matches_reference_for_the_entire_encoding_space() -> anyhow::Result<()> {
        let BarcodeRules::C4(white) = BarcodeRules::load(Chemistry::C4)? else {
            unreachable!()
        };
        let reference: std::collections::HashSet<_> =
            include_str!("../assets/barcode_whitelist.txt")
                .lines()
                .map(|line| encode(line.as_bytes()).unwrap())
                .collect();
        assert_eq!(white.len(), WHITELIST_SEGMENTS);
        for key in 0..WHITELIST_CAPACITY as u32 {
            assert_eq!(white.contains(key), reference.contains(&key));
            assert_eq!(white.index_of(key).is_some(), reference.contains(&key));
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
        let rules = BarcodeRules::load(Chemistry::C4)?;
        let left = "TAACAGCCAA";
        let right = "CTAAGAGTCC";
        let dark = format!("{left}{right}");
        let standard = format!("TCTGCG{left}CCTTCC{right}");
        assert_eq!(
            rules.extract(dark.as_bytes(), &[b'I'; 20], Layout::Dark, 20),
            rules.extract(standard.as_bytes(), &[b'I'; 32], Layout::Standard, 20)
        );
        assert_eq!(
            rules.extract(
                dark.to_ascii_lowercase().as_bytes(),
                &[b'I'; 20],
                Layout::Dark,
                20
            ),
            rules.extract(dark.as_bytes(), &[b'I'; 20], Layout::Dark, 20)
        );
        assert_eq!(
            rules.extract(dark.as_bytes(), &[b'!'; 20], Layout::Dark, 20),
            Err(Rejection::LowQuality)
        );
        assert_eq!(
            rules.extract(b"NAACAGCCAACTAAGAGTCC", &[b'I'; 20], Layout::Dark, 20),
            Err(Rejection::Ambiguous)
        );
        Ok(())
    }
}
