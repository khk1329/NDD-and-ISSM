//! Probe matching: Hamming distance with IUPAC-aware probe bases, both strands.

use anyhow::{bail, Context, Result};
use std::fs;
use std::path::Path;

const A: u8 = 1;
const C: u8 = 2;
const G: u8 = 4;
const T: u8 = 8;

/// IUPAC code -> set of bases (bit mask). 0 = invalid.
pub fn iupac_mask(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' => A,
        b'C' => C,
        b'G' => G,
        b'T' | b'U' => T,
        b'R' => A | G,
        b'Y' => C | T,
        b'K' => G | T,
        b'M' => A | C,
        b'S' => C | G,
        b'W' => A | T,
        b'B' => C | G | T,
        b'D' => A | G | T,
        b'H' => A | C | T,
        b'V' => A | C | G,
        b'N' | b'I' => A | C | G | T,
        _ => 0,
    }
}

/// Read bases: A/C/G/T(U) and IUPAC codes match a probe position when their base
/// sets overlap (verified against the original v8.8 "input_iupac_fix":
/// read R at probe A matches). Read N and any other character (-, ., etc.)
/// always count as a mismatch (original: read N at probe G is a mismatch).
static READ_MASK: [u8; 256] = {
    let mut t = [0u8; 256];
    let codes: [(u8, u8); 15] = [
        (b'A', A), (b'C', C), (b'G', G), (b'T', T), (b'U', T),
        (b'R', A | G), (b'Y', C | T), (b'K', G | T), (b'M', A | C),
        (b'S', C | G), (b'W', A | T), (b'B', C | G | T), (b'D', A | G | T),
        (b'H', A | C | T), (b'V', A | C | G),
    ];
    let mut i = 0;
    while i < codes.len() {
        let (c, m) = codes[i];
        t[c as usize] = m;
        t[(c + 32) as usize] = m; // lowercase
        i += 1;
    }
    t
};

fn complement_mask(m: u8) -> u8 {
    ((m & A) << 3) | ((m & C) << 1) | ((m & G) >> 1) | ((m & T) >> 3)
}

pub struct Probe {
    pub name: String,
    pub sequence: String,
    forward: Vec<u8>,
    reverse: Vec<u8>,
    max_mismatches: usize,
}

impl Probe {
    pub fn new(name: String, sequence: String, threshold: f64) -> Result<Self> {
        if sequence.is_empty() {
            bail!("Probe has empty sequence: {name}");
        }
        let mut forward = Vec::with_capacity(sequence.len());
        for c in sequence.bytes() {
            let m = iupac_mask(c);
            if m == 0 {
                bail!("Invalid IUPAC base '{}' in probe {}", c as char, name);
            }
            forward.push(m);
        }
        let reverse = forward.iter().rev().map(|&m| complement_mask(m)).collect();
        let max_mismatches = allowed_mismatches(forward.len(), threshold);
        Ok(Self { name, sequence, forward, reverse, max_mismatches })
    }

    pub fn len(&self) -> usize {
        self.forward.len()
    }
}

/// Number of mismatches allowed so that percent identity over the probe
/// length is still >= threshold: floor(len * (100 - threshold) / 100).
pub fn allowed_mismatches(len: usize, threshold: f64) -> usize {
    if threshold >= 100.0 {
        return 0;
    }
    let raw = len as f64 * (100.0 - threshold) / 100.0;
    (raw + 1e-9).floor() as usize
}

pub fn load_probes(path: &Path, threshold: f64) -> Result<Vec<Probe>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("cannot read probe FASTA {}", path.display()))?;
    let mut probes = Vec::new();
    let mut name: Option<String> = None;
    let mut seq = String::new();
    for line in text.lines() {
        let line = line.trim();
        if let Some(h) = line.strip_prefix('>') {
            if let Some(n) = name.take() {
                probes.push(Probe::new(n, std::mem::take(&mut seq), threshold)?);
            }
            name = Some(h.trim().to_string());
        } else if !line.is_empty() {
            if name.is_none() {
                bail!("Probe FASTA must start with a '>' header line");
            }
            seq.extend(line.chars().filter(|c| !c.is_whitespace()).map(|c| c.to_ascii_uppercase()));
        }
    }
    if let Some(n) = name {
        probes.push(Probe::new(n, seq, threshold)?);
    }
    Ok(probes)
}

/// Best (lowest) mismatch count of `pattern` over all windows of `read`,
/// or None if no window is within `max_mm`. Stops early on an exact hit.
fn best_mismatches(pattern: &[u8], read: &[u8], max_mm: usize) -> Option<usize> {
    let l = pattern.len();
    if read.len() < l {
        return None;
    }
    let mut best: Option<usize> = None;
    let mut limit = max_mm;
    for start in 0..=read.len() - l {
        let window = &read[start..start + l];
        let mut mm = 0usize;
        let mut ok = true;
        for (p, r) in pattern.iter().zip(window) {
            if p & READ_MASK[*r as usize] == 0 {
                mm += 1;
                if mm > limit {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            if mm == 0 {
                return Some(0);
            }
            best = Some(mm);
            limit = mm - 1; // only look for strictly better windows
        }
    }
    best
}

pub struct ReadHit {
    pub probe_index: usize,
    /// Percent identity of the best forward-strand window (0 if no match)
    pub score_forward: f64,
    /// Percent identity of the best reverse-complement window (0 if no match)
    pub score_reverse: f64,
}

fn identity(len: usize, mm: Option<usize>) -> f64 {
    match mm {
        Some(m) => (len - m) as f64 * 100.0 / len as f64,
        None => 0.0,
    }
}

pub fn match_read(probes: &[Probe], read: &[u8]) -> Vec<ReadHit> {
    let mut hits = Vec::new();
    for (i, p) in probes.iter().enumerate() {
        if read.len() < p.len() {
            continue;
        }
        let f = best_mismatches(&p.forward, read, p.max_mismatches);
        let r = best_mismatches(&p.reverse, read, p.max_mismatches);
        if f.is_some() || r.is_some() {
            hits.push(ReadHit {
                probe_index: i,
                score_forward: identity(p.len(), f),
                score_reverse: identity(p.len(), r),
            });
        }
    }
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    fn probe(seq: &str, thr: f64) -> Probe {
        Probe::new("p".into(), seq.into(), thr).unwrap()
    }

    #[test]
    fn mismatch_budget() {
        assert_eq!(allowed_mismatches(20, 100.0), 0);
        assert_eq!(allowed_mismatches(20, 95.0), 1);
        assert_eq!(allowed_mismatches(20, 92.0), 1);
        assert_eq!(allowed_mismatches(20, 90.0), 2);
        assert_eq!(allowed_mismatches(25, 80.0), 5);
    }

    #[test]
    fn exact_forward_and_reverse() {
        let p = probe("ACGTTG", 100.0);
        assert_eq!(match_read(&[p], b"TTACGTTGAA").len(), 1);
        let p = probe("ACGTTG", 100.0);
        // reverse complement of ACGTTG is CAACGT
        let h = match_read(&[p], b"GGCAACGTGG");
        assert_eq!(h.len(), 1);
        assert_eq!(h[0].score_forward, 0.0);
        assert_eq!(h[0].score_reverse, 100.0);
    }

    #[test]
    fn iupac_probe() {
        let p = probe("ACNTRG", 100.0);
        assert_eq!(match_read(&[p], b"xxACTTAGxx").len(), 1);
        let p = probe("ACNTRG", 100.0);
        assert_eq!(match_read(&[p], b"xxACTTCGxx").len(), 0);
    }

    #[test]
    fn read_iupac_overlap() {
        let p = probe("ACGT", 100.0);
        assert_eq!(match_read(&[p], b"RCGT").len(), 1);
        let p = probe("ACGT", 100.0);
        assert_eq!(match_read(&[p], b"YCGT").len(), 0);
    }

    #[test]
    fn read_n_is_mismatch() {
        let p = probe("ACGT", 100.0);
        assert_eq!(match_read(&[p], b"ACNT").len(), 0);
    }

    #[test]
    fn tolerant() {
        let p = probe("AAAAAAAAAA", 90.0); // 1 mismatch allowed
        assert_eq!(match_read(&[p], b"AAAAACAAAA").len(), 1);
        let p = probe("AAAAAAAAAA", 90.0);
        assert_eq!(match_read(&[p], b"AAACACAAAA").len(), 0);
    }

    #[test]
    fn lowercase_read() {
        let p = probe("ACGT", 100.0);
        assert_eq!(match_read(&[p], b"ttacgtt").len(), 1);
    }
}
