//! Result file in the same layout as the Python ISSM writer.

use crate::matcher::Probe;
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub fn fmt_score(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v:.2}")
    }
}

pub fn write_result(
    result: &Path,
    hits: &Path,
    threshold: f64,
    probes: &[Probe],
    counts: &[u64],
    total_records: u64,
    total_matched: u64,
) -> Result<()> {
    // The original matcher writes "Reads" for both FASTQ and FASTA input.
    let unit = "Reads";
    let mut w = BufWriter::new(
        File::create(result).with_context(|| format!("cannot create {}", result.display()))?,
    );
    writeln!(w, "Metric\tValue")?;
    writeln!(w, "Matching Method\tFast biological matching")?;
    writeln!(w, "Matching Threshold (%)\t{threshold:.2}")?;
    writeln!(w, "Total Selected {unit}\t{total_records}")?;
    writeln!(w, "Total Matched {unit}\t{total_matched}")?;
    writeln!(w, "Probe Name\tProbe Sequence\tMatched {unit}\tPercentage of Total {unit}")?;
    for (p, &c) in probes.iter().zip(counts) {
        let pct = if total_records > 0 { c as f64 * 100.0 / total_records as f64 } else { 0.0 };
        writeln!(w, "{}\t{}\t{}\t{:.2}%", p.name, p.sequence, c, pct)?;
    }
    writeln!(w)?;
    writeln!(w)?;
    writeln!(w, "Matched {unit} Information")?;
    writeln!(w, "Read ID\tProbe Name\tScore Original\tScore Reverse Complement")?;
    let mut r = BufReader::new(File::open(hits)?);
    let mut line = Vec::new();
    while r.read_until(b'\n', &mut line)? > 0 {
        w.write_all(&line)?;
        line.clear();
    }
    w.flush()?;
    Ok(())
}
