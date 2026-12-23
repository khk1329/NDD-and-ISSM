//! ISSM fast biological matcher (re-implementation for Linux).
//!
//! Command line and output formats follow the original `issm_matcher.exe`
//! as called by `in_silico_sequence_mining.py`:
//!
//!   issm_matcher --input <FASTQ/FASTA[.gz]> --probes <probes.fasta>
//!                --result <result.txt> --matched-fasta <matched.fasta>
//!                --format fastq|fasta --threshold <0-100> --threads <n>
//!                --batch-size <n> [--progress-every <n>]
//!
//! Matching rule (see `matcher.rs`):
//! * Probe and its reverse complement are slid over every read position
//!   (Hamming distance, no insertions/deletions).
//! * IUPAC codes in the probe match any of their bases.
//! * Allowed mismatches = floor(probe_len * (100 - threshold) / 100).
//!   threshold 100 => exact match.

mod io;
mod matcher;
mod report;

use anyhow::{bail, Context, Result};
use clap::Parser;
use rayon::prelude::*;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::io::{open_records, Format, Record};
use crate::matcher::ReadHit;

#[derive(Parser, Debug)]
#[command(
    name = "issm_matcher",
    version,
    about = "ISSM fast biological matcher v8: exact or mismatch-tolerant probe matching with byte progress"
)]
struct Args {
    /// Input FASTQ/FASTA file (plain or gzip-compressed)
    #[arg(long)]
    input: PathBuf,

    /// Probe FASTA file (IUPAC codes allowed)
    #[arg(long)]
    probes: PathBuf,

    /// Result TSV file
    #[arg(long)]
    result: PathBuf,

    /// FASTA file of matched reads/sequences
    #[arg(long = "matched-fasta")]
    matched_fasta: PathBuf,

    /// Input format (inferred from the file name when omitted)
    #[arg(long, value_parser = ["fastq", "fasta"])]
    format: Option<String>,

    /// Match threshold in percent identity across the probe length. 100 means exact match;
    /// values below 100 allow a computed number of mismatches
    #[arg(long, default_value_t = 100.0)]
    threshold: f64,

    /// Worker threads (default: logical CPUs - 1)
    #[arg(long, default_value_t = default_threads())]
    threads: usize,

    /// Records per parallel batch
    #[arg(long = "batch-size", default_value_t = 20000)]
    batch_size: usize,

    /// Emit a PROGRESS line on stderr every N records
    #[arg(long = "progress-every", default_value_t = 20000)]
    progress_every: u64,
}

const VERSION_TAG: &str = "v8.8_input_iupac_fix-rs";
const FASTA_LINE_WIDTH: usize = 80;

fn default_threads() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get().saturating_sub(1).max(1))
        .unwrap_or(1)
}

fn write_wrapped(w: &mut impl Write, seq: &[u8]) -> std::io::Result<()> {
    if seq.is_empty() {
        return w.write_all(b"\n");
    }
    for chunk in seq.chunks(FASTA_LINE_WIDTH) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

fn infer_format(path: &Path) -> Option<Format> {
    let name = path.file_name()?.to_string_lossy().to_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    if name.ends_with(".fastq") || name.ends_with(".fq") {
        Some(Format::Fastq)
    } else if [".fasta", ".fa", ".fna", ".fas", ".ffn", ".faa"]
        .iter()
        .any(|ext| name.ends_with(ext))
    {
        Some(Format::Fasta)
    } else {
        None
    }
}

fn progress(processed: u64, bytes_read: u64, total_bytes: u64) {
    // Format parsed by run_issm_matcher_process(): PROGRESS\t<records>\t<bytes>\t<total bytes>
    eprintln!("PROGRESS\t{processed}\t{bytes_read}\t{total_bytes}");
}

fn run(args: Args) -> Result<()> {
    if !(args.threshold > 0.0 && args.threshold <= 100.0) {
        bail!("--threshold must be > 0 and <= 100");
    }
    if args.batch_size == 0 {
        bail!("--batch-size must be > 0");
    }
    let format = match args.format.as_deref() {
        Some("fastq") => Format::Fastq,
        Some("fasta") => Format::Fasta,
        _ => infer_format(&args.input).context(
            "Could not infer input format from file name. Pass --format fastq or --format fasta.",
        )?,
    };
    if !args.probes.exists() {
        bail!("Probe FASTA does not exist: {}", args.probes.display());
    }
    if !args.input.exists() {
        bail!("Input file does not exist: {}", args.input.display());
    }

    let probes = matcher::load_probes(&args.probes, args.threshold)?;
    if probes.is_empty() {
        bail!("No probes found in {}", args.probes.display());
    }

    eprintln!("ISSM_MATCHER\tSTART");
    eprintln!("VERSION\t{VERSION_TAG}");
    eprintln!("INPUT\t{}", args.input.display());
    eprintln!("FORMAT\t{}", match format { Format::Fastq => "Fastq", Format::Fasta => "Fasta" });
    eprintln!("PROBES\t{}", probes.len());
    eprintln!("THREADS\t{}", args.threads.max(1));
    eprintln!("BATCH_SIZE\t{}", args.batch_size);
    eprintln!("THRESHOLD\t{:.6}", args.threshold);

    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .context("failed to build thread pool")?;
    }

    let total_bytes = fs::metadata(&args.input)?.len();
    let mut reader = open_records(&args.input, format)?;

    let hits_path = tmp_path(&args.result, "hits.tmp.tsv");
    let mut hits_out = BufWriter::new(
        fs::File::create(&hits_path)
            .with_context(|| format!("cannot create {}", hits_path.display()))?,
    );
    let mut fasta_out: Option<BufWriter<fs::File>> = None;

    let mut probe_counts = vec![0u64; probes.len()];
    let mut total_records: u64 = 0;
    let mut total_matched: u64 = 0;
    let mut total_hits: u64 = 0;
    let mut last_progress: u64 = 0;

    let mut batch: Vec<Record> = Vec::with_capacity(args.batch_size);
    loop {
        batch.clear();
        let more = reader.fill_batch(&mut batch, args.batch_size)?;
        if batch.is_empty() {
            break;
        }

        let results: Vec<Vec<ReadHit>> = batch
            .par_iter()
            .map(|rec| matcher::match_read(&probes, &rec.seq))
            .collect();

        for (rec, hits) in batch.iter().zip(results.iter()) {
            if hits.is_empty() {
                continue;
            }
            total_matched += 1;
            for h in hits {
                probe_counts[h.probe_index] += 1;
                total_hits += 1;
                writeln!(
                    hits_out,
                    "{}\t{}\t{}\t{}",
                    rec.id,
                    probes[h.probe_index].name,
                    report::fmt_score(h.score_forward),
                    report::fmt_score(h.score_reverse)
                )?;
            }
            if fasta_out.is_none() {
                let path = &args.matched_fasta;
                fasta_out = Some(BufWriter::new(
                    fs::File::create(path)
                        .with_context(|| format!("cannot create {}", path.display()))?,
                ));
            }
            let w = fasta_out.as_mut().unwrap();
            w.write_all(b">")?;
            w.write_all(rec.id.as_bytes())?;
            w.write_all(b"\n")?;
            write_wrapped(w, &rec.seq)?;
        }

        total_records += batch.len() as u64;
        if !more || total_records - last_progress >= args.progress_every {
            progress(total_records, reader.bytes_read(), total_bytes);
            last_progress = total_records;
        }
        if !more {
            break;
        }
    }

    hits_out.flush()?;
    drop(hits_out);
    if let Some(mut w) = fasta_out {
        w.flush()?;
    }

    report::write_result(
        &args.result,
        &hits_path,
        args.threshold,
        &probes,
        &probe_counts,
        total_records,
        total_matched,
    )?;
    let _ = fs::remove_file(&hits_path);

    progress(total_records, total_bytes, total_bytes);
    eprintln!("ISSM_MATCHER\tDONE");
    eprintln!("TOTAL_RECORDS\t{total_records}");
    eprintln!("TOTAL_MATCHED_READS\t{total_matched}");
    eprintln!("TOTAL_READ_PROBE_HITS\t{total_hits}");
    Ok(())
}

fn tmp_path(result: &Path, suffix: &str) -> PathBuf {
    let mut name = result.as_os_str().to_owned();
    name.push(".");
    name.push(suffix);
    PathBuf::from(name)
}

fn main() {
    let args = Args::parse();
    if let Err(e) = run(args) {
        eprintln!("Error: {e:#}");
        std::process::exit(1);
    }
}
