//! FASTQ / FASTA readers (plain or gzip, detected by magic bytes) with byte progress.

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Fastq,
    Fasta,
}

pub struct Record {
    /// First whitespace-delimited token of the header (same as Biopython `record.id`)
    pub id: String,
    pub seq: Vec<u8>,
}

/// Counts bytes read from the underlying (possibly compressed) file.
struct CountingReader<R> {
    inner: R,
    count: Arc<AtomicU64>,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

pub struct RecordReader {
    reader: Box<dyn BufRead + Send>,
    format: Format,
    count: Arc<AtomicU64>,
    line: Vec<u8>,
    /// FASTA: header line read ahead for the next record
    pending_header: Option<Vec<u8>>,
    line_no: u64,
}

pub fn open_records(path: &Path, format: Format) -> Result<RecordReader> {
    let mut file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    drop(file);
    let file = File::open(path)?;
    let count = Arc::new(AtomicU64::new(0));
    let counted = CountingReader { inner: file, count: count.clone() };
    let reader: Box<dyn BufRead + Send> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(BufReader::with_capacity(1 << 20, counted))))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, counted))
    };
    Ok(RecordReader { reader, format, count, line: Vec::new(), pending_header: None, line_no: 0 })
}

fn trim_eol(v: &mut Vec<u8>) {
    while matches!(v.last(), Some(b'\n') | Some(b'\r')) {
        v.pop();
    }
}

fn header_id(header: &[u8]) -> String {
    let h = &header[1..];
    let end = h.iter().position(|c| c.is_ascii_whitespace()).unwrap_or(h.len());
    String::from_utf8_lossy(&h[..end]).into_owned()
}

impl RecordReader {
    pub fn bytes_read(&self) -> u64 {
        self.count.load(Ordering::Relaxed)
    }

    fn next_line(&mut self) -> Result<bool> {
        self.line.clear();
        let n = self.reader.read_until(b'\n', &mut self.line)?;
        if n == 0 {
            return Ok(false);
        }
        self.line_no += 1;
        trim_eol(&mut self.line);
        Ok(true)
    }

    /// Fills `batch` with up to `max` records. Returns false at end of input.
    pub fn fill_batch(&mut self, batch: &mut Vec<Record>, max: usize) -> Result<bool> {
        while batch.len() < max {
            let rec = match self.format {
                Format::Fastq => self.next_fastq()?,
                Format::Fasta => self.next_fasta()?,
            };
            match rec {
                Some(r) => batch.push(r),
                None => return Ok(false),
            }
        }
        Ok(true)
    }

    fn next_fastq(&mut self) -> Result<Option<Record>> {
        // skip blank lines between records
        loop {
            if !self.next_line()? {
                return Ok(None);
            }
            if !self.line.is_empty() {
                break;
            }
        }
        if self.line[0] != b'@' {
            bail!("Invalid FASTQ: expected '@' at line {}", self.line_no);
        }
        let id = header_id(&self.line);
        if !self.next_line()? {
            bail!("Truncated FASTQ record '{id}'");
        }
        let seq = self.line.clone();
        if !self.next_line()? || self.line.first() != Some(&b'+') {
            bail!("Invalid FASTQ: expected '+' line for record '{id}' (line {})", self.line_no);
        }
        if !self.next_line()? {
            bail!("Truncated FASTQ record '{id}'");
        }
        Ok(Some(Record { id, seq }))
    }

    fn next_fasta(&mut self) -> Result<Option<Record>> {
        let header = match self.pending_header.take() {
            Some(h) => h,
            None => loop {
                if !self.next_line()? {
                    return Ok(None);
                }
                if self.line.first() == Some(&b'>') {
                    break self.line.clone();
                }
            },
        };
        let id = header_id(&header);
        let mut seq = Vec::new();
        while self.next_line()? {
            if self.line.first() == Some(&b'>') {
                self.pending_header = Some(self.line.clone());
                break;
            }
            seq.extend(self.line.iter().filter(|c| !c.is_ascii_whitespace()));
        }
        Ok(Some(Record { id, seq }))
    }
}
