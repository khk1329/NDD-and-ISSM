# issm_matcher (Rust, Linux/Windows)

Rust implementation of the ISSM matcher for the Linux version.
Its command-line options, result files and `PROGRESS` output are compatible with the Windows `tools/issm_matcher.exe`,
so `in_silico_sequence_mining.py` calls both in the same way.

## Build

```bash
# Install Rust first: https://rustup.rs
cd rust/issm_matcher
cargo build --release
cp target/release/issm_matcher ../../tools/issm_matcher
```

`packaging/linux/build_linux.sh` builds it automatically when `tools/issm_matcher` is missing and `cargo` is available.

## Matching rules

- The probe and its reverse complement are compared at every read position (mismatches only, no insertions or deletions).
- IUPAC codes in the probe (N, R, Y, ...) match any of their bases.
- IUPAC codes in the read (R, Y, ...) match when they share a base with the probe position. N and any other character (-, ., ...) in the read never match.
- Allowed mismatches = floor(probe length × (100 − threshold) / 100). Threshold 100 means exact match.
- Reads shorter than the probe are skipped, and partial matches at read ends are not counted.
- Read ID = first word of the header (same as Biopython `record.id`).
- Result files say "Reads" for FASTA input as well. Matched FASTA sequences are wrapped at 80 characters.
- Defaults: `--threads` = number of CPUs - 1, `--progress-every` = 20000.
- A read that matches several probes is counted once per probe; Total Matched counts reads.

## Compare with the Windows matcher

Run from `linux/rust/issm_matcher`:

```bash
python compare/compare_matcher.py run --matcher ../../../tools/issm_matcher.exe --out out_original   # Windows
python compare/compare_matcher.py run --matcher target/release/issm_matcher --out out_rust
python compare/compare_matcher.py diff out_original out_rust
```
