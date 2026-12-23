# Linux Executable

Latest release: in_silico_project_ver3.5.1_linux_x86_64.tar.gz

※ Download from Releases → Assets

Note: Do not use “Code → Download ZIP”. That only contains the source code and may include LFS pointer files instead of the real package.

# Linux version: NGS Dataset Downloader (NDD) & In Silico Sequence Mining (ISSM)

Linux port of In silico Project ver3.5.1.
Features and GUI are the same as the Windows version in the repository root; see the [main README](../README.md) for the feature description and the user manual.

Tested on Ubuntu 24.04 (x86_64).

---

## Install (recommended: release package)

1. Download `in_silico_project_ver3.5.1_linux_x86_64.tar.gz` from **Releases → Assets**.
2. Unpack and run the installer (no administrator rights needed):

```bash
tar xzf in_silico_project_ver3.5.1_linux_x86_64.tar.gz
./in_silico_project/install.sh
```

- Start it from the application menu: **In silico Project**
- Or from a terminal: `in-silico-project` (after logging in again)
- Run without installing: `./in_silico_project/in_silico_project`
- Uninstall: `~/.local/opt/in_silico_project/uninstall.sh`

The package already contains Python, all libraries, `issm_matcher` and `seqkit`.
SRA Toolkit is downloaded automatically the first time NDD is opened.

If the window does not open ("Could not load the Qt platform plugin xcb"), install the Qt system libraries once:

```bash
sudo apt install libxcb-cursor0 libxkbcommon-x11-0 libegl1 libgl1
```

---

## Differences from the Windows version

| | Windows | Linux |
|---|---|---|
| Tools | `tools/*.exe` | `tools/issm_matcher` (Rust, built from `rust/issm_matcher`), `tools/seqkit` |
| SRA Toolkit | win64 zip, PATH in registry | ubuntu64 tar.gz into `~/.local/share/in_silico_project/sratoolkit` |
| Temporary SRA files | `C:/NDD_dummy_file`, `C:/tmp_ndd` | `~/.cache/in_silico_project/` (or `$NDD_TEMP_DIR`) |
| NDD e-mail setting | `config.json` in the working folder | `~/.config/in_silico_project/config.json` |
| App / error log | `error_log.txt` in the working folder | `~/.local/state/in_silico_project/` (`in_silico_project.log`, `error_log.txt`) |
| NDD download log | `NGS_data_downloader_<time>_<DB>.csv` | `NGS_data_downloader_<time>_<DB>.tsv` (tab-separated, UTF-8, plain numbers) |
| ISSM summary tables | `summary_result_<time>.txt`, `total_results.txt` | `summary_result_<time>.tsv`, `total_results.tsv` (percent as a number) |
| ISSM file names | `SRR1_1.fastq_results.txt` | `SRR1_1_results.txt` (input extension removed, spaces → `_`; kept if two inputs differ only in extension: `dup.fastq` + `dup.fq.gz` → `dup.fastq_results.txt`, `dup.fq.gz_results.txt`) |
| ENA download | HTTPS | HTTPS; falls back to http if HTTPS is blocked, resumes interrupted downloads, verifies ENA MD5 |

`issm_matcher` (Rust) produces the same results as the Windows `issm_matcher.exe` (checked on 27 test cases with `rust/issm_matcher/compare/compare_matcher.py`).

---

## Run from source

```bash
cd linux
python3 -m venv .venv
.venv/bin/pip install -r packaging/linux/requirements-linux.txt
.venv/bin/python in_silico_project.py
```

`issm_matcher` and `seqkit` must be in `tools/` or in `PATH` (see [tools/README.md](tools/README.md)).

## Build the release package

Requires Python 3.10+, and Rust (`cargo`) to build `issm_matcher`.

```bash
cd linux
bash packaging/linux/build_linux.sh
```

The script creates a virtualenv, builds `tools/issm_matcher`, downloads `tools/seqkit`, runs PyInstaller and writes:

- `dist/in_silico_project/` (runnable folder)
- `dist/in_silico_project-linux-x86_64.tar.gz` (release package with `install.sh` / `uninstall.sh`)

Build on the oldest Linux you want to support (the package runs on the same or newer glibc).
More details: [packaging/linux/README.md](packaging/linux/README.md).

---

## Folder layout

```
linux/
├── in_silico_project.py          # launcher (NDD / ISSM)
├── in_silico_project_linux.spec  # PyInstaller spec
├── scripts/                      # same layout as the Windows version
│   ├── NGS_data_downloader/
│   ├── in_silico_sequence_mining/
│   └── ui/                       # + fonts/ (Selawik), app_style.py
├── tools/                        # issm_matcher, seqkit (generated, not in git)
├── rust/issm_matcher/            # Rust source of issm_matcher
└── packaging/linux/              # build script, installer, desktop entry
```

Third-party licenses: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
