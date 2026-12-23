# Third-party components (Linux build)

| Component | Use | License |
|---|---|---|
| [SeqKit](https://github.com/shenwei356/seqkit) | Read counting and sampling (bundled as `tools/seqkit` in the release package) | MIT |
| [Selawik](https://github.com/microsoft/Selawik) font | UI font (`scripts/ui/fonts/`) | SIL Open Font License 1.1 (`scripts/ui/fonts/OFL.txt`) |
| [SRA Toolkit](https://github.com/ncbi/sra-tools) | SRA download/conversion. **Not bundled**: the app downloads it from NCBI on first use into `~/.local/share/in_silico_project/sratoolkit` | Public domain (NCBI) |
| Python packages (PySide6, Biopython, pandas, matplotlib, seaborn, rapidfuzz, ...) | Bundled by PyInstaller in the release package | See each package |
