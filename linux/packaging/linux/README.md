# Building the Linux version

Run all commands in the `linux/` folder.

## 1. System packages (Ubuntu / Debian, once)

```bash
sudo apt install python3 python3-venv \
    libegl1 libgl1 libfontconfig1 libdbus-1-3 \
    libxkbcommon-x11-0 libxcb-cursor0 libxcb-icccm4 libxcb-keysyms1 \
    libxcb-shape0 libxcb-render-util0 libxcb-image0
```

Without `libxcb-cursor0`, the window does not open ("Could not load the Qt platform plugin xcb").

## 2. Tools

The build script creates both tools if they are missing:

- `tools/issm_matcher`: built from `rust/issm_matcher` (needs `cargo`, see https://rustup.rs)
- `tools/seqkit`: downloaded from the [SeqKit releases](https://github.com/shenwei356/seqkit/releases) (x86_64, needs `curl`)

If a tool is still missing, the build continues and the app looks for it in `PATH`.

## 3. Build

```bash
bash packaging/linux/build_linux.sh            # folder + tar.gz
bash packaging/linux/build_linux.sh --appimage # also an AppImage (needs appimagetool)
```

The script creates a virtual environment (`.venv-linux-build/`), installs the packages and runs PyInstaller.

Output:
- `dist/in_silico_project/in_silico_project`: runnable program
- `dist/in_silico_project-linux-x86_64.tar.gz`: release package
- `dist/In_silico_Project-x86_64.AppImage`: with `--appimage`

## 4. Install (no administrator rights needed)

```bash
tar xzf in_silico_project-linux-x86_64.tar.gz
./in_silico_project/install.sh
```

- Installed to: `~/.local/opt/in_silico_project`
- Application menu: "In silico Project"
- Terminal: `in-silico-project` (in `~/.local/bin`; log in again if it is not found)
- Uninstall: `~/.local/opt/in_silico_project/uninstall.sh` (keeps settings, cache, logs and SRA Toolkit)
- Run without installing: `./in_silico_project/in_silico_project`

## Notes

- The package runs only on Linux systems with the same or a newer glibc than the build system.
  Build on the oldest distribution you want to support.
- Settings: `~/.config/in_silico_project/`
- Temporary files: `~/.cache/in_silico_project/`
- Logs: `~/.local/state/in_silico_project/`
- SRA Toolkit: `~/.local/share/in_silico_project/sratoolkit/`
