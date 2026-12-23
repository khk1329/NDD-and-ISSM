#!/usr/bin/env bash
# In silico project - Linux build script
#
# Usage (from anywhere):
#   bash packaging/linux/build_linux.sh            # build + tar.gz
#   bash packaging/linux/build_linux.sh --appimage # also make an AppImage (needs appimagetool in PATH)
#
# Output:
#   dist/in_silico_project/                    run ./in_silico_project
#   dist/in_silico_project-linux-<arch>.tar.gz
#   dist/In_silico_Project-<arch>.AppImage     (with --appimage)
set -euo pipefail

APP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$APP_DIR"
ARCH="$(uname -m)"
VENV="${VENV:-$APP_DIR/.venv-linux-build}"
PYTHON="${PYTHON:-python3}"
MAKE_APPIMAGE=0
[[ "${1:-}" == "--appimage" ]] && MAKE_APPIMAGE=1

echo "==> Project: $APP_DIR ($ARCH)"

# 1) Python virtual environment + dependencies
if [[ ! -x "$VENV/bin/python" ]]; then
    echo "==> Creating virtualenv: $VENV"
    "$PYTHON" -m venv "$VENV"
fi
"$VENV/bin/python" -m pip install --upgrade pip wheel >/dev/null
echo "==> Installing dependencies"
"$VENV/bin/python" -m pip install -r packaging/linux/requirements-linux.txt

# 2) Linux tool binaries
if [[ ! -f tools/issm_matcher && -f rust/issm_matcher/Cargo.toml ]]; then
    if command -v cargo >/dev/null 2>&1; then
        echo "==> Building issm_matcher from rust/issm_matcher"
        (cd rust/issm_matcher && cargo build --release)
        mkdir -p tools
        cp rust/issm_matcher/target/release/issm_matcher tools/issm_matcher
    else
        echo "!!  cargo not found: install Rust (https://rustup.rs) to build tools/issm_matcher"
    fi
fi
SEQKIT_VERSION="${SEQKIT_VERSION:-v2.13.0}"
if [[ ! -f tools/seqkit && "$ARCH" == "x86_64" ]] && command -v curl >/dev/null 2>&1; then
    echo "==> Downloading seqkit $SEQKIT_VERSION (official release)"
    mkdir -p tools
    TMP_SEQKIT="$(mktemp -d)"
    if curl -fsSL -o "$TMP_SEQKIT/seqkit.tar.gz" \
        "https://github.com/shenwei356/seqkit/releases/download/${SEQKIT_VERSION}/seqkit_linux_amd64.tar.gz"; then
        tar -xzf "$TMP_SEQKIT/seqkit.tar.gz" -C "$TMP_SEQKIT"
        cp "$TMP_SEQKIT/seqkit" tools/seqkit
    else
        echo "!!  seqkit download failed"
    fi
    rm -rf "$TMP_SEQKIT"
fi
for tool in seqkit issm_matcher; do
    if [[ -f "tools/$tool" ]]; then
        chmod +x "tools/$tool"
        echo "==> Bundling tools/$tool"
    else
        echo "!!  tools/$tool not found: the built app will look for '$tool' in PATH"
    fi
done

# 3) PyInstaller
echo "==> Running PyInstaller"
rm -rf "build/in_silico_project_linux" "dist/in_silico_project"
"$VENV/bin/pyinstaller" --noconfirm --clean \
    --workpath "build/in_silico_project_linux" \
    --distpath dist \
    in_silico_project_linux.spec

# 4) tar.gz (installer / uninstaller included)
cp scripts/ui/icons/in_silico_icon.png dist/in_silico_project/
cp packaging/linux/install.sh packaging/linux/uninstall.sh dist/in_silico_project/
chmod +x dist/in_silico_project/install.sh dist/in_silico_project/uninstall.sh

TARBALL="dist/in_silico_project-linux-${ARCH}.tar.gz"
tar -C dist -czf "$TARBALL" in_silico_project
echo "==> Created $TARBALL"

# 5) Optional AppImage
if [[ $MAKE_APPIMAGE -eq 1 ]]; then
    if ! command -v appimagetool >/dev/null 2>&1; then
        echo "!!  appimagetool not found in PATH. Download it from https://github.com/AppImage/appimagetool/releases and retry."
        exit 1
    fi
    APPDIR="build/In_silico_Project.AppDir"
    rm -rf "$APPDIR"
    mkdir -p "$APPDIR/usr"
    cp -a dist/in_silico_project "$APPDIR/usr/app"
    cp scripts/ui/icons/in_silico_icon.png "$APPDIR/in_silico_project.png"
    cat > "$APPDIR/in_silico_project.desktop" <<DESK
[Desktop Entry]
Type=Application
Name=In silico Project
Exec=in_silico_project
Icon=in_silico_project
Terminal=false
Categories=Science;
DESK
    cat > "$APPDIR/AppRun" <<'RUN'
#!/bin/sh
HERE="$(dirname "$(readlink -f "$0")")"
exec "$HERE/usr/app/in_silico_project" "$@"
RUN
    chmod +x "$APPDIR/AppRun"
    ARCH="$ARCH" appimagetool "$APPDIR" "dist/In_silico_Project-${ARCH}.AppImage"
    echo "==> Created dist/In_silico_Project-${ARCH}.AppImage"
fi

echo
echo "Done. Run: ./dist/in_silico_project/in_silico_project"
echo "Install: ./dist/in_silico_project/install.sh"
