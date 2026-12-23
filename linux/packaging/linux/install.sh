#!/usr/bin/env bash
# In silico Project - Linux installer (no administrator rights needed)
#
# Run inside the unpacked in_silico_project folder:
#   ./install.sh
#
# Installs to : ~/.local/opt/in_silico_project
# Command     : in-silico-project  (~/.local/bin)
# App menu    : "In silico Project"
# Uninstall   : ~/.local/opt/in_silico_project/uninstall.sh
set -euo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${INSTALL_PREFIX:-$HOME/.local/opt/in_silico_project}"
BIN_DIR="$HOME/.local/bin"
APPS_DIR="${XDG_DATA_HOME:-$HOME/.local/share}/applications"

if [[ ! -x "$SRC/in_silico_project" ]]; then
    echo "Error: in_silico_project executable not found in $SRC" >&2
    exit 1
fi

if [[ "$SRC" != "$PREFIX" ]]; then
    echo "==> Installing to: $PREFIX"
    rm -rf "$PREFIX"
    mkdir -p "$(dirname "$PREFIX")"
    cp -a "$SRC" "$PREFIX"
fi
chmod +x "$PREFIX/in_silico_project" "$PREFIX/_internal/tools/"* 2>/dev/null || true

mkdir -p "$BIN_DIR" "$APPS_DIR"
ln -sf "$PREFIX/in_silico_project" "$BIN_DIR/in-silico-project"

cat > "$APPS_DIR/in-silico-project.desktop" <<DESK
[Desktop Entry]
Type=Application
Version=1.0
Name=In silico Project
Comment=NGS Dataset Downloader & In Silico Sequence Mining
Exec="$PREFIX/in_silico_project"
Path=$HOME
Icon=$PREFIX/in_silico_icon.png
Terminal=false
Categories=Science;Biology;
StartupWMClass=in_silico_project
DESK
chmod +x "$APPS_DIR/in-silico-project.desktop"
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS_DIR" || true

echo
echo "Installation complete."
echo "  - Application menu: In silico Project"
echo "  - Terminal: in-silico-project"
case ":$PATH:" in
    *":$BIN_DIR:"*) ;;
    *) echo "  (Note: $BIN_DIR is not in PATH. Log in again or run $PREFIX/in_silico_project)";;
esac
echo "  - Uninstall: $PREFIX/uninstall.sh"
