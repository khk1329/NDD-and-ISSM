#!/usr/bin/env bash
# In silico Project - Linux uninstaller
# Removes the program, the command and the application menu entry.
# Keeps user data (in_silico_project folders in ~/.config, ~/.cache, ~/.local/share
# and ~/.local/state) and downloaded or result files.
set -euo pipefail

PREFIX="${INSTALL_PREFIX:-$HOME/.local/opt/in_silico_project}"
DATA="${XDG_DATA_HOME:-$HOME/.local/share}"

rm -f "$HOME/.local/bin/in-silico-project"
rm -f "$DATA/applications/in-silico-project.desktop"
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$DATA/applications" || true

if [[ -d "$PREFIX" && -x "$PREFIX/in_silico_project" ]]; then
    rm -rf "$PREFIX"
fi

echo "Uninstall complete. (Settings, cache, logs and SRA Toolkit remain in the in_silico_project folders of ~/.config, ~/.cache, ~/.local/state and $DATA)"
