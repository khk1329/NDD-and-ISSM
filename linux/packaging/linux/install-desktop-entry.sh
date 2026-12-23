#!/usr/bin/env bash
# Add "In silico Project" (run from source) to the application menu.
# Usage: bash packaging/linux/install-desktop-entry.sh
set -euo pipefail
APP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DEST="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
mkdir -p "$DEST"
sed "s|@APP_DIR@|${APP_DIR}|g" "$APP_DIR/packaging/linux/in-silico-project.desktop" > "$DEST/in-silico-project.desktop"
chmod +x "$DEST/in-silico-project.desktop"
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$DEST" || true
echo "Installed: $DEST/in-silico-project.desktop"
