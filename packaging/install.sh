#!/bin/sh
# Install the program, menu entry and icon for the current user (Linux).
set -e
cd "$(dirname "$0")/.."
bin=${1:-target/release/aktina}
[ -x "$bin" ] || { echo "build it first: cargo build --release -p aktina-app"; exit 1; }
install -Dm755 "$bin" "$HOME/.local/bin/aktina"
install -Dm644 packaging/aktina.svg "$HOME/.local/share/icons/hicolor/scalable/apps/aktina.svg"
mkdir -p "$HOME/.local/share/applications"
sed "s|^Exec=.*|Exec=$HOME/.local/bin/aktina|" packaging/aktina.desktop > "$HOME/.local/share/applications/aktina.desktop"
echo "installed to $HOME/.local/bin/aktina"
