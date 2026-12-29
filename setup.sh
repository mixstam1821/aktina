#!/bin/sh
# Set everything up: the program aktina and the Python packages for the scripts. Safe to run again.
#   ./setup.sh            use the ready program if there is one, otherwise build it
#   ./setup.sh --build    always build from source (needs Rust)
set -e
cd "$(dirname "$0")"
bin="$HOME/.local/bin/aktina"
release=https://github.com/mixstam1821/aktina/releases/latest/download/aktina-linux-x86_64.tar.gz

ready() { [ -x "$1" ] && "$1" --version >/dev/null 2>&1; }
build() {
    command -v cargo >/dev/null || { echo "Rust is needed to build aktina: https://rustup.rs , then run ./setup.sh again."; exit 1; }
    command -v cmake >/dev/null || { echo "cmake and a C compiler are needed: sudo apt install build-essential cmake"; exit 1; }
    echo "   building, this takes a few minutes the first time"
    cargo build --release
    ./packaging/install.sh
}

echo "1. The program"
if [ "$1" = "--build" ]; then
    build
elif ready ./aktina && [ -x ./install.sh ]; then
    ./install.sh                                          # this folder is a ready package
elif ready target/release/aktina; then
    ./packaging/install.sh
elif [ "$(uname -sm)" = "Linux x86_64" ] && tmp=$(mktemp -d) && echo "   looking for a ready program" \
     && curl -fsSL "$release" -o "$tmp/a.tar.gz" && tar xzf "$tmp/a.tar.gz" -C "$tmp" --strip-components=1 && ready "$tmp/aktina"; then
    (cd "$tmp" && ./install.sh)
else
    echo "   no ready program for this computer"
    build
fi
"$bin" --version

echo "2. Python packages, in scripts/venv"
command -v python3 >/dev/null || { echo "Python 3 is needed: sudo apt install python3 python3-venv"; exit 1; }
[ -x scripts/venv/bin/python ] || python3 -m venv scripts/venv || { echo "sudo apt install python3-venv , then run ./setup.sh again."; exit 1; }
scripts/venv/bin/pip install -q --upgrade pip
scripts/venv/bin/pip install -q -r scripts/requirements.txt

echo "3. A test with invented data"
tmp=$(mktemp -d)
"$bin" demo "$tmp/demo" >/dev/null
"$bin" run "$tmp/demo/demo.json" | tail -1
rm -r "$tmp"

cat <<'END'

Ready. Next:
  aktina                                  the interface (open a new terminal if it is not found)
  cd scripts && . venv/bin/activate       the scripts; docs/QUICKSTART.md shows how to use them
END
