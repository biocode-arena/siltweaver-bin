#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
binary=$(mktemp ./.siltweaver.XXXXXXXX)
trap 'rm -f -- "$binary"' EXIT
g++ -std=c++17 -O3 -march=native -fopenmp -DNDEBUG main.cpp -o "$binary" -ldl
chmod +x "$binary"
mv -f -- "$binary" siltweaver
