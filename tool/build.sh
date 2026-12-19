#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
CXX_BIN="${CXX:-g++}"

mkdir -p "$SCRIPT_DIR/bin"
"$CXX_BIN" -O3 -std=c++17 -pthread -Wall -Wextra \
    -I"$SCRIPT_DIR/src" \
    "$SCRIPT_DIR/src/main.cpp" \
    -o "$SCRIPT_DIR/bin/kestrelmap"
