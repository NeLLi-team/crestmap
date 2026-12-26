#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"
CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++23 -fopenmp -march=native -Wall -Wextra -Werror \
  -I"$DIR/src" \
  "$DIR/src/main.cpp" \
  "$DIR/src/io_index.cpp" \
  "$DIR/src/resolve.cpp" \
  "$DIR/src/align_short.cpp" \
  "$DIR/src/align_long.cpp" \
  -ldl -o "$DIR/bin/crestmap"
