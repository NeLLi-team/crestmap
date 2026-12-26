#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -lt 4 ]; then
  echo "Usage: $0 <ref.fa> <manifest.tsv> <out.sam> <threads>" >&2
  exit 2
fi
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$DIR/bin/crestmap"
if [ ! -x "$BIN" ]; then
  bash "$DIR/build.sh"
fi
exec "$BIN" "$1" "$2" "$3" "$4"
