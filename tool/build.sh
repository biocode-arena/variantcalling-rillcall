#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
output=$(mktemp .rillcall.XXXXXX)
trap 'rm -f -- "$output"' EXIT
g++ -std=c++17 -O3 -DNDEBUG -mtune=native -pthread \
    main.cpp io.cpp sequence.cpp model.cpp calibration.cpp run_quality.cpp tandem.cpp phase.cpp placement.cpp assembly.cpp consensus.cpp caller.cpp \
    -Wl,-l:libz.so.1 -o "$output"
chmod 755 "$output"
mv -f -- "$output" rillcall
