#!/bin/sh
# Compile the caller inside this directory.
set -eu
cd "$(dirname "$0")"
CXX="${CXX:-g++}"
command -v "$CXX" >/dev/null 2>&1 || CXX=/opt/nbb-agent-env/bin/g++
mkdir -p build
for f in io model pairhmm pileup phase assemble caller main; do
    "$CXX" -std=c++17 -O3 -ffp-contract=off -fno-math-errno -Wall ${CORESPAN_FLAGS:-} -pthread -c "src/$f.cpp" -o "build/$f.o" &
    pids="${pids:-} $!"
done
for p in $pids; do wait "$p"; done
"$CXX" -pthread -static-libstdc++ -static-libgcc build/*.o -o build/corespan
