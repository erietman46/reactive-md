#!/bin/sh
# The portable build for x86-64 Linux clusters: the whole binary once per
# x86-64 level - mc-x86-64 (any x86-64 CPU), mc-x86-64-v3 (AVX2) and
# mc-x86-64-v4 (AVX-512) - and the launcher `mc`, which runs the widest
# one the CPU has (scripts/mc-launcher). Keep the four files together.
#
#     scripts/build-portable.sh [out-dir]    # default target/portable
#
# RUSTFLAGS replaces the target-cpu=native of .cargo/config.toml (of this
# checkout and of any parent directory); --target keeps it off the build
# scripts, which run on the build machine.
set -eu
cd "$(dirname "$0")/.."
[ "$(uname -s)-$(uname -m)" = Linux-x86_64 ] || {
    echo "build-portable.sh: builds on x86-64 Linux only" >&2
    exit 1
}
out=${1:-target/portable}
mkdir -p "$out"
for level in x86-64 x86-64-v3 x86-64-v4; do
    RUSTFLAGS="-C target-cpu=$level" cargo build --release \
        --target x86_64-unknown-linux-gnu --target-dir "target/portable-build/$level"
    cp "target/portable-build/$level/x86_64-unknown-linux-gnu/release/mc" "$out/mc-$level"
done
cp scripts/mc-launcher "$out/mc"
chmod +x "$out/mc"
echo "build-portable.sh: $out/mc runs $("$out/mc" --print-level) on this machine"
