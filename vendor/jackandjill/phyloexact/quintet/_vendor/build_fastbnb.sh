#!/bin/bash
# Build the compiled hot loop for ml_rank.py.  Flags are LOAD-BEARING:
#   -ffp-contract=off  : no FMA contraction; every C double op = one IEEE-754
#                        round-to-nearest operation (certified register).
#   NO -ffast-math     : no reassociation; ordered reductions stay ordered.
#   -march=$FASTBNB_MARCH (default x86-64-v3: the portable AVX2 baseline;
#     set FASTBNB_MARCH=native on a non-AVX2 or non-x86-64 host).  Results are
#                        ISA-independent (verified: x86-64 vs native builds
#                        produce bit-identical outputs); -march=native is a
#                        legitimate local rebuild for ~9% more speed.
#
# Usage: build_fastbnb.sh [OUT.so]
#   With OUT.so given, the library is built THERE (an absolute path works
#   from any cwd).  The vendored fastbnb.so is sha-pinned by validate gate
#   V23(a), so a local rebuild belongs OUTSIDE the vendored tree: build to
#   a writable path and point $PHYLOEXACT_FASTBNB_SO at it -- the loader
#   prefers the override and the pinned bytes stay untouched.  The bare
#   default (in-place fastbnb.so) is the maintainer route for regenerating
#   the pinned artifact itself.
if [ -n "${1:-}" ]; then
    out="$1"
    case "$out" in /*) : ;; *) out="$(pwd)/$out" ;; esac
else
    out="fastbnb.so"    # in-place beside the sources (maintainer route)
fi
cd "$(dirname "$0")"
MARCH="${FASTBNB_MARCH:-x86-64-v3}"   # the AVX2 baseline by default; FASTBNB_MARCH=native (or armv8-a, ...) for another CPU
gcc -O3 -march="$MARCH" -fPIC -shared -ffp-contract=off -Wall -Wextra \
    -o "$out" fastbnb.c -lm
echo "built $out"
