#!/bin/bash
# Steady angle sweep, then the ramps (run_ramps.sh).  Serial solvers, at most 4 at once.
cd "${0%/*}" || exit 1
solve() {  # <case> <solver>
    (cd "$1" && blockMesh > log.blockMesh 2>&1 && "$2" > "log.$2" 2>&1) && echo "done $1" || echo "FAILED $1"
}
export -f solve
for a in 00 02 04 06 08 10 12 14 16; do python3 ../common/airfoil_case.py cases/a$a steady $((10#$a)); echo cases/a$a; done |
    xargs -P4 -I{} bash -c 'solve {} simpleFoam'
bash run_ramps.sh
