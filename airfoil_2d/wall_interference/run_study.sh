#!/bin/bash
# Steady sweeps, tunnel walls and near-open domain, same mesh design.  Serial solvers, at most 4 at once.
cd "${0%/*}" || exit 1
export OMP_NUM_THREADS=1
for v in tunnel open; do
    for a in 00 02 04 06 08 10; do python3 tunnel_case.py cases/${v}_a$a $v $((10#$a)); echo cases/${v}_a$a; done
done | xargs -P${JOBS:-4} -I{} bash -c 'cd {} && blockMesh > log.blockMesh && simpleFoam > log.simpleFoam 2>&1 && echo "done {}" || echo "FAILED {}"'
