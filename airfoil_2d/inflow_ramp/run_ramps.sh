#!/bin/bash
# Ramps from the steady 0 deg solution on 4 cores: k=0.01 (2 cores), k=0.04 and its time-step check (1 each).
cd "${0%/*}" || exit 1
export OMP_NUM_THREADS=1
for k in 0.01 0.04; do python3 ../common/airfoil_case.py cases/ramp_k$k ramp $k cases/a00; done
RAMP_DT=2e-6 python3 ../common/airfoil_case.py cases/dtcheck_k0.04 ramp 0.04 cases/a00

(cd cases/ramp_k0.01 && blockMesh > log.blockMesh &&
 printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod scotch;\n' > system/decomposeParDict &&
 decomposePar > log.decompose && mpirun -np 2 pimpleFoam -parallel > log.pimpleFoam 2>&1 &&
 echo "done k0.01" || echo "FAILED k0.01") &
for c in ramp_k0.04 dtcheck_k0.04; do
    (cd cases/$c && blockMesh > log.blockMesh && pimpleFoam > log.pimpleFoam 2>&1 && echo "done $c" || echo "FAILED $c") &
done
wait
echo ALL DONE
