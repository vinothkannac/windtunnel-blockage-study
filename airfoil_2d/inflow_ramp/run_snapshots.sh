#!/bin/bash
# Repeat both ramps with frequent field output for the animations (2 cores each, 4 in total).
cd "${0%/*}" || exit 1
export OMP_NUM_THREADS=1
run() {   # k  write-interval-in-time-steps
    c=cases/anim_k$1
    python3 ../common/airfoil_case.py $c ramp $1 cases/a00
    sed -i "s/writeControl adjustableRunTime; writeInterval [^;]*;/writeControl timeStep; writeInterval $2;/" $c/system/controlDict
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod scotch;\n' > $c/system/decomposeParDict
    (cd $c && blockMesh > log.blockMesh && decomposePar > log.decompose &&
     mpirun -np 2 pimpleFoam -parallel > log.pimpleFoam 2>&1 && reconstructPar > log.reconstruct 2>&1 &&
     rm -rf processor* && postProcess -func vorticity > log.vorticity 2>&1 && echo "done k$1" || echo "FAILED k$1")
}
run 0.04 10 &
run 0.01 50 &
wait
echo ALL DONE
