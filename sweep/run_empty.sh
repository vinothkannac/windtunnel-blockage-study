#!/bin/bash
# run_empty.sh <casedir> : upwind start-up for 100 its then normal schemes, 5 procs
c=$(cd "$1" && pwd); cd $c
rm -f log.simpleFoam finished.flag; cp system/fvSchemes system/fvSchemes.2nd
sed -i 's/linearUpwind grad(U)/upwind/; s/limitedLinear 1/upwind/' system/fvSchemes
( until grep -q "^Time = 100$" log.simpleFoam 2>/dev/null; do sleep 10; done; cp system/fvSchemes.2nd system/fvSchemes ) &
WT_NP=5 bash $c/run.sh solve > run_solve.out 2>&1
echo FINISHED > finished.flag
