#!/usr/bin/env python3
"""Run queue for the blockage sweep: meshing and solving overlap so that the 6-core limit is respected.

    python3 driver.py [--remesh]

One worker meshes (1 core) while a second worker solves the previously meshed case (5 cores).  The solve
worker also applies the start-up procedure described below and extracts the metrics when a case is done.

Start-up procedure.  From a uniform initial field, second-order upwinding diverged within three iterations
on several meshes: the pressure equation became singular in a few skewed cells at the wing leading edge and
root.  Plain k-omega SST diverged in the same way, so the transition model is not the cause.  I therefore
start every solve with first-order upwind and switch to the production schemes after 150 iterations, by
which time the flow field is smooth enough.

The m = 1.0 and free-air cases are not in the queue: their meshes are identical to what the recipe gives at
m = 1, so they were built and solved once beforehand with the same scripts.
"""
import os, queue, shutil, subprocess, sys, threading, time

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)

CASES = [("m0.70", "0.7", False), ("m1.20", "1.2", False), ("m0.85", "0.85", False), ("m1.10", "1.1", False)]
SWITCH_ITERATION = 150
env = dict(os.environ, WT_NP="5", WT_ITERS="1200")   # 5 solver ranks + 1 meshing core = 6 cores
ready, lock = queue.Queue(), threading.Lock()


def log(msg):
    with lock:
        print(time.strftime("%H:%M:%S ") + msg, flush=True)


def mesher():
    for name, m, free in CASES:
        case = f"cases/{name}"
        if os.path.exists(f"{case}/constant/polyMesh/points") and "--remesh" not in sys.argv:
            log(f"{name}: mesh exists"); ready.put(name); continue
        subprocess.run([sys.executable, "build_case.py", case, m] + (["freeair"] if free else []),
                       env=env, stdout=subprocess.DEVNULL, check=True)
        log(f"{name}: meshing")
        rc = subprocess.run(["./run.sh", "mesh"], cwd=case, env=env,
                            stdout=open(f"{case}/run_mesh.out", "w"), stderr=subprocess.STDOUT).returncode
        log(f"{name}: mesh done (rc={rc})"); ready.put(name)
    ready.put(None)


def switch_to_second_order(case, schemes):
    """Restore the production schemes once the log shows the switch iteration."""
    marker = f"\nTime = {SWITCH_ITERATION}\n"
    while True:
        time.sleep(20)
        try:
            if marker in open(f"{case}/log.simpleFoam", errors="ignore").read():
                break
        except OSError:
            pass
    shutil.copy(schemes + ".2nd", schemes)


def solver():
    while True:
        name = ready.get()
        if name is None:
            break
        case = f"cases/{name}"
        if not os.path.exists(f"{case}/constant/polyMesh/points"):
            log(f"{name}: no mesh, skipped"); continue
        schemes = f"{case}/system/fvSchemes"
        shutil.copy(schemes, schemes + ".2nd")
        text = open(schemes).read().replace("linearUpwind grad(U)", "upwind").replace("limitedLinear 1", "upwind")
        open(schemes, "w").write(text)
        threading.Thread(target=switch_to_second_order, args=(case, schemes), daemon=True).start()
        log(f"{name}: solving"); t0 = time.time()
        subprocess.run(["./run.sh", "solve"], cwd=case, env=env,
                       stdout=open(f"{case}/run_solve.out", "w"), stderr=subprocess.STDOUT)
        log(f"{name}: solve done in {(time.time() - t0) / 60:.0f} min")
        subprocess.run([sys.executable, "extract.py", case], stdout=open(f"{case}/extract.out", "w"), stderr=subprocess.STDOUT)
        log(f"{name}: metrics extracted")


if __name__ == "__main__":
    log("driver started")
    workers = [threading.Thread(target=mesher), threading.Thread(target=solver)]
    [w.start() for w in workers]; [w.join() for w in workers]
    log("all cases done")
