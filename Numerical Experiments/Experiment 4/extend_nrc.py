"""Extend NRC to the two largest rings and resolve the plotted central region."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

OUT = Path(__file__).resolve().parent
LEGACY = OUT.parents[1]/"Potts"/"Experiment 3"
sys.path.insert(0, str(LEGACY/"dmrg"))
import measure
from analyse import reduce_file, save


if __name__ == "__main__":
    measure.ROOT = LEGACY/"response_scan"
    measure.RAW = OUT/".control"
    measure.RAW.mkdir(exist_ok=True)
    args = SimpleNamespace(step=.25, krylov=6, warm=14, passes=[6])
    jobs = []
    for n, cap, lo, step in [(128,64,.006,.001), (96,56,.009,.0015)]:
        for offset in [0., *[s*(lo+i*step) for s in (-1,1) for i in range(6)]]:
            jobs.append((n, cap, offset*n**1.2, 317, args))
    # Match the existing L=64 control, including its bond dimension and sweeps.
    center = SimpleNamespace(step=.25, krylov=6, warm=10, passes=[5])
    for i in range(1, 7):
        for sign in (-1, 1):
            jobs.append((64, 40, sign*.002*i*64**1.2, 317, center))
    with ThreadPoolExecutor(22) as pool:
        list(pool.map(measure.solve, jobs))
    extra = [r for f in sorted(measure.RAW.glob("*.csv"))
             for r in reduce_file(f) if r["stencil"] == 0]
    assert len(extra) == len(jobs)
    save(OUT/"control_extra.csv", extra)
