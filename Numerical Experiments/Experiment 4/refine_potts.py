"""Calculate additional Potts backgrounds on cqa1. No functional enters here."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

OUT = Path(__file__).resolve().parent
SCAN = OUT.parents[1] / "Potts" / "Experiment 3" / "response_scan"
sys.path.insert(0, str(SCAN))
import potts


def midpoints(rows):
    # Halve the actual field intervals on BOTH sides of each measured maximum.
    points = []
    for side in (-1, 1):
        curve = sorted((float(r["g"]), float(r["full"])) for r in rows
                       if side * (float(r["g"]) - 1) > 0)
        j = max((i for i in range(1, len(curve)-1)
                 if curve[i][1] > max(curve[i-1][1], curve[i+1][1])),
                key=lambda i: curve[i][1])
        points.extend(round((curve[j][0]+curve[k][0])/2, 12) for k in (j-1, j+1))
    return points


def dmrg():
    rows = [potts.reduce_file(f) for f in sorted((SCAN/"raw").glob("*_h0.5_*.csv"))]
    jobs = []
    for n in sorted({r["L"] for r in rows}, reverse=True):
        curve = [r for r in rows if r["L"] == n]
        cfg = curve[0]
        for g in midpoints(curve):
            jobs.append((n, g, cfg["D"], .5, cfg["warm"], cfg["passes"], cfg["seed"]))
    if len(jobs) != 36:
        raise ValueError("Expected the nine original fine grids")
    potts.RAW = OUT / ".dmrg"
    potts.RAW.mkdir(exist_ok=True)
    with ThreadPoolExecutor(19) as pool:
        list(pool.map(potts.measure, jobs))
    extra = [potts.reduce_file(f) for f in sorted(potts.RAW.glob("*.csv"))]
    assert len(extra) == len(jobs)
    potts.write(OUT/"dmrg_extra.csv", extra)


def ed():
    import torch
    import ed_scan
    torch.set_num_threads(1)
    extra = []
    for n in (10, 12, 14, 16, 18, 19):
        base = [r for r in potts.read(SCAN/f"ed_{n}.csv") if r["wave"] == "mixed"]
        chain = ed_scan.OrbitChain(n, "cuda")
        blocks = {m: chain.bonds(m) for m in sorted({min(j%n, -j%n) for j in (0,1,2,3,4,6)})}
        psi = chain.norm
        grid = [1., *midpoints(base)]
        if n <= 16:
            grid.extend(float(r["g"]) for r in base)
        for g in sorted(set(grid)):
            records, psi = ed_scan.measure(chain, blocks, g, psi)
            extra.append(next(r for r in records if r["wave"] == "mixed"))
        print("ED", n, len(set(grid)), flush=True)
        potts.write(OUT/"ed_extra.csv", extra)
        del chain, blocks, psi


if __name__ == "__main__":
    {"ed": ed, "dmrg": dmrg}[sys.argv[1]]()
