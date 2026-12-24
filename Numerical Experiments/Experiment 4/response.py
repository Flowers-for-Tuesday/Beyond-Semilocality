"""Native second response. This step never imports or evaluates a functional."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
SCAN = ROOT/"Potts"/"Experiment 3"/"response_scan"
sys.path[:0] = [str(SCAN), str(ROOT/"TFIM"/"Experiment 5"/"response_scan")]
from jw_response import Polar as FiniteRing
from potts import read, write, reduce_file

LENGTHS = (256,384,512,768,1024,1536,2048,3072,4096,6144,8192,16384,32768)
RINGS = (24,32,40,48,56,64,80,96,128)


class Polar(FiniteRing):
    def __init__(self, n, wave):
        super().__init__(n, wave)
        # Pair ±k explicitly. Rounding sin(2π-k) separately is amplified by
        # small energy denominators at large L, especially in the zero mode.
        self.ks[n//2:] = self.ks[:n//2][::-1].conj()


def jw_grid():
    return sorted([1., *[1+s*d for d in np.geomspace(1e-6,.12,151) for s in (-1,1)]])


def refine_jw(func):
    # Optimize inside observed turns, using a dimensionless local coordinate.
    grid = jw_grid()
    values = {g: func(g) for g in grid}
    for side in (-1, 1):
        indices = [i for i in range(1,len(grid)-1) if side*(grid[i]-1)>0 and
                   values[grid[i]][0] > max(values[grid[i-1]][0], values[grid[i+1]][0])]
        i = max(indices, key=lambda j: values[grid[j]][0])
        a, b = grid[i-1], grid[i+1]
        opt = minimize_scalar(lambda t: -func(a+(b-a)*t)[0], bounds=(0.,1.),
                              method="bounded", options={"xatol": 1e-10})
        if not opt.success:
            raise ArithmeticError(opt.message)
        g = a + (b-a)*opt.x
        values[g] = func(g)
    return sorted(values.items())


def jw(n):
    engine = Polar(n, "mixed")
    def native(g):
        b = engine.coefficients(g)[1]
        return np.linalg.norm(b), np.linalg.norm(b[1:])
    return [dict(model="TFIM", solver="JW", L=n, g=g, full=y, ac=ac, D="")
            for g,(y,ac) in refine_jw(native)]


def potts():
    ed = read(OUT/"ed_extra.csv")
    for n in (10,12,14,16,18,19):
        points = {float(r["g"]): r for r in ed if int(r["L"]) == n}
        assert len(points) == (187 if n<=16 else 5)
        if n >= 18:
            for r in read(SCAN/f"ed_{n}.csv"):
                if r["wave"] == "mixed":
                    points.setdefault(float(r["g"]), r)
        for g,r in sorted(points.items()):
            assert float(r["res"]) < 2e-13 and float(r["solve_res"]) < 3e-13
            yield dict(model="Potts", solver="ED", L=n, g=g,
                       full=float(r["full"]), ac=float(r["ac"]), D="")
    rows = [reduce_file(f) for f in sorted((SCAN/"raw").glob("*_h0.5_*.csv"))]
    rows.extend(read(OUT/"dmrg_extra.csv"))
    for n in RINGS:
        curve = [r for r in rows if int(r["L"]) == n]
        assert len({float(r["g"]) for r in curve}) == len(curve)
        assert len({int(r["D"]) for r in curve}) == 1
        for r in sorted(curve, key=lambda r: float(r["g"])):
            yield dict(model="Potts", solver="DMRG", L=n, g=float(r["g"]),
                       full=float(r["full"]), ac=float(r["ac"]), D=int(r["D"]))


if __name__ == "__main__":
    with ProcessPoolExecutor(5) as pool:
        rows = [r for group in pool.map(jw, LENGTHS) for r in group]
    rows.extend(potts())
    write(OUT/"response.csv", rows)
