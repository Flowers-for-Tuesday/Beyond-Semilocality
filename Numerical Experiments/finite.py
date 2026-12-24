"""Matched finite-field tests. Run once from any working directory."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
POTTS = OUT.parent / "Potts"
sys.path[:0] = [str(OUT.parent/"TFIM"), str(POTTS), str(POTTS/"Experiment 2")]
import numerics as jw
from density_functional import Functional
from protocol import shape, WAVES, DIRECT

SIZES = {"TFIM": (64, 128, 256), "Potts": (12, 14, 16)}
WEAK = tuple(.008/2**j for j in range(8))
FINITE = (.005, .02, .06)


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cases():
    for g in DIRECT:
        for wave in WAVES:
            if g in (.92, 1.08) and wave in ("mode1", "mixed"):
                for h in WEAK:
                    yield 1, g, wave, h
            if wave == "mixed":
                yield 2, g, wave, .0005
            for h in FINITE:
                yield 3, g, wave, h


def potts_db(n, radii):
    with (POTTS/"Experiment 2"/"ed"/f"uniform_L{n}.csv").open() as stream:
        data = [{k: float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    assert max(max(r["ground_res"], r["response_res"]) for r in data) < 3e-13
    db = Functional(n, data)
    # Complete the Fourier grid before applying the identical ring-distance cut.
    full = db.delta_nodes[:, np.minimum(np.arange(n), n-np.arange(n))]
    for radius in radii:
        cut = jw.truncate(full, radius)
        db.kernels[f"R={radius}"] = CubicSpline(db.r, cut[:, :n//2+1], extrapolate=False)
    return db


def run_size(model, n):
    ising = model == "TFIM"
    radii = (1, 2, 4, 8) if ising else (1, 3, 4)
    if ising:
        db = jw.Database(n, DIRECT)
    else:
        import torch
        from measure_ed import EvenChain
        torch.set_num_threads(1)
        chain = EvenChain(n, "cuda" if torch.cuda.is_available() else "cpu")
        db = potts_db(n, radii)
    baseline = ("LDA", "GGA") if ising else ("LDA", "R1", "R2")
    methods = {1: (*baseline, "NRC"),
               2: ("LDA", *(f"R={r}" for r in radii), "quadratic", "NRC"),
               3: (*baseline, "NRC")}
    refs = {}
    previous = None
    for exp, g, wave, h in cases():
        v = shape(n, wave)
        field = g + h*v
        if g != previous:
            if ising:
                r = jw.uniform(g, n)[1]
                k = jw.stiffness(g, n)[:n//2+1]
            else:
                r = db.hom(g)
                k = db.delta(r) + db.inverse(r, 1)
                _, _, psi, _, _ = chain.solve(g, chain.norm)
            for radius in radii:
                cut = (db.spline(f"R={radius}") if ising else db.kernels[f"R={radius}"])
                if min(k[0]+cut(r)) <= 0:
                    raise ArithmeticError(("Unstable cut", model, n, g, radius))
            previous = g
        key = g, wave, h
        if key not in refs:
            if ising:
                refs[key] = jw.exact(field)[1], ""
            else:
                _, rho, _, _, res = chain.solve(field, psi)
                refs[key] = rho.cpu().numpy(), res
        ref, ed_res = refs[key]
        signal = jw.rms(ref-r)
        for method in methods[exp]:
            if method == "quadratic":
                pred = r + np.fft.irfft(np.fft.rfft(h*v)/k, n=n)
                residual = ""
            elif ising:
                if exp == 3 and method == "NRC":
                    pred, _, residual, _ = jw.select_minimum(db, field, r)[0]
                else:
                    pred, _, residual, _ = db.solve(field, method)
            else:
                pred, residual = db.solve(field, method)
            err = jw.rms(pred-ref)
            if not np.isfinite(err/signal) or err <= 0:
                raise ArithmeticError((model, n, key, method))
            yield exp, dict(model=model, L=n, g=g, wave=wave, amplitude=h, method=method,
                            absolute=err, signal=signal, relative=err/signal,
                            euler_residual=residual, ed_residual=ed_res)


def main():
    results = {i: [] for i in (1, 2, 3)}
    for model, sizes in SIZES.items():
        for n in sizes:
            for exp, row in run_size(model, n):
                results[exp].append(row)
            print(model, n, "complete", flush=True)
    for exp, rows in results.items():
        write(OUT/f"Experiment {exp}"/"errors.csv", rows)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
