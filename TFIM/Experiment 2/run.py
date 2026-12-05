"""Weak-field order on the same finite chain as the independent JW solution."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from numerics import Database, exact, measure, rms, save, shape, stiffness, uniform


def validate(db, g0, v):
    n = db.size
    r = uniform(g0, n)[1]
    field = g0 + 0.04*v
    rho = uniform(field, n)[1]
    direction = np.random.default_rng(13).normal(size=n)
    direction /= np.linalg.norm(direction)
    gradient = db.evaluate(rho, field, "NRC")[1]
    hessian = stiffness(g0, n)
    pulse = np.eye(1, n)[0]
    rows = []
    for h in [1e-4, 1e-5, 1e-6]:
        def grad_at(sign):
            return db.evaluate(r + sign*h*pulse, np.full(n, g0), "NRC")[1]
        column = (grad_at(1) - grad_at(-1))/(2*h)
        slope = (db.evaluate(rho+h*direction, field, "NRC")[0] -
                 db.evaluate(rho-h*direction, field, "NRC")[0])/(2*h)
        susceptibility = (exact(g0+h*pulse)[1]-exact(g0-h*pulse)[1])/(2*h)
        rows.append(dict(N=n, g0=g0, h=h, gradient_error=abs(slope-gradient@direction),
                         hessian_max_error=np.max(np.abs(np.fft.fft(column)-hessian)),
                         jw_chi_max_error=np.max(np.abs(np.fft.fft(susceptibility)-1/hessian))))
    return rows


def main():
    methods = ["LDA", "GGA", "NRC"]
    rows, fits, checks, refinements = [], [], [], []
    fig, ax = plt.subplots(layout="constrained")
    for n in [48, 96]:
        backgrounds = [0.92, 1.08]
        db = Database(n, backgrounds)
        fine = Database(n, backgrounds, refinement=2)
        for g0 in backgrounds:
            v = shape("mixed", n)
            checks.extend(validate(db, g0, v))
            for wave in ["mixed", "cosine"]:
                v = shape(wave, n)
                amplitudes = 0.008 / 2.0**np.arange(7)
                series = {method: [] for method in methods}
                for amplitude in amplitudes:
                    for row in measure(db, g0, v, amplitude, methods):
                        method = row["method"]
                        errors = series[method]
                        local = np.log2(errors[-1]/row["abs_rms"]) if errors else ""
                        errors.append(row["abs_rms"])
                        rows.append(dict(N=n, g0=g0, wave=wave, amplitude=amplitude,
                                         local_order=local, **row))
                field = g0 + amplitudes[-1]*v
                coarse_rho = db.solve(field, "NRC")[0]
                fine_rho = fine.solve(field, "NRC")[0]
                refinements.append(dict(N=n, g0=g0, wave=wave, amplitude=amplitudes[-1],
                                        grid_change_rms=rms(coarse_rho-fine_rho),
                                        nrc_error=series["NRC"][-1]))
                for method, errors in series.items():
                    x, y = np.log(amplitudes[-4:]), np.log(errors[-4:])
                    p, c = np.polyfit(x, y, 1)
                    r2 = 1 - np.sum((y-p*x-c)**2)/np.sum((y-y.mean())**2)
                    fits.append(dict(N=n, g0=g0, wave=wave, method=method, order=p,
                                     r_squared=r2, min_lambda=amplitudes[-1], max_lambda=amplitudes[-4]))
                    if (n, g0, wave) == (96, 1.08, "mixed"):
                        ax.loglog(amplitudes, errors, "o-", label=f"{method} (p={p:.3f})")
    for filename, data in [("sweep.csv", rows), ("orders.csv", fits),
                           ("checks.csv", checks), ("refinement.csv", refinements)]:
        save(__file__, filename, data)
    ax.set(xlabel="Field amplitude", ylabel="Absolute density RMS error",
           title="Weak-field scaling, N=96, g0=1.08, mixed field")
    ax.legend()
    fig.savefig(Path(__file__).with_name("orders.png"), dpi=150)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
