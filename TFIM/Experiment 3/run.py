"""Separate a generic Hessian benefit from sensitivity to its long-range part."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from numerics import Database, measure, save, shape, stiffness, truncate


def main():
    rows, modes = [], []
    for n in [64, 128, 256]:
        cases = [(regime, 1+sign*m) for regime, m in [("gapped", 0.35), ("crossover", 2*np.pi/n)]
                 for sign in [-1, 1]] + [("rounded", 1.0)]
        db = Database(n, [g for _, g in cases])
        q = 2*np.pi*np.arange(n)/n
        for regime, g0 in cases:
            case = dict(N=n, regime=regime, g0=g0, mass=abs(g0-1))
            k = stiffness(g0, n)
            delta = k - k[0]
            controls = {f"R={radius}": k[0] + truncate(delta, radius) for radius in [1, 2, 4, 8]}
            # Refit two coefficients on two modes, then test four unseen modes.
            basis = np.column_stack([1-np.cos(q), (1-np.cos(q))**2])
            train = [1, 4]
            controls["refit R=2"] = k[0] + basis @ np.linalg.solve(basis[train], delta[train])
            for name, approx in controls.items():
                for j in [1, 2, 3, 4, 5, 6]:
                    modes.append(dict(**case, control=name, mode=j, q=q[j],
                                      use="calibration" if name=="refit R=2" and j in train else "test",
                                      exact_K=k[j], control_K=approx[j],
                                      relative_chi_error=abs(k[j]/approx[j]-1),
                                      relative_deltaK_error=abs((approx[j]-k[j])/delta[j])))
            methods = ["LDA", "GGA", "R=1", "R=2", "R=4", "R=8", "quadratic", "NRC"]
            for row in measure(db, g0, shape("mixed", n), 0.0005, methods):
                rows.append(dict(**case, wave="mixed", amplitude=0.0005, **row))
    save(__file__, "densities.csv", rows)
    save(__file__, "kernel_modes.csv", modes)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=True, layout="constrained")
    for ax, sign in zip(axes, [-1, 1]):
        for regime, style in [("gapped", "o-"), ("crossover", "s--")]:
            for method in ["R=4", "NRC"]:
                subset = [r for r in rows if r["regime"]==regime and r["method"]==method
                          and np.sign(r["g0"]-1)==sign]
                ax.semilogy([r["N"] for r in subset], [r["relative"] for r in subset],
                            style, label=f"{regime}, {method}")
        ax.set(xlabel="Chain length", title="Ordered side" if sign < 0 else "Disordered side",
               xticks=[64, 128, 256])
    axes[0].set_ylabel("Relative induced-density error")
    axes[1].legend(fontsize=8)
    fig.savefig(Path(__file__).with_name("range.png"), dpi=150)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
