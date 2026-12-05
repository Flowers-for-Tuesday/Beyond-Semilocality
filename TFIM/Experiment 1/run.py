"""Compare variational predictions on identical fields."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from numerics import Database, measure, save, shape


def main():
    size = 96
    backgrounds = [0.7, 0.96, 1.04, 1.3]
    db = Database(size, backgrounds)
    methods = ["LDA", "GGA", "NRC"]
    rows, sites = [], []
    for g0 in backgrounds:
        for wave in ["cosine", "mixed", "packet", "step"]:
            v = shape(wave, size)
            for amplitude in [0.005, 0.04, 0.12]:
                case = dict(N=size, g0=g0, wave=wave, amplitude=amplitude)
                profiles = {}
                for row in measure(db, g0, v, amplitude, methods, profiles):
                    rows.append({**case, **row})
                sites.extend({**case, "site": i, **{k: y[i] for k, y in profiles.items()}}
                             for i in range(size))
    save(__file__, "metrics.csv", rows)
    save(__file__, "profiles.csv", sites)
    case = [r for r in sites if r["g0"] == 1.04 and r["wave"] == "mixed"
            and r["amplitude"] == 0.04]
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(7, 5), layout="constrained")
    for method in ["exact", *methods]:
        y = np.array([r[method] for r in case])
        axes[0].plot(y, label=method, linestyle="--" if method == "NRC" else "-")
        if method != "exact":
            axes[1].plot(y - [r["exact"] for r in case], label=method)
    axes[0].set(ylabel="Transverse density", title="Mixed field, N=96, g0=1.04, amplitude=0.04")
    axes[0].legend(ncol=4)
    axes[1].set(xlabel="Site", ylabel="Density error")
    fig.savefig(Path(__file__).with_name("comparison.png"), dpi=150)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
