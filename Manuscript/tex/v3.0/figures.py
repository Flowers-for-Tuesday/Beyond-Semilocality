"""Vector figures for the manuscript. Run with NumPy, SciPy and Matplotlib.
The mixed-field susceptibility panels use archived raw data when available.
Otherwise the manuscript uses the supplied critical.pdf for that comparison."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXP = HERE / "data"
OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)
JW = ROOT / "TFIM" / "Experiment 5" / "response_scan"
RAW = ROOT / "Potts" / "Experiment 3" / "response_scan" / "raw"

BLUE, TEAL, ORANGE, GRAY, PURPLE = "#24548c", "#007263", "#b34e19", "#555d69", "#73509b"
plt.rcParams.update({
    "font.size": 8, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .65, "legend.frameon": False, "legend.fontsize": 7,
    "lines.linewidth": 1.25, "lines.markersize": 3.3, "axes.labelpad": 2,
})


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(i, name):
    path = Path(f"Experiment {i}") / f"{name}.csv"
    if (EXP / path).is_file():
        return read(EXP / path)
    return read(ROOT / "Numerical Experiments" / path)


def select(rows, model, n, **keys):
    return [r for r in rows if r["model"] == model and int(r["L"]) == n
            and all(r[k] == val for k, val in keys.items())]


def panels(m, height):
    fig, axes = plt.subplots(m, 2, figsize=(7.03, height), layout="constrained")
    for i, ax in enumerate(axes.flat):
        ax.tick_params(length=3, width=.65, pad=2)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae0e5", lw=.5)
        ax.set_title(f"({chr(97+i)})", loc="left", fontsize=8, weight="bold", pad=3)
    return fig, axes


def stiffness():
    """Infinite-chain Ising stiffness, integrating separately at the gapless points."""
    from scipy.integrate import quad
    from math import hypot, sin, pi

    def spinor(k, g):
        a, b = g - 1 + 2*sin(k/2)**2, sin(k)
        return a, b, hypot(a, b)

    def response(k, q, g):
        a, b, d = spinor(k, g)
        u, v, w = spinor(k+q, g)
        return (1 - (a*u-b*v)/(d*w))/(d+w)

    def exact(q, g):
        if q == 0 and g == 1:
            return 0.
        val = quad(response, -pi, pi, args=(q, g), points=[-q, 0], limit=150)[0]
        return 2*pi/val

    q = np.r_[0., np.geomspace(.00001, .02, 36, endpoint=False), np.linspace(.02, .55, 90)]
    fig, ax = plt.subplots(figsize=(3.4, 2.05), layout="constrained")
    for g, color in [(.92, BLUE), (1., ORANGE)]:
        def density(k):
            a, _, d = spinor(k, g)
            return a/d
        r = quad(density, 0, pi)[0]/pi
        k = np.array([exact(x, g) for x in q])
        gga = k[0] + 32*.35*r**2*np.sin(q/2)**2
        ax.plot(q, k, color=color, label=rf"$g={g:g}$, exact")
        ax.plot(q, gga, color=color, ls="--", label=rf"$g={g:g}$, GGA")
    ax.set(xlim=(0, .55), ylim=(0, None), xlabel=r"Momentum $q$", ylabel=r"Stiffness $K(q)$")
    ax.tick_params(length=3, width=.65, pad=2)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.), ncol=2,
              columnspacing=2, borderaxespad=.05)
    fig.savefig(OUT / "stiffness.pdf")
    plt.close(fig)


def benchmarks():
    fig, axes = panels(2, 3.9)
    weak, cuts = table(1, "errors"), table(2, "errors")
    for j, (model, n) in enumerate([("TFIM", 256), ("Potts", 16)]):
        ax = axes[0, j]
        ax.set_title(f"{model},  $L={n}$", fontsize=9, pad=3)
        rows = select(weak, model, n, wave="mixed", g="0.92")
        for method, color, mark in [("LDA", GRAY, "s"), ("GGA" if j == 0 else "R1", ORANGE, "^"),
                                    ("R2", PURPLE, "v"), ("NRC", TEAL, "o")]:
            curve = [(float(r["amplitude"]), float(r["absolute"])) for r in rows
                     if r["method"] == method]
            if curve:
                x, y = zip(*sorted(curve))
                p = np.polyfit(np.log(x[:4]), np.log(y[:4]), 1)[0]
                ax.loglog(x, y, marker=mark, color=color, label=f"{method}  ({p:.2f})")
        ax.set(xlabel=r"Amplitude $\lambda$", ylabel=r"Absolute error $d$", ylim=(2e-11, .007))
        ax.legend(loc="lower right", handlelength=1.4, borderaxespad=.15, labelspacing=.28)
        ax = axes[1, j]
        rows = select(cuts, model, n)
        for offset, method, label, color, mark in [
            (-.21, "R=1", r"$R=1$", GRAY, "s"), (-.07, "R=4", r"$R=4$", ORANGE, "^"),
            (.07, "quadratic", "Linear", BLUE, "D"), (.21, "NRC", "NRC", TEAL, "o")]:
            curve = sorted((float(r["g"]), 100*float(r["relative"])) for r in rows
                           if r["method"] == method)
            assert [g for g, y in curve] == [.6, .92, 1., 1.08, 1.4]
            ax.semilogy(np.arange(5)+offset, [y for _, y in curve], marker=mark, ms=4,
                        ls="none", color=color, label=label)
        ax.set_xticks(range(5), ["0.60", "0.92", "1.00", "1.08", "1.40"])
        ax.set(xlabel=r"Background field $g$", ylabel=r"Relative error $\epsilon$ (%)",
               ylim=(7e-6, 250), xlim=(-.48, 4.48))
        ax.set_yticks([1e-5, 1e-3, .1, 10, 100])
        ax.axvspan(1.55, 2.45, color="#eef2f6", zorder=-1)
        ax.legend(loc="lower center", bbox_to_anchor=(.55, 1.), ncol=4, borderaxespad=0.,
                  handletextpad=.3, handlelength=1, columnspacing=1.3)
    fig.savefig(OUT / "accuracy.pdf")
    plt.close(fig)


def projected_response(model, n, grid):
    """v^T chi v/L. Use the signed first-order profile, not its rms norm."""
    from jw_response import Polar, shape
    if model == "TFIM":
        ring = Polar(n, "mixed")
        ring.ks[n//2:] = ring.ks[:n//2][::-1].conj()
        return [(g, np.vdot(ring.c, ring.coefficients(g)[0]).real) for g in grid]
    v = shape(n, "mixed")
    data = []
    for path in RAW.glob(f"L{n}_*_h0.5_*.csv"):
        rec = read(path)[1:]
        h = float(rec[1]["amp"])
        assert np.allclose([float(r["amp"]) for r in rec], [0, h, -h, 2*h, -2*h])
        _, p, m, pp, mm = np.array([[float(r[f"r{i}"]) for i in range(n)] for r in rec])
        linear = (8*(p-m) - pp + mm)/(12*h)
        data.append((float(rec[0]["g"]), v @ linear/n))
    assert len(data) >= 25
    return sorted(data)


def critical():
    sys.path.insert(0, str(JW))
    fig, axes = panels(2, 3.46)
    response, control = table(4, "response"), table(4, "nrc")
    for j, (model, n) in enumerate([("TFIM", 256), ("Potts", 64)]):
        native = select(response, model, n)
        ax = axes[0, j]
        ax.set_title(f"{model},  $L={n}$", fontsize=9, pad=3)
        grid = sorted(float(r["g"]) for r in native if abs(float(r["g"])-1) < .036)
        projection = projected_response(model, n, grid)
        ax.plot(*zip(*projection), color=BLUE, marker="o" if j else None, ms=2.5)
        ax.set_ylabel(r"Susceptibility $\chi_v$")
        ax.tick_params(labelbottom=False)
        for a in axes[:2, j]:
            a.axvline(1, color=GRAY, lw=.75, ls=":", zorder=0)
            a.set_xlim((.965, 1.035) if not j else (.969, 1.031))
            a.set_xticks([.97,.98,.99,1.,1.01,1.02,1.03])
        ax = axes[1, j]
        for rows,key,color,label,marker,line in [
            (native,"full",BLUE,r"$R_2$","o","-"),
            (native,"ac",ORANGE,r"$R_{2,\perp}$","^","--"),
            (select(control,model,n),"C2",TEAL,r"NRC $C_2$","s","-")]:
            data = {float(r["g"]):float(r[key]) for r in rows}
            curve = [(g, data[g]/data[1.]) for g in sorted(data) if abs(g-1) < .036]
            ax.plot(*zip(*curve), label=label, color=color, ls=line,
                    marker=marker if j else None, ms=2.4)
        ax.axhline(1, color=GRAY, lw=.7, ls=":", zorder=0)
        ax.set(xlabel=r"Background field $g$", ylabel=r"Ratio to value at $g_c$",
               ylim=(0, 12.8 if not j else 8.5))
        ax.legend(loc="upper center", ncol=3, columnspacing=1.4, borderaxespad=.05)
    fig.savefig(OUT / "response.pdf")
    plt.close(fig)


def scaling():
    fig, axes = panels(1, 1.87)
    peaks = table(4, "peaks")
    for j, (model, power) in enumerate([("TFIM", 1.), ("Potts", 1.2)]):
        ax = axes[j]
        ax.set_title(rf"{model},  $1/\nu={power:g}$", fontsize=9, pad=3)
        pts = [r for r in peaks if r["model"] == model and r["metric"] == "full"
               and (not j or int(r["L"]) >= 32)]
        x = np.array([int(r["L"]) for r in pts])
        for key, name, color, mark in [("dl",r"$1-g_-$",ORANGE,"o"),
                                        ("dr",r"$g_+-1$",BLUE,"s"),
                                        ("width",r"$W$",TEAL,"^")]:
            y = np.array([float(r[key]) for r in pts])
            ax.semilogx(x, y*x**power, base=2, label=name, color=color, marker=mark)
        ticks = [256,512,1024,2048,4096,8192,32768] if not j else [32,40,48,64,80,96,128]
        ax.set_xticks(ticks, list(map(str,ticks)))
        ax.set(xlabel=r"Ring length $L$", ylabel=r"Field distance $\times\,L^{1/\nu}$",
               ylim=(0,6.35 if not j else 5.3))
        ax.legend(loc="lower center", ncol=3, borderaxespad=.1)
    fig.savefig(OUT / "scaling.pdf")
    plt.close(fig)


if __name__ == "__main__":
    stiffness()
    benchmarks()
    scaling()
    if (JW / "jw_response.py").exists() and RAW.exists():
        critical()
    elif (OUT / "response.pdf").exists() or (OUT / "critical.pdf").exists():
        print("Using the supplied vector figure for the projected susceptibility and response.")
    else:
        raise FileNotFoundError("Need critical.pdf or the original JW solver and Potts density scans.")
