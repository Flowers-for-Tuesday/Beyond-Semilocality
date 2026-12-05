"""Reproduce all tables and the figure for the independent Potts benchmark."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, curve_fit
from threadpoolctl import threadpool_limits

from potts_ed import Sector, dense_reference


OUT = Path(__file__).resolve().parent
SIZES = (4, 6, 8, 10, 12, 14)
FIELDS = (0., .05, .25, .5, .8, .96, .98, .99, .995, 1., 1.005,
          1.01, 1.02, 1.04, 1.25, 2., 4., 20.)
V = 3*np.sqrt(3)/4
E_BULK = -2/3-np.sqrt(3)/np.pi


def save(name, rows):
    with (OUT/name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect(n):
    neutral, charged = Sector(n, 0), Sector(n, 1)
    correlation = neutral.pair_sum(n//2)
    rows, checks = [], []
    for g in FIELDS:
        states = neutral.solve(g, count=2 if g == 1 else 1)
        ground = states[0]
        spin, = charged.solve(g)
        energy = ground.energy/n
        row = dict(L=n, g=g, energy=ground.energy, e=energy, rho=ground.density,
                   bond=-energy-g*ground.density,
                   corr_half=ground.vector @ (correlation @ ground.vector)/n,
                   gap_spin=spin.energy-ground.energy,
                   scaled_gap_derivative=n*n*(ground.density-spin.density),
                   gap_thermal=states[1].energy-ground.energy if g == 1 else "",
                   residual_max=max(s.residual for s in [*states, spin]))
        rows.append(row)
        if n==4 and g in (0.5, 1., 2.):
            energies, rho = dense_reference(n, g)
            checks.extend([
                ("dense_energy", g, abs(ground.energy-energies[0])),
                ("dense_spin_gap", g, abs(row["gap_spin"]-(energies[1]-energies[0]))),
                ("dense_density", g, abs(rho-ground.density))])
            if g == 1:
                checks.append(("dense_thermal_gap", g, abs(row["gap_thermal"]-(energies[3]-energies[0]))))
        if g in (.5, 1., 2.):
            for step in (2e-4, 1e-4):
                plus, = neutral.solve(g+step)
                minus, = neutral.solve(g-step)
                checks.append((f"HF_h{step:g}", g,
                               abs(ground.density+(plus.energy-minus.energy)/(2*step*n))))
                if g == 1:
                    row[f"chi_h{step:g}"] = (plus.density-minus.density)/(2*step)
    at = {r["g"]: r for r in rows}
    checks.extend([("zero_field_energy", 0., abs(at[0.]["e"]+1)),
                   ("zero_field_density", 0., abs(at[0.]["rho"])),
                   ("selfdual_density", 1., abs(at[1.]["rho"]+at[1.]["e"]/2))])
    for g in (.05, .25, .5, .8):
        checks.append(("duality_energy", g, abs(at[g]["e"]-g*at[1/g]["e"])))
    critical = at[1.]
    suscept = [critical.pop(f"chi_h{h:g}") for h in (2e-4,1e-4)]
    chi = (4*suscept[1]-suscept[0])/3
    diagnostic = dict(**critical, chi_h2e4=suscept[0], chi_h1e4=suscept[1], chi=chi,
                      x_spin_gap=n*critical["gap_spin"]/(2*np.pi*V),
                      x_thermal_gap=n*critical["gap_thermal"]/(2*np.pi*V))
    return rows, diagnostic, [dict(L=n, check=name, g=g, absolute_error=error)
                               for name, g, error in checks]


def crossings(scan):
    grid = np.array([x for x in FIELDS if .96 <= x <= 1.04])
    curves = {n: np.array([r["gap_spin"]*n for r in scan if r["L"]==n
                           and r["g"] in grid]) for n in SIZES}
    rows = []
    for n, m in zip(SIZES, SIZES[1:]):
        diff = curves[m]-curves[n]
        i, = np.flatnonzero(diff[:-1]*diff[1:] < 0)
        root = brentq(PchipInterpolator(grid, diff), grid[i], grid[i+1])
        linear = grid[i]-diff[i]*(grid[i+1]-grid[i])/(diff[i+1]-diff[i])
        rows.append(dict(L=n, L_next=m, g_lower=grid[i], g_upper=grid[i+1],
                         g_cross=root, linear_cross=linear, error_from_one=abs(root-1)))
    return rows


def fit_sizes(critical, start):
    sample = [r for r in critical if r["L"]>=start]
    def col(key):
        return np.array([r[key] for r in sample])
    n = col("L").astype(float)
    def slope(key):
        return np.polyfit(np.log(n), np.log(col(key)), 1)[0]
    design = np.column_stack([np.ones_like(n), n**-2, n**-4])
    e, casimir, _ = np.linalg.lstsq(design, col("e"), rcond=None)[0]
    density = np.linalg.lstsq(design, col("rho"), rcond=None)[0][0]
    nu = 1/slope("scaled_gap_derivative")
    x_spin = -slope("corr_half")/2
    # Include the regular susceptibility background; leave the power free.
    def thermal_response(length, offset, amplitude, power):
        return offset + amplitude*length**power
    (_, _, power), _ = curve_fit(thermal_response, n, col("chi"), p0=[-1., 1., .5], maxfev=20000)
    last = sample[-1]
    values = [("e_bulk", e, E_BULK), ("rho_critical", density, -E_BULK/2),
              ("c", -6*casimir/(np.pi*V), 4/5), ("z", -slope("gap_spin"), 1.),
              ("nu_gap_slope", nu, 5/6), ("x_spin_correlation", x_spin, 2/15),
              ("beta", nu*x_spin, 1/9), ("alpha_over_nu_chi", power, 2/5),
              ("alpha", nu*power, 1/3)]
    return [dict(observable=name, L_min=start, L_max=last["L"], estimate=value,
                 standard=standard, difference=value-standard) for name, value, standard in values]


def plot(scan, critical):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    for n in (6, 10, 14):
        rows = [r for r in scan if r["L"]==n and .25<=r["g"]<=2.]
        g = [r["g"] for r in rows]
        axes[0,0].plot(g, [r["rho"] for r in rows], ".-", label=f"L={n}")
        axes[0,1].plot(g, [r["corr_half"] for r in rows], ".-")
        near = [r for r in rows if .96<=r["g"]<=1.04]
        axes[1,0].plot([r["g"] for r in near], [n*r["gap_spin"] for r in near], ".-")
    axes[0,0].set(ylabel="Transverse density")
    axes[0,0].legend()
    axes[0,1].set(ylabel="Spin correlation at L/2")
    axes[1,0].set(ylabel="Scaled charge gap")
    for ax in axes.flat[:3]:
        ax.set_xlabel("Transverse field g")
        ax.axvline(1, color="gray", linestyle=":", lw=1)
    ax = axes[1,1]
    ax.plot(SIZES, [r["chi"] for r in critical], "o-", color="tab:purple")
    ax.set(xlabel="Chain length L", ylabel="Thermal susceptibility at g=1", xticks=SIZES)
    fig.savefig(OUT/"benchmark.png", dpi=160)
    plt.close(fig)


def main():
    scan, critical, checks = [], [], []
    for n in SIZES:
        print(f"Solving L={n}", flush=True)
        rows, at_critical, diagnostics = collect(n)
        scan.extend(rows)
        critical.append(at_critical)
        checks.extend(diagnostics)
    cross = crossings(scan)
    fits = [row for start in (6, 8) for row in fit_sizes(critical, start)]
    for filename, data in [("field_scan.csv", scan), ("critical.csv", critical),
                           ("checks.csv", checks), ("crossings.csv", cross), ("fits.csv", fits)]:
        save(filename, data)
    plot(scan, critical)
    for c in checks:
        limit = 1e-6 if c["check"].startswith("HF_") else 1e-9
        if c["absolute_error"] > limit:
            raise RuntimeError(f"Failed benchmark: {c}")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
