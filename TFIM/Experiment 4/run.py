"""Thresholds on the connected weak-field window and a fixed-amplitude mass scan."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from numerics import Database, measure, save, shape, uniform


MASSES = [0.32, 0.16, 0.08, 0.04, 0.02, 0.01]
WAVES = ["cosine", "mixed", "packet", "step"]
AMPLITUDES = [0.0005, 0.001, 0.002, 0.004, 0.008, 0.012, 0.02, 0.03,
              0.045, 0.06, 0.08, 0.10, 0.14, 0.18, 0.24]
TOLERANCES = [0.01, 0.05]


def stability_check(db, field, g0):
    rho, energy, *_ = db.solve(field, "NRC")
    other, other_energy, *_ = db.solve(field, "NRC", np.full(db.size, uniform(g0, db.size)[1]))
    h = 1e-6
    columns = [(db.evaluate(rho+h*e, field, "NRC")[1]-db.evaluate(rho-h*e, field, "NRC")[1])/(2*h)
               for e in np.eye(db.size)]
    hessian = np.array(columns)
    return dict(initial_density_difference=np.max(abs(rho-other)),
                initial_energy_difference=abs(energy-other_energy)/db.size,
                minimum_curvature=np.linalg.eigvalsh((hessian+hessian.T)/2)[0])


def scan_case(db, case):
    g0 = case["g0"]
    v = shape(case["wave"], db.size)
    samples = {}

    def sample(amplitude):
        if amplitude not in samples:
            row, = measure(db, g0, v, amplitude, ["NRC"])
            field = g0 + amplitude*v
            samples[amplitude] = dict(**case, amplitude=amplitude, field_min=min(field),
                                      field_max=max(field), crosses_gc=min(field)<=1<=max(field), **row)
        return samples[amplitude]["relative"]

    coarse = [sample(a) for a in AMPLITUDES]
    windows = []
    for tol in TOLERANCES:
        first = next((i for i, err in enumerate(coarse) if err > tol), None)
        if first is None:
            lo, hi, status = AMPLITUDES[-1], "", "right_censored"
        else:
            lo, hi = (AMPLITUDES[first-1] if first else 0), AMPLITUDES[first]
            for _ in range(8):
                mid = (lo + hi)/2
                if sample(mid) <= tol:
                    lo = mid
                else:
                    hi = mid
            status = "bracketed"
        windows.append(dict(**case, tolerance=tol, lambda_pass=lo, lambda_fail=hi, status=status,
                            alpha_pass=lo/case["mass"], later_pass=first is not None and
                            any(err<=tol for err in coarse[first+1:])))
    return list(samples.values()), windows


def main():
    rows, boundaries, fixed, transitions, checks = [], [], [], [], []
    for n in [48, 96]:
        db = Database(n, [1+side*m for m in MASSES for side in [-1, 1]])
        for side in [-1, 1]:
            for wave in WAVES:
                outcomes = []
                for mass in MASSES:
                    case = dict(N=n, side=side, mass=mass, g0=1+side*mass, wave=wave)
                    samples, windows = scan_case(db, case)
                    rows.extend(samples)
                    boundaries.extend(windows)
                    outcomes.append(next(r["relative"] for r in samples if r["amplitude"]==0.02))
                    if mass == 0.02:
                        for amplitude in [0.02, 0.24]:
                            field = case["g0"] + amplitude*shape(wave, n)
                            checks.append(dict(**case, amplitude=amplitude,
                                               **stability_check(db, field, case["g0"])))
                for tol in TOLERANCES:
                    passed = [m for m, err in zip(MASSES, outcomes) if err <= tol]
                    failed = [m for m, err in zip(MASSES, outcomes) if err > tol]
                    fixed.append(dict(N=n, side=side, wave=wave, amplitude=0.02, tolerance=tol,
                                      smallest_passing_mass=min(passed) if passed else "",
                                      first_failing_mass=failed[0] if failed else "",
                                      passing_masses=" ".join(map(str, passed)),
                                      failing_masses=" ".join(map(str, failed))))
                    for i in range(1, len(MASSES)):
                        lo, hi = MASSES[i], MASSES[i-1]
                        err_lo, err_hi = outcomes[i], outcomes[i-1]
                        if (err_lo <= tol) == (err_hi <= tol):
                            continue
                        for _ in range(8):
                            mid = (lo+hi)/2
                            row, = measure(db, 1+side*mid, shape(wave, n), 0.02, ["NRC"])
                            if (row["relative"] <= tol) == (err_lo <= tol):
                                lo, err_lo = mid, row["relative"]
                            else:
                                hi, err_hi = mid, row["relative"]
                        transitions.append(dict(N=n, side=side, wave=wave, amplitude=0.02,
                                                tolerance=tol, mass_low=lo, error_low=err_lo,
                                                mass_high=hi, error_high=err_hi))
    for filename, data in [("sweep.csv", rows), ("windows.csv", boundaries),
                           ("fixed_amplitude.csv", fixed), ("mass_transitions.csv", transitions),
                           ("stability.csv", checks)]:
        save(__file__, filename, data)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=True, layout="constrained")
    for ax, side in zip(axes, [-1, 1]):
        for wave in WAVES:
            group = [b for b in boundaries if b["N"]==96 and b["side"]==side and
                     b["wave"]==wave and b["tolerance"]==0.01]
            line, = ax.loglog([b["mass"] for b in group], [b["lambda_pass"] for b in group],
                              ".-", label=wave)
            for b in group:
                if b["status"]=="right_censored":
                    ax.plot(b["mass"], b["lambda_pass"], "^", color=line.get_color())
        ax.set(xlabel="Distance from critical field", title="Ordered side" if side<0 else "Disordered side")
    axes[0].set_ylabel("Amplitude at 1% error (triangle = lower bound)")
    axes[1].legend()
    fig.savefig(Path(__file__).with_name("window.png"), dpi=150)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
