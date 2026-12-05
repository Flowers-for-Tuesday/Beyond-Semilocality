"""Infer the thermal exponent from D1(L) = A L^p on periodic Potts chains."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
SIZES = tuple(range(6, 19))
MAIN_WINDOW = (8, 18)


def save(name, rows):
    path = OUT / name
    temp = path.with_suffix(".csv.tmp")
    with temp.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def fit(length, difference):
    p, log_amplitude = np.polyfit(np.log(length), np.log(difference), 1)
    return np.exp(log_amplitude), p


def reference_checks(data):
    checks = []
    for length in (8, 10, 12):
        with (OUT.parent / "uniform" / f"L{length}.csv").open(encoding="utf-8") as stream:
            ref, = [r for r in csv.DictReader(stream) if float(r["g"]) == 1]
        row = data[length]
        checks.append(dict(L=length, density_difference=abs(row["r"] - float(ref["r"])),
                           K0_relative_error=abs(row["K0"] / float(ref["K0"]) - 1),
                           K1_relative_error=abs(row["K1"] / float(ref["K1"]) - 1)))
    if any(max(c["K0_relative_error"], c["K1_relative_error"]) > 1e-9 for c in checks):
        raise ArithmeticError("Curvature differs from the independent ED reference")
    return checks


def analyse(rows):
    data = {row["L"]: row for row in rows}
    if sorted(data) != list(SIZES) or len(rows) != len(SIZES):
        raise ValueError("Incomplete or duplicated chain lengths")
    lengths = np.array(SIZES)
    d1 = np.array([data[l]["D1"] for l in lengths])
    from_curvatures = [1 / data[l]["K0"] - 1 / data[l]["K1"] for l in lengths]
    if not np.all(d1 > 0) or not np.allclose(d1, from_curvatures, atol=1e-13, rtol=1e-13):
        raise ValueError("Inconsistent curvature differences")
    save("solver_checks.csv", reference_checks(data))

    fits = []
    for lo, hi in [(6, 18), MAIN_WINDOW, (10, 18), (12, 18)]:
        use = (lengths >= lo) & (lengths <= hi)
        amplitude, p = fit(lengths[use], d1[use])
        x = 1 - p / 2
        nu = 1 / (2 - x)
        prediction = amplitude * lengths[use]**p
        fits.append(dict(L_min=lo, L_max=hi, n=int(sum(use)), A=amplitude, p=p,
                         max_relative_error=max(abs(prediction/d1[use]-1)),
                         x=x, nu=nu, alpha=nu*p))
    save("inference.csv", fits)

    train = (lengths >= MAIN_WINDOW[0]) & (lengths <= 16)
    test = lengths > 16
    amplitude, p = fit(lengths[train], d1[train])
    predicted = amplitude * lengths[test]**p
    save("size_holdout.csv", [
        dict(L_min=MAIN_WINDOW[0], L_train_max=16, A_train=amplitude, p_train=p,
             L_test=l, predicted=y, measured=d,
             relative_error=abs(y/d - 1)) for l, y, d in zip(lengths[test], predicted, d1[test])
    ])

    main = next(r for r in fits if (r["L_min"], r["L_max"]) == MAIN_WINDOW)
    fig, (signal, exponent) = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
    signal.loglog(lengths, d1, "o", color="#285b7d", label="ED", ms=4)
    grid = np.linspace(*MAIN_WINDOW, 150)
    signal.loglog(grid, main["A"] * grid**main["p"], color="#bc592a",
                  label=f"Power law, p = {main['p']:.4f}")
    signal.set(xlabel="Chain length L", ylabel="Inverse-curvature difference D1",
               title="Critical response (log-log)")
    signal.set_xticks([6, 8, 12, 18], labels=["6", "8", "12", "18"], minor=False)
    signal.set_yticks([.7, .8, .9, 1., 1.1], labels=["0.7", "0.8", "0.9", "1.0", "1.1"])
    signal.minorticks_off()
    signal.legend()
    cutoffs = [r["L_min"] for r in fits]
    exponent.plot(cutoffs, [r["p"] for r in fits], "o-", color="#285b7d", label="Fit")
    exponent.axhline(0.4, color="0.4", ls=":", label="Potts value 2/5")
    exponent.set(xlabel="Minimum chain length in fit", ylabel="Thermal exponent p",
                 title="Window sensitivity (maximum L = 18)", xticks=cutoffs)
    exponent.ticklabel_format(axis="y", useOffset=False)
    exponent.legend()
    fig.savefig(OUT / "universality.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-only", action="store_true")
    parser.add_argument("--device", choices=["cpu", "cuda"])
    args = parser.parse_args()
    if args.fit_only:
        with (OUT / "curvatures.csv").open(encoding="utf-8") as stream:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]
    else:
        import torch
        from measure import measure
        device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
        torch.set_num_threads(1)
        rows = []
        for length in SIZES:
            print(f"Computing critical curvatures at L={length}", flush=True)
            rows.append(measure(length, device))
            if device == "cuda":
                torch.cuda.empty_cache()
        save("curvatures.csv", rows)
    analyse(rows)


if __name__ == "__main__":
    main()
