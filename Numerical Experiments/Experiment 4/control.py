"""Compute the error coefficient separately, with no feedback to response.py."""
from concurrent.futures import ProcessPoolExecutor
from response import OUT, SCAN, LENGTHS, Polar, read, write, refine_jw
from peaks import functional_comparison


def jw(n):
    engine = Polar(n, "mixed")
    def error(g):
        return functional_comparison(engine, g, *engine.coefficients(g))
    return [dict(model="TFIM", solver="JW", L=n, g=g, C2=y, D="")
            for g,(y,_) in refine_jw(error)]


if __name__ == "__main__":
    with ProcessPoolExecutor(5) as pool:
        rows = [r for group in pool.map(jw, LENGTHS) for r in group]
    data = read(SCAN/"reference.csv") + read(OUT/"control_extra.csv")
    for r in sorted(data, key=lambda r: (int(r["L"]), float(r["g"]))):
        if int(r["stencil"]) == 0:
            rows.append(dict(model="Potts", solver="DMRG", L=int(r["L"]),
                             g=float(r["g"]), C2=float(r["absolute_C2"]), D=int(r["D"])))
    write(OUT/"nrc.csv", rows)
