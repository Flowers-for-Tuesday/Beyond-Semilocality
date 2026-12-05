"""Binary64 reference densities and full uniform Hessians for Experiment 2."""
import argparse
import csv
from math import sqrt
from pathlib import Path
import sys

import numpy as np
import torch

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
sys.path.insert(0, str(OUT.parent / "Experiment 3"))
from protocol import SIZES, backgrounds, cases, grid, shape
from symmetry_ed import OrbitChain, dot, ground, projected_solve
from response_ed import save


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    tmp = path.with_suffix(".csv.tmp")
    save(tmp, rows)
    tmp.replace(path)


class EvenChain:
    """Fold the Q=0 basis under charge conjugation, which survives arbitrary g_i."""
    def __init__(self, length, device):
        self.length, self.device = length, device
        size = 3**(length-1)
        labels = torch.arange(size, device=device, dtype=torch.int32)
        conj = torch.zeros_like(labels)
        for j in range(length-1):
            d = labels // 3**j % 3
            conj += (-d % 3)*3**j
        reps = labels[labels <= conj]
        ids = torch.empty_like(labels)
        index = torch.arange(len(reps), device=device, dtype=torch.int32)
        ids[reps.long()] = index
        ids[conj[reps.long()].long()] = index
        self.norm = torch.full((len(reps),), sqrt(2.), device=device, dtype=torch.float64)
        self.norm[0] = 1.
        self.sites = torch.empty((len(reps), length), device=device, dtype=torch.float64)
        cols = torch.empty((len(reps), 2*length), device=device, dtype=torch.int32)
        val = torch.empty_like(cols, dtype=torch.float64)
        for first in range(0, len(reps), 32768):
            s = slice(first, first+32768)
            x = reps[s]
            digits = [x // 3**j % 3 for j in range(length-1)]
            digits.insert(0, -sum(digits) % 3)
            for j, a in enumerate(digits):
                k = (j+1) % length
                b = digits[k]
                self.sites[s,j] = (a == 0).double()*1.5-.5
                for col, sign in enumerate((-1, 1)):
                    y = (x + ((a+sign)%3-a)*(3**j//3)
                           + ((b-sign)%3-b)*(3**k//3))
                    target = ids[y.long()]
                    cols[s,2*j+col] = target
                    val[s,2*j+col] = -.5*self.norm[s]/self.norm[target.long()]
        ptr = torch.arange(len(reps)+1, dtype=torch.int32, device=device)*(2*length)
        self.bonds = torch.sparse_csr_tensor(ptr, cols.flatten(), val.flatten(),
                                             size=(len(reps), len(reps)), device=device)
        self.transverse = self.sites.sum(1)

    def solve(self, field, initial):
        if np.ndim(field) == 0:
            diagonal = -field*self.transverse
        else:
            diagonal = -(self.sites @ torch.as_tensor(field, device=self.device))
        energy, psi, res = ground(self.bonds, diagonal, initial, tolerance=9e-14)
        rho = self.sites.T @ psi.square()
        return energy, rho, psi, diagonal, res

    def uniform(self, g, initial):
        en, rho, psi, diagonal, res = self.solve(g, initial)
        source = (self.sites[:,0]-rho[0])*psi
        tangent, residual = projected_solve(self.bonds, diagonal, en, source, psi, tol=7e-14)
        chi = np.fft.rfft((2*(self.sites.T @ (psi*tangent))).cpu().numpy())
        if np.max(np.abs(chi.imag)) > 1e-10 or chi.real.min() <= 0:
            raise ArithmeticError("Invalid response symmetry or sign")
        row = dict(g=g, r=rho.mean().item(), e=en/self.length, ground_res=res,
                   response_res=residual, **{f"K{n}":1/v for n,v in enumerate(chi.real)})
        return row, psi


def measure_direct(length, device, folder):
    uniform_path = folder/f"uniform_L{length}.csv"
    rows = read(uniform_path) if uniform_path.exists() else []
    done = {float(r["g"]) for r in rows}
    ref_path = folder/f"fields_L{length}.csv"
    fields = read(ref_path) if ref_path.exists() else []
    measured = {(float(r["g0"]),r["wave"],float(r["amp"])) for r in fields}
    nodes, tests = grid(length,True), cases(length)
    if done==set(nodes) and measured==set(tests) and len(rows)==len(nodes) and len(fields)==len(tests):
        return
    chain = EvenChain(length, device)
    psi = chain.norm
    for j,g in enumerate(nodes):
        if g not in done:
            row, psi = chain.uniform(g, psi)
            rows.append(row)
            if j % 10 == 0:
                print(f"L={length}, uniform {j+1}/{len(nodes)}", flush=True)
                write(uniform_path, rows)
    write(uniform_path, sorted(rows, key=lambda r:float(r["g"])))
    previous = None
    for j, (g, name, amp) in enumerate(tests):
        if (g, name, amp) in measured:
            continue
        if g != previous:
            _, _, psi, _, _ = chain.solve(g, chain.norm)
            previous = g
        en,rho,_,_,res = chain.solve(g+amp*shape(length,name), psi)
        fields.append(dict(g0=g, wave=name, amp=amp, e=en/length, ground_res=res,
                         **{f"rho{i}":v for i,v in enumerate(rho.cpu().tolist())}))
        if j % 10 == 0:
            print(f"L={length}, nonuniform {j+1}/{len(tests)}", flush=True)
            write(ref_path, fields)
    write(ref_path, fields)


def measure_modes(length, device, folder):
    """Translation blocks allow larger rings for the linear range comparison."""
    path = folder / f"modes_L{length}.csv"
    rows = read(path) if path.exists() else []
    done = {(r["regime"], int(r["mode"])) for r in rows}
    expected = {(phase,j) for phase in backgrounds(length) for j in range(length//2+1)}
    if done==expected and len(rows)==len(expected):
        return
    basis = OrbitChain(length, device)
    for regime,g in backgrounds(length).items():
        if all((regime,j) in done for j in range(length//2+1)):
            continue
        diag = -g*basis.transverse
        bonds = basis.bonds(0)
        en, psi, res = ground(bonds, diag, basis.norm)
        total = dot(psi, basis.transverse*psi).item()
        del bonds
        for j in range(length//2+1):
            if (regime,j) in done:
                continue
            source = ((basis.transverse-total)*psi if j==0 else basis.mode_operator(j)*psi)/sqrt(length)
            tangent, err = projected_solve(basis.bonds(j), diag, en, source, psi if j==0 else None)
            chi = 2*dot(source, tangent).item()
            if chi <= 0:
                raise ArithmeticError("Nonpositive susceptibility")
            rows.append(dict(regime=regime,g0=g,mode=j,K=1/chi,r=total/length,
                             ground_res=res,response_res=err))
            write(path, rows)
        print(f"L={length}, all momentum modes at {regime}", flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu","cuda"),
                        default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--direct", nargs="*", type=int, default=SIZES)
    parser.add_argument("--modes", nargs="*", type=int, default=(16,18))
    parser.add_argument("--output", type=Path, default=OUT/"ed",
                        help="Directory for measured tables (existing nodes are reused)")
    args=parser.parse_args()
    torch.set_num_threads(1)
    folder = args.output
    folder.mkdir(parents=True, exist_ok=True)
    for length in args.direct:
        measure_direct(length, args.device, folder)
        if args.device=="cuda":
            torch.cuda.empty_cache()
    for length in args.modes:
        measure_modes(length, args.device, folder)
        if args.device=="cuda":
            torch.cuda.empty_cache()
