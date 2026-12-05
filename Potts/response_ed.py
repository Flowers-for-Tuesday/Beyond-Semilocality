"""Real-space density and static response of the periodic three-state Potts chain."""
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, cg, eigsh


ROOT = Path(__file__).resolve().parent
GRID = np.round(np.arange(.44, 1.561, .04), 8)


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Chain:
    """Q=0, all momenta. Q stays conserved under nonuniform transverse fields."""
    def __init__(self, length):
        self.length = length
        powers = 3**np.arange(length)
        labels = np.arange(3**(length-1), dtype=np.int32)
        digits = np.empty((len(labels), length), dtype=np.int8)
        for i in range(1, length):
            digits[:, i] = labels // powers[i-1] % 3
        digits[:, 0] = (-digits[:, 1:].sum(axis=1)) % 3
        self.onsite = np.asarray(1.5*(digits == 0)-.5, order="F")
        indices = np.empty((len(labels), 2*length), dtype=np.int32)
        for i in range(length):
            j = (i+1) % length
            for col, direction in enumerate([-1, 1]):
                di = (digits[:, i]+direction)%3-digits[:, i]
                dj = (digits[:, j]-direction)%3-digits[:, j]
                indices[:, 2*i+col] = labels + di*(powers[i]//3) + dj*(powers[j]//3)
        offsets = np.arange(len(labels)+1, dtype=np.int32)*(2*length)
        self.bonds = csr_matrix((np.full(indices.size, -.5), indices.ravel(), offsets),
                                shape=(len(labels), len(labels)))

    def ground(self, fields, initial=None):
        diagonal = -(self.onsite @ np.broadcast_to(fields, (self.length,)))
        def multiply(x):
            return self.bonds @ x + diagonal*x
        h = LinearOperator(self.bonds.shape, matvec=multiply, dtype=float)
        if initial is None:
            initial = np.ones(len(diagonal))
        energies, states = eigsh(h, k=1, which="SA", v0=initial, tol=1e-14, ncv=14)
        psi = states[:, 0]
        energy = energies[0]
        residual = np.linalg.norm(h @ psi-energy*psi)
        if residual > 3e-11:
            raise ArithmeticError(f"Unconverged ground state: {residual:g}")
        return energy, self.onsite.T @ (psi*psi), psi, h, residual

    def uniform(self, field, initial=None):
        energy, density, psi, h, residual = self.ground(field, initial)
        rhs = (self.onsite[:, 0]-density[0])*psi
        def multiply(x):
            return h @ x - energy*x + psi*(psi @ x)
        projected = LinearOperator(h.shape, matvec=multiply, dtype=float)
        tangent, info = cg(projected, rhs, rtol=2e-12, atol=0)
        linear_res = np.linalg.norm(projected @ tangent-rhs)
        if info != 0 or linear_res > 1e-10:
            raise ArithmeticError(f"Unconverged response: {linear_res:g}")
        tangent -= psi*(psi @ tangent)
        chi = np.fft.rfft(2*(self.onsite.T @ (psi*tangent)))
        if max(abs(chi.imag)) > 2e-9 or min(chi.real) <= 0:
            raise ArithmeticError("Nonphysical uniform response")
        return dict(g=field, r=np.mean(density), e=energy/self.length,
                    ground_res=residual, response_res=linear_res,
                    **{f"K{j}": 1/x for j,x in enumerate(chi.real)}), psi


def build(length, grid=GRID):
    chain = Chain(length)
    rows, psi = [], None
    for g in grid:
        row, psi = chain.uniform(g, psi)
        rows.append(row)
    return rows


def database(length):
    path = ROOT/"uniform"/f"L{length}.csv"
    if not path.exists():
        from tempfile import NamedTemporaryFile
        rows = build(length)
        path.parent.mkdir(exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            temp_path = Path(tmp.name)
        save(temp_path, rows)
        temp_path.replace(path)
    with path.open(encoding="utf-8") as stream:
        return [{k: float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


if __name__ == "__main__":
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):
        for length in (8, 10, 12):
            print(f"Uniform L={length}", flush=True)
            database(length)
