"""Periodic three-state quantum Potts chain, in the normalization of THEORY (5.2)."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


@dataclass
class Level:
    energy: float
    density: float
    residual: float
    vector: np.ndarray


class Sector:
    """Charge Q and momentum zero in the onsite X eigenbasis."""

    def __init__(self, size, charge):
        self.size = size
        self.powers = 3 ** np.arange(size)
        # Only the high L-1 trits are independent. The units trit fixes Q.
        high = np.arange(3**(size-1), dtype=np.int32)
        digit_sum = np.zeros_like(high)
        for p in self.powers[:-1]:
            digit_sum += (high // p % 3).astype(np.int32)
        configurations = 3*high + (charge-digit_sum) % 3
        rep = configurations.copy()
        shifted = configurations.copy()
        for _ in range(size-1):
            shifted = (shifted//3 + (shifted%3)*self.powers[-1]).astype(np.int32)
            np.minimum(rep, shifted, out=rep)
        self.reps, self.orbit_index, self.period = np.unique(
            rep, return_inverse=True, return_counts=True)
        self.orbit_index = self.orbit_index.ravel()
        self.digits = self.reps[:, None] // self.powers % 3
        self.transverse = 1.5*np.count_nonzero(self.digits == 0, axis=1) - size/2
        self.bonds = self.pair_sum(1)
        self.seed = np.random.default_rng(1703 + size + charge).normal(size=len(self.reps))

    def pair_sum(self, distance):
        """Sum_i Re(Z_i Z*_{i+d}) in the orthonormal translation-orbit basis."""
        length = self.size
        targets, weights = [], []
        for i in range(length):
            j = (i + distance) % length
            for step in [-1, 1]:
                di = (self.digits[:, i]+step) % 3 - self.digits[:, i]
                dj = (self.digits[:, j]-step) % 3 - self.digits[:, j]
                target = self.reps + di*self.powers[i] + dj*self.powers[j]
                index = self.orbit_index[target//3]
                targets.append(index)
                weights.append(0.5*np.sqrt(self.period/self.period[index]))
        columns = np.tile(np.arange(len(self.reps)), 2*length)
        return coo_matrix((np.concatenate(weights), (np.concatenate(targets), columns)),
                          shape=(len(self.reps), len(self.reps))).tocsr()

    def solve(self, g, count=1):
        h = -self.bonds
        h.setdiag(h.diagonal() - g*self.transverse)
        energy, vec = eigsh(h, k=count, which="SA", tol=3e-13, v0=self.seed)
        levels = []
        for e, psi in zip(energy, vec.T):
            residual = np.linalg.norm(h @ psi - e*psi)
            if residual > 1e-9:
                raise RuntimeError(f"Unconverged state at L={self.size}, g={g}: {residual}")
            levels.append(Level(e, self.transverse @ (psi*psi)/self.size, residual, psi))
        return levels


def dense_reference(size, g):
    """Independent color-basis assembly with no charge or momentum projection."""
    dim = 3**size
    colors = np.arange(dim)[:, None] // (3**np.arange(size)) % 3
    equal = np.count_nonzero(colors == np.roll(colors, 1, axis=1), axis=1)
    field = np.zeros((dim, dim))
    for i in range(size):
        for step in [-1, 1]:
            change = ((colors[:, i] + step) % 3 - colors[:, i])*3**i
            field[np.arange(dim), np.arange(dim)+change] += 0.5
    h = np.diag(size/2 - 1.5*equal) - g*field
    energies, states = np.linalg.eigh(h)
    return energies, states[:, 0] @ field @ states[:, 0]/size
