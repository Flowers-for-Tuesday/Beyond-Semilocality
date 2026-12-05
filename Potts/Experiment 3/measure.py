"""Critical uniform and first-momentum curvatures of the periodic Potts chain."""
from math import sqrt

from symmetry_ed import OrbitChain, dot, ground, projected_solve


def measure(length, device):
    basis = OrbitChain(length, device)
    diagonal = -basis.transverse  # g = 1
    bonds = basis.bonds(0)
    energy, psi, ground_res = ground(bonds, diagonal, basis.norm)
    total_density = dot(psi, basis.transverse * psi).item()

    source = (basis.transverse - total_density) * psi
    tangent, res0 = projected_solve(bonds, diagonal, energy, source, psi)
    chi0 = 2 * dot(source, tangent).item() / length
    del bonds, source, tangent

    source = basis.mode_operator(1) * psi / sqrt(length)
    tangent, res1 = projected_solve(basis.bonds(1), diagonal, energy, source)
    chi1 = 2 * dot(source, tangent).item()
    if not chi0 > chi1 > 0:
        raise ArithmeticError(f"Unexpected critical susceptibilities at L={length}")
    return dict(L=length, r=total_density / length, K0=1 / chi0, K1=1 / chi1,
                D1=chi0 - chi1, ground_res=ground_res, response_res0=res0, response_res1=res1)
