"""Reproduce the numerical checks in Secs. A–C and the finite-range tests of Sec. II.B. Run with Python, NumPy and SciPy."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"

import csv
from pathlib import Path
from math import pi, log, gamma, sin
import numpy as np
from scipy.fft import dct
from scipy.integrate import quad
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, cg, eigsh


def integrand(k, q, g):
    a = g - 1 + 2*np.sin(k/2)**2
    b = np.sin(k)
    c = g - 1 + 2*np.sin((k+q)/2)**2
    d = np.sin(k+q)
    u, v = np.hypot(a, b), np.hypot(c, d)
    return (1 - (a*c - b*d)/(u*v))/(u+v)


def susceptibility(g, q):
    # Resolve the small gap on both sides of k=0, including k=-q.
    m = abs(g-1)
    if m == 0:
        assert 0 < q <= pi
        return quad(lambda k: integrand(k, q, g), -pi, pi, points=[-q, 0],
                    epsabs=1e-11, epsrel=1e-11)[0]/(2*pi)
    def transformed(t):
        k = m*np.sinh(t)
        return integrand(k, q, g)*m*np.cosh(t)
    end = np.arcsinh(pi/m)
    return quad(transformed, -end, end, points=[-np.arcsinh(q/m), 0],
                epsabs=1e-11, epsrel=1e-11)[0]/(2*pi)


def critical_ising(q):
    a = q/4
    return pi/(-np.log(np.tan(a/2))/np.cos(a)
               + np.arcsinh(np.tan(a))/np.sin(a) - 2)


def crossover():
    for s in (1, 4):
        target = pi/2 * quad(lambda x: np.log1p(x*(1-x)*s*s), 0, 1)[0]
        print("Ising s, limit", s, target)
        for m in (1e-2, 1e-4, 1e-6):
            for g in (1-m, 1+m):
                c0, cq = susceptibility(g, 0), susceptibility(g, m*s)
                print("m, side, pi^2 dchi, log^2 dK", m, np.sign(g-1),
                      pi**2*(c0-cq), log(1/m)**2*(1/cq-1/c0))


def fourier_tests():
    for q in (0.03, 0.25, 1, 2.5):
        assert abs(critical_ising(q)*susceptibility(1, q)-1) < 1e-10
    for n in (2**18, 2**20, 2**22):
        q = (np.arange(n)+0.5)*pi/n
        ell = np.array([16, 64, 256, 1024, 4096])
        k = critical_ising(q)
        t = dct(k, type=2)/(2*n)
        # The constant term is fixed by K_R(0)=0.
        for radius in (1, 2, 4, 8):
            j = np.arange(1, radius+1)
            rhs = t[0]-t[j]
            b = np.linalg.solve(2*np.ones((radius, radius))+np.eye(radius), rhs)
            rms = np.sqrt(np.mean(k*k)-2*b@rhs)
            print("N, R, minimum rms, first omitted coefficient", n, radius, rms, t[radius+1])
        print("N, ell, Ising tail ratio", n, ell, -2*t[ell]*ell*np.log(ell)**2/pi)
        # A periodic representative of the Potts singularity, not Potts ED.
        p = dct((2*np.sin(q/2))**0.4, type=2)/(2*n)
        cp = gamma(1.4)*sin(pi/5)/pi
        print("N, ell, power-law tail ratio", n, ell, -p[ell]*ell**1.4/cp)


def potts_matrices(L):
    # X eigenbasis. Store the first L-1 ternary digits in the zero-charge sector.
    dim = 3**(L-1)
    idx = np.arange(dim)
    weights = np.r_[3**np.arange(L-1), 0]
    digits = (idx[:, None]//weights[:-1]) % 3
    digits = np.column_stack((digits, -digits.sum(axis=1) % 3))
    obs = np.where(digits == 0, 1., -.5)
    targets = []
    for i in range(L):
        j = (i+1) % L
        for sign in (-1, 1):
            dst = idx.copy()
            for site, delta in ((i, sign), (j, -sign)):
                x = digits[:, site]
                dst += weights[site]*((x+delta) % 3 - x)
            targets.append(dst)
    h = coo_matrix((np.full(2*L*dim, -.5),
                    (np.concatenate(targets), np.tile(idx, 2*L))), shape=(dim, dim))
    return h.tocsr(), obs


def potts_test(L):
    exchange, obs = potts_matrices(L)
    dim = len(obs)
    for x in (-1, 0, 1):
        g = 1+x/L**1.2
        h = exchange - diags(g*obs.sum(axis=1))
        ev, vec = eigsh(h, k=1, which="SA", v0=np.ones(dim), tol=1e-13)
        e, psi = ev[0], vec[:, 0]
        assert np.linalg.norm(h@psi-e*psi) < 1e-10
        def mv(v):
            return h@v-e*v+psi*(psi@v)
        op = LinearOperator((dim, dim), matvec=mv, dtype=float)
        def response(src):
            u = src*psi
            u -= psi*(psi@u)
            if np.linalg.norm(u) < 1e-12:
                return 0.
            y, info = cg(op, u, rtol=1e-12, atol=0.)
            assert info == 0 and np.linalg.norm(mv(y)-u) < 1e-10
            return u@y
        k = []
        for j in range(L//2+1):
            oq = obs @ np.exp(-2j*pi*j*np.arange(L)/L)
            k.append(L/(2*(response(oq.real)+response(oq.imag))))
        print("Potts L, x, L^0.4 K0, K1/K0", L, x, L**.4*k[0], k[1]/k[0])
        if x == 0:
            coeff = np.fft.irfft(k, n=L)
            print("L, e, r, K0, K(distance 3)", L, e/L, (psi**2)@obs[:, 0], k[0], coeff[3])
            print("Potts off-diagonal entries", coeff[1:L//2+1])


def mixed_profile(t):
    v = np.cos(t+.25)+.62*np.sin(3*t-.4)
    v -= v.mean()
    return v/abs(v).max()


def solve_ising(step, L=64):
    """Independent check of the finite-field variational equation in Sec. B."""
    from scipy.interpolate import CubicHermiteSpline, CubicSpline
    from scipy.optimize import minimize, root

    q = 2*pi*np.arange(L)/L
    k = q+pi/L
    fields = 1+step*np.arange(-round(.01/step), round(.01/step)+1)
    a = fields[:, None]-np.cos(k)
    nodes = (a/np.hypot(a, np.sin(k))).mean(axis=1)
    stiffness = np.array([1/integrand(k, q[:, None], g).mean(axis=1) for g in fields])
    inverse = CubicHermiteSpline(nodes, fields, stiffness[:, 0], extrapolate=False)
    energy = inverse.antiderivative()
    correction = CubicSpline(nodes, stiffness-stiffness[:, :1], extrapolate=False)
    field = 1+.0005*mixed_profile(q)
    a = field[:, None]-np.cos(k)
    lda = (a/np.hypot(a, np.sin(k))).mean(axis=1)

    def evaluate(rho):
        u = np.fft.fft(rho**2)
        ref = np.sqrt(np.mean(rho**2))
        w = correction(ref)/(4*ref**2)
        dw = correction(ref, 1)/(4*ref**2)-2*w/ref
        p = np.fft.ifft(w*u).real
        feedback = dw@abs(u)**2/(2*L)
        grad = inverse(rho)-field+2*rho*p+rho*feedback/(L*ref)
        value = np.sum(energy(rho)-field*rho)+w@abs(u)**2/(2*L)
        return value, grad

    result = minimize(evaluate, lda, jac=True, method="L-BFGS-B",
                      bounds=[(nodes[0], nodes[-1])]*L,
                      options={"gtol": 1e-10, "ftol": 1e-15})
    solution = root(lambda z: evaluate(z)[1], result.x, tol=1e-11)
    res = max(abs(evaluate(solution.x)[1]))
    assert res < 1e-12 and np.all((nodes[0] < solution.x) & (solution.x < nodes[-1]))
    m = np.diag(field)-np.eye(L, k=1)
    m[-1, 0] = 1
    u, _, vt = np.linalg.svd(m)
    exact = np.diag(u@vt)
    err = np.linalg.norm(exact-solution.x)
    rel = err/np.linalg.norm(exact-nodes[len(nodes)//2])
    print("Sec. B step, residual, absolute error, relative error", step, res, err/np.sqrt(L), rel)
    return rel


def second_order(L=256, g=1.):
    t = 2*pi*np.arange(L)/L
    v = mixed_profile(t)
    m = g*np.eye(L)-np.eye(L, k=1)
    m[-1, 0] = 1
    u, d, vt = np.linalg.svd(m)
    p0inv = (vt.T/d)@vt
    u0 = u@vt
    def sylvester(rhs):
        return vt.T@((vt@rhs@vt.T)/(d[:, None]+d[None, :]))@vt
    field = np.diag(v)
    p1 = sylvester(m.T@field+field@m)
    p2 = sylvester(field@field-p1@p1)
    u1 = (field-u0@p1)@p0inv
    u2 = -(u1@p1+u0@p2)@p0inv
    b = np.diag(u2)
    k = t+pi/L
    def chi(bg):
        return np.array([integrand(k, q, bg).mean() for q in t])
    def apply(symbol, f):
        return np.fft.ifft(symbol*np.fft.fft(f)).real
    c = chi(g)
    a = apply(c, v)
    assert np.max(abs(a-np.diag(u1))) < 1e-10
    r = np.trace(u0)/L
    delta = 1/c-1/c[0]
    rms = lambda z: np.sqrt(np.mean(z*z))
    print("TFIM L, R2, R2perp, mean b", L, rms(b), rms(b-b.mean()), b.mean())
    for h in (1e-5, 5e-6):
        dc = (chi(g+h)-chi(g-h))/(2*h)
        dk = -dc[0]/c[0]**3
        source = .5*dk*a*a+(.5*apply(delta, a*a)+a*apply(delta, a))/r
        bmean = np.mean(v*apply(dc, v))/2
        approx = bmean-apply(c, source-source.mean())
        print("step, projected mean, C2", h, bmean, rms(approx-b))
        assert abs(bmean-b.mean()) < 1e-5


def residuals():
    root = Path(__file__).resolve().parents[4]/"Numerical Experiments"
    for j in (1, 2, 3):
        path = root/f"Experiment {j}"/"errors.csv"
        if not path.is_file():
            print("Optional experiment log unavailable:", path)
            continue
        with path.open(encoding="utf-8-sig") as f:
            residual = [float(r["euler_residual"]) for r in csv.DictReader(f)
                        if r["method"] == "NRC"]
        print("experiment, count, max residual", j, len(residual), max(residual))


if __name__ == "__main__":
    for L in (6, 8, 10):
        potts_test(L)
    crossover()
    fourier_tests()
    residuals()
    for step in (0.00025, 0.000125):
        solve_ising(step)
    second_order()
