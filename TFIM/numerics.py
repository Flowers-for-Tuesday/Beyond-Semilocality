"""Periodic finite-chain TFIM, J=1, even JW sector, positive transverse fields."""
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import least_squares, minimize


def uniform(field, size):
    k = 2 * np.pi * (np.arange(size) + 0.5) / size
    a = np.asarray(field)[..., None] - np.cos(k)
    b = np.sin(k)
    d = np.hypot(a, b)
    return -d.mean(axis=-1), (a / d).mean(axis=-1), (b**2 / d**3).mean(axis=-1)


def stiffness(field, size):
    """Eq. (2.17) on the same antiperiodic fermion mesh as the exact solver."""
    k = 2 * np.pi * (np.arange(size) + 0.5) / size
    a, b = field - np.cos(k), np.sin(k)
    d = np.hypot(a, b)
    shift = (np.arange(size // 2 + 1)[:, None] + np.arange(size)) % size
    coherence = 1 - ((a / d) * (a / d)[shift] - (b / d) * (b / d)[shift])
    half = 1 / (coherence / (d + d[shift])).mean(axis=1)
    return half[np.minimum(np.arange(size), size - np.arange(size))]


def exact(field):
    """E=-sum(singular values). Hellmann–Feynman gives diag(U V^T)."""
    matrix = np.diag(field) - np.diag(np.ones(len(field) - 1), 1)
    matrix[-1, 0] = 1.0
    u, singular, vh = np.linalg.svd(matrix, full_matrices=False)
    return -singular.sum(), np.sum(u * vh.T, axis=1)


def shape(name, size):
    x = np.arange(size) / size
    t = 2 * np.pi * x
    if name == "cosine":
        v = np.cos(t)
    elif name == "mixed":
        v = np.cos(t + 0.3) + 0.65 * np.cos(3*t - 0.4) + 0.4 * np.sin(5*t)
    elif name == "packet":
        v = np.exp(-2 * np.sin(np.pi * (x - 0.35))**2 / (2*np.pi*0.065)**2)
    elif name == "step":
        v = np.where(x < 0.5, 1.0, -1.0)
    else:
        raise ValueError(name)
    v -= v.mean()
    return v / np.max(np.abs(v))


def truncate(delta, radius):
    coefficients = np.fft.ifft(delta, axis=-1).real
    i = np.arange(delta.shape[-1])
    coefficients[..., np.minimum(i, len(i)-i) > radius] = 0
    kept = np.fft.fft(coefficients, axis=-1).real
    return kept - kept[..., :1]


class Database:
    def __init__(self, size, backgrounds, refinement=1):
        self.size = size
        # Insert all control backgrounds as exact nodes. Merge roundoff duplicates.
        fields = np.unique(np.round(np.r_[np.linspace(0.02, 2.4, 1190*refinement+1),
                                           backgrounds], 13))
        energy, density, chi0 = uniform(fields, size)
        self.inverse = CubicHermiteSpline(density, fields, 1/chi0, extrapolate=False)
        self.primitive = self.inverse.antiderivative()
        self.offset = energy[0] + fields[0]*density[0] - self.primitive(density[0])
        self.bounds = (density[0], density[-1])
        self.density_nodes = density
        kernel = np.array([stiffness(g, size) for g in fields])
        self.delta = kernel - kernel[:, :1]
        self.splines = {"NRC": CubicSpline(density, self.delta, extrapolate=False)}

    def spline(self, method):
        if method not in self.splines:
            radius = int(method.removeprefix("R="))
            self.splines[method] = CubicSpline(self.density_nodes, truncate(self.delta, radius),
                                               extrapolate=False)
        return self.splines[method]

    def evaluate(self, rho, field, method):
        n = self.size
        energy = np.sum(self.primitive(rho) + self.offset - field*rho)
        grad = self.inverse(rho) - field
        if method == "LDA":
            return energy, grad
        if method == "GGA":
            u = rho**2
            diff = u - np.roll(u, -1)
            return energy + 0.35*(diff @ diff), grad + 1.4*rho*(diff - np.roll(diff, 1))
        r = np.sqrt(np.mean(rho**2))
        spline = self.spline(method)
        delta, deriv = spline(r), spline(r, 1)
        z = np.fft.fft(rho**2/r**2 - 1)
        power = np.abs(z)**2
        s = delta @ power
        grad += rho*np.fft.ifft(delta*z).real/2
        grad += rho*(r*(deriv @ power) - 2*s)/(8*n*n)
        return energy + r*r*s/(8*n), grad

    def solve(self, field, method, initial=None):
        rho_lda = uniform(field, self.size)[1]
        if method == "LDA":
            return rho_lda, uniform(field, self.size)[0].sum(), 0.0, 0
        initial = rho_lda if initial is None else initial
        result = minimize(self.evaluate, initial, args=(field, method), jac=True,
                          bounds=[self.bounds]*self.size, method="L-BFGS-B",
                          options={"ftol": 1e-15, "gtol": 2e-13, "maxiter": 500})
        rho = result.x
        # Energy differences lose precision near stationarity. Polish the Euler
        # equation with the homogeneous inverse Hessian and a residual line search.
        r = np.sqrt(np.mean(rho**2))
        base = self.inverse(r, 1)
        if method == "GGA":
            kernel = base + 11.2*r*r*np.sin(np.pi*np.arange(self.size)/self.size)**2
        else:
            kernel = base + self.spline(method)(r)
        for iteration in range(100):
            energy, grad = self.evaluate(rho, field, method)
            residual = np.max(np.abs(grad))
            if residual < 3e-13:
                return rho, energy, residual, result.nit + iteration
            step = np.fft.ifft(np.fft.fft(grad)/kernel).real
            for power in range(16):
                trial = rho - step/2**power
                if np.min(trial) <= self.bounds[0] or np.max(trial) >= self.bounds[1]:
                    continue
                if np.max(np.abs(self.evaluate(trial, field, method)[1])) < residual:
                    rho = trial
                    break
            else:
                break
        # Strong modulations can make the uniform preconditioner inaccurate.
        # Finish from the minimizer with a bounded local Euler-equation solve.
        polished = least_squares(lambda x: self.evaluate(x, field, method)[1], rho,
                                 bounds=self.bounds, gtol=1e-14, xtol=1e-14, ftol=1e-14)
        energy, grad = self.evaluate(polished.x, field, method)
        residual = np.max(np.abs(grad))
        if residual < 3e-13 and np.all(polished.active_mask == 0):
            return polished.x, energy, residual, result.nit + iteration + polished.nfev
        raise RuntimeError(f"{method}, field [{min(field):g},{max(field):g}], residual {residual:g}")


def rms(x):
    return np.sqrt(np.mean(x*x))


def measure(db, g0, v, amplitude, methods, profiles=None):
    field = g0 + amplitude*v
    baseline = uniform(g0, db.size)[1]
    reference_energy, reference = exact(field)
    if profiles is not None:
        profiles.update(field=field, exact=reference)
    induced = rms(reference-baseline)
    rows = []
    for method in methods:
        if method == "quadratic":
            rho = baseline + np.fft.ifft(np.fft.fft(amplitude*v)/stiffness(g0, db.size)).real
            energy = db.size*uniform(g0, db.size)[0] - np.sum(amplitude*v*(baseline+rho)/2)
            residual, iterations = 0.0, 0
        else:
            rho, energy, residual, iterations = db.solve(field, method)
        err = rms(rho-reference)
        if profiles is not None:
            profiles[method] = rho
        rows.append(dict(method=method, abs_rms=err, relative=err/induced, induced_rms=induced,
                         energy_error_per_site=(energy-reference_energy)/db.size,
                         max_error=np.max(np.abs(rho-reference)), residual=residual,
                         iterations=iterations))
    return rows


def save(script, filename, rows):
    path = Path(script).resolve().parent / filename
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
