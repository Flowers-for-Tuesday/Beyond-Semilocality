"""Fields and nested homogeneous grids for the Potts comparison."""
import numpy as np

from density_functional import wave


SIZES = (8, 10, 12, 14)
DIRECT = (.60, .92, 1., 1.08, 1.40)
WAVES = ("mode1", "mode3", "mixed", "packet", "step")
AMPLITUDES = (.001, .005, .02, .06)
WEAK = (.00025, .0005, .001)
RADII = (1, 2, 3, 4)


def backgrounds(length):
    offset = 1.25 * length ** (-6/5)
    return dict(ordered=.60, crossover_lo=round(1-offset, 10), critical=1.,
                crossover_hi=round(1+offset, 10), disordered=1.40)


def grid(length, refined):
    spacing = .0025 if refined else .005
    nodes = set(np.round(np.arange(.44, 1.561, spacing), 10))
    local_step = .000625 if refined else .00125
    for g in (*DIRECT, *backgrounds(length).values()):
        offsets = {0., .01, .02, local_step/2, local_step/4}
        offsets.update(np.arange(1,round(.01/local_step)+1)*local_step)
        for dx in offsets:
            nodes.update((round(g-dx, 10), round(g+dx, 10)))
    return sorted(nodes)


def shape(length, name):
    if name in ("mode1", "mode3", "mixed"):
        return wave(length, name)
    x = np.arange(length)/length
    if name == "packet":
        v = np.exp(-2*np.sin(np.pi*(x-.35))**2 / (2*np.pi*.10)**2)
    elif name == "step":
        v = np.where(x < .5, 1., -1.)
    else:
        raise ValueError(name)
    v -= v.mean()
    return v / np.max(np.abs(v))


def cases(length):
    direct = {(g, w, a) for g in DIRECT for w in WAVES for a in AMPLITUDES}
    mechanism = {(g, "mixed", a) for g in backgrounds(length).values() for a in WEAK}
    # Independent two-sided response checks, including a second step size.
    difference = {(g, "mode1", a) for g in backgrounds(length).values()
                  for a in (-.0005, -.00025, .00025, .0005)}
    return sorted(direct | mechanism | difference)
