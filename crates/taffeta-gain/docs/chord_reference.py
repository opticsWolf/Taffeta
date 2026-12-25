"""The chord integrals `tests/small_signal.rs` is pinned to.

    python crates/taffeta-gain/docs/chord_reference.py

Needs numpy and scipy. Integrates `beta(r)` along skew chords with SciPy's
QUADPACK, split at the closest approach to the axis and at the pump's rim, and
checks the chords through the axis against the incomplete gamma function:

    int_0^L exp(-(s/w)^p) ds = (w/p) * gamma(1/p) * P(1/p, (L/w)^p).

Each printed row is: start x, y, z, end x, y, z, radius w, order p, absorption
of the pump (0 for none; its light runs along +z from z = 0), integral.
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import gamma, gammainc


def chord(start, end, w, p, alpha):
    start, end = np.array(start), np.array(end)
    length = np.linalg.norm(end - start)
    t = (end - start) / length

    def beta(s):
        x, y, z = start + s * t
        return np.exp(-((np.hypot(x, y) / w) ** p) - alpha * z)

    q, h = t[0] ** 2 + t[1] ** 2, start[0] * t[0] + start[1] * t[1]
    cuts = [0.0, length]
    if q > 0:
        cuts.append(-h / q)
        d = h * h - q * (start[0] ** 2 + start[1] ** 2 - w * w)
        if d > 0:
            cuts += [(-h - np.sqrt(d)) / q, (-h + np.sqrt(d)) / q]
    cuts = sorted({float(c) for c in cuts if 0 <= c <= length})
    parts = [quad(beta, a, b, epsabs=0, epsrel=1e-13, limit=500)[0] for a, b in zip(cuts, cuts[1:])]
    return float(np.sum(parts))


CHORDS = [
    ((0.3, -0.2, 0.0), (0.8, 1.1, 40.0)),
    ((-3.0, 0.4, 2.0), (2.5, -0.1, 25.0)),
    ((0.0, 0.0, 0.0), (0.05, 0.0, 60.0)),
    ((-6.0, 0.5, 10.0), (6.0, 0.7, 10.5)),
    ((1.5, 1.5, 30.0), (1.0, 2.5, 0.0)),
]
for w, p, alpha in [(1.2, 2.0, 0.0), (1.2, 2.0, 0.07), (1.5, 5.0, 0.0), (1.5, 5.0, 0.07), (2.0, 20.0, 0.03)]:
    for a, b in CHORDS:
        values = [*a, *b, w, p, alpha, chord(a, b, w, p, alpha)]
        print("    [" + ", ".join(repr(float(v)) for v in values) + "],")

# Through the axis: QUADPACK against the incomplete gamma function.
for w, p, r in [(1.5, 5.0, 4.0), (2.0, 20.0, 5.0), (0.7, 3.0, 1.0)]:
    closed = w / p * gamma(1 / p) * gammainc(1 / p, (r / w) ** p)
    numeric = chord((0, 0, 0), (r, 0, 0), w, p, 0.0)
    assert abs(closed - numeric) < 1e-13 * closed, (closed, numeric)
    print(f"// axis: w {w}, p {p}, to {r}: {closed!r}")
