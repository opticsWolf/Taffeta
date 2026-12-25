"""Reference numbers for `tests/saturation.rs`, by other means than the crate's.

Run with any Python that has NumPy and SciPy:

    python crates/taffeta-gain/docs/saturation_reference.py

1. A flat beam that crosses a slab several times with a loss between the passes.
   The slab is one number, its stored fluence, and every pass is the textbook
   Frantz-Nodvik step.
2. The same with a Gaussian beam, one recursion per radius, integrated over the
   disc by quadrature.
3. A slab with host loss, from the differential equation of the pulse fluence.
4. The amplifier of NASA Contractor Report 178144 (L. M. Laughman, B. Capuano,
   R. J. Wayne, "NASA Lidar System Support and MOPA Technology Demonstration",
   1986, NTRS 19860020664).
"""

import numpy as np
from scipy.integrate import quad, solve_ivp


def step(j_in, stored, j_sat):
    """One pass: the fluence behind the slab and what is left in it."""
    gain = np.exp(stored / j_sat)
    j_out = j_sat * np.log(1.0 + gain * (np.exp(j_in / j_sat) - 1.0))
    return j_out, stored - (j_out - j_in)


def multipass(j_in, stored, j_sat, passes, between):
    out = []
    for number in range(passes):
        if number:
            j_in = j_in * between
        j_in, stored = step(j_in, stored, j_sat)
        out.append(j_in)
    return out, stored


def main():
    print("flat multipass: J_sat 0.02, stored 0.03, J_in 0.001 J/mm2, 0.95 between")
    out, left = multipass(0.001, 0.03, 0.02, 5, 0.95)
    for number, value in enumerate(out, 1):
        print(f"  pass {number}: {value:.15e}")
    print(f"  stored: {left:.15e}")

    print("Gaussian multipass: w 2 mm, 0.02 J, 3 passes")
    w, energy = 2.0, 0.02
    peak = 2.0 * energy / (np.pi * w * w)
    for number in range(3):

        def ring(r, n=number):
            fluence = peak * np.exp(-2.0 * (r / w) ** 2)
            return 2.0 * np.pi * r * multipass(fluence, 0.03, 0.02, 3, 0.95)[0][n]

        total = quad(ring, 0.0, 12.0, epsabs=0.0, epsrel=1e-12, limit=400)[0]
        print(f"  pass {number + 1}: {total:.12e}")

    print("host loss: g 0.05/mm, alpha 0.01/mm, J_sat 0.02, 40 mm")
    for j_in in (0.001, 0.01, 0.06):
        solved = solve_ivp(
            lambda _z, j: 0.05 * 0.02 * (1.0 - np.exp(-j / 0.02)) - 0.01 * j,
            (0.0, 40.0),
            [j_in],
            method="DOP853",
            rtol=1e-13,
            atol=1e-18,
        )
        print(f"  J_in {j_in}: {solved.y[0, -1]:.13e}")

    print("NASA CR-178144, mJ: E_s 500 mJ/cm2, g0 0.03 /cm, l 48 cm")

    def report(e_in, area, log_gain):
        return 500.0 * area * np.log(1.0 + np.exp(log_gain) * (np.exp(e_in / (500.0 * area)) - 1.0))

    for e_in in (20.0, 30.0, 40.0, 50.0):
        print(f"  first pass, {e_in} in: {report(e_in, 0.52, 1.44):.2f}")
    for e_in in (76.0, 108.0, 138.0, 166.0):
        out = report(e_in, 1.33, 2.88)
        print(f"  second and third, {e_in} in: {out:.2f}, net {out - e_in:.2f}")

    # The report's Gaussian row: 42 mJ, w 0.286 cm, cut off at 2w, 3 % absorbed.
    w = 0.286
    peak = 2.0 * 42.0 / (np.pi * w * w)
    for before, after in ((1.0, 1.0), (0.97, 1.0), (1.0, 0.97)):

        def ring(r, b=before):
            u = b * peak * np.exp(-2.0 * (r / w) ** 2) / 500.0
            return 2.0 * np.pi * r * 500.0 * np.log(1.0 + np.exp(1.44) * (np.exp(u) - 1.0))

        total = after * quad(ring, 0.0, 2.0 * w, epsrel=1e-12)[0]
        print(f"  Gaussian first pass, {before} before and {after} after: {total:.2f}")


if __name__ == "__main__":
    main()
