"""Independent backward matching and local crossing checks. Floating arithmetic."""

import json
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import ctx
from scipy.integrate import solve_ivp
from verify import verify


def bonds(n):
    f = np.longdouble
    P = np.arccos(f(-1))
    x = np.arange(n // 64, n + 1, dtype=f) / n
    lo = np.zeros_like(x)
    hi = lo + P
    for _ in range(72):
        w = (lo + hi) / 2
        low = w - np.sin(w) < P * x
        lo = np.where(low, w, lo)
        hi = np.where(low, hi, w)
    # Equivalent Legendre form for the integrated phase.
    phase = n * (w * x - (w * w / 2 + np.cos(w) - 1) / P)
    d = np.sqrt(np.log(f(2)) / n) * np.cos(phase)
    return np.r_[f(1), np.exp(-d), f(1)]


def match(a, p):
    z = np.exp(-np.clongdouble(1j) * p)
    E = 2 * np.cos(p)
    b, c = np.clongdouble(1), z
    for j in range(len(a) - 1, 0, -1):
        b, c = (E * b - a[j] * c) / a[j - 1], b
    tin = (c - z.conjugate() * b) / (z - z.conjugate())
    return 1 / abs(tin) ** 2


def local():
    # Compare crossing transfer T at finite R with Kummer's even solution.
    mp.mp.dps = 55
    errors = []
    for G, beta in ((0.41, 1.2), (0.63, 2), (0.19, 3)):
        for R in (2, 5, 11):

            def rhs(t, u, G=G, beta=beta):
                z = G * np.exp(1j * beta * t * t / 2)
                return z * u[1], np.conjugate(z) * u[0]

            val = solve_ivp(
                rhs,
                [-R, R],
                [1.0 + 0j, 0j],
                method="DOP853",
                rtol=1.0e-12,
                atol=1.0e-14,
            ).y[0, -1]
            x = mp.hyp1f1(-1j * G**2 / (2 * beta), 0.5, 1j * beta * R**2 / 2)
            errors.append(abs(val - float(2 * abs(x) ** 2 - 1)))
    assert max(errors) < 1e-10
    print("Nine Kummer vs ODE checks, error below 1e-10")


def controls(data):
    cases = [[], {}, data[::-1], data + data[:1]]
    for j in range(1, 5):
        for x in [True, 0, data[0][j] + 1]:
            bad = deepcopy(data)
            bad[0][j] = x
            cases.append(bad)
    for trial in cases:
        try:
            with redirect_stdout(StringIO()):
                verify(trial)
        except ValueError:
            continue
        raise AssertionError("bad data accepted")
    print("Rejected", len(cases), "invalid inputs")


if __name__ == "__main__":
    ctx.prec = 272
    data = json.loads(Path("values.json").read_text())
    P = np.arccos(np.longdouble(-1))
    for n, *nums in data:
        a = bonds(n)
        checks = []
        for den, val in zip((6, 4, 3, 2), nums, strict=True):
            left = match(a, P / den)
            right = match(a[::-1], P - P / den)
            assert abs(left - right) < 1e-11
            assert val < left * 10**10 < val + 1
            checks.append(round(float(left), 9))
        b = np.sqrt(np.log(np.longdouble(2)))
        diagnostic = 1 / np.cosh(b * np.cos(n * (2 / P - P / 2) + P / 4)) ** 2
        print("Backward", n, checks, "center prediction", round(float(diagnostic), 8))
    local()
    controls(data)
