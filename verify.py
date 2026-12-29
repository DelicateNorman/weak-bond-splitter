"""Ball enclosures of the finite modulated contacts. See proof.md."""

import json
from math import cos, pi, sin
from pathlib import Path

from flint import arb, ctx

SIZES = (256, 1024, 4096, 16384)
DEN = (6, 4, 3, 2)


def phase(j, n, P):
    if j == n:
        w = P
    else:
        x = j / n
        y = pi * x ** (1 / 3)
        for _ in range(10):
            y -= (y - sin(y) - pi * x) / (1 - cos(y))
        eps = arb("1e-10")
        z = arb(y)
        target = P * j / n
        if not (z - eps - (z - eps).sin() < target < z + eps - (z + eps).sin()):
            raise ValueError("root bracket")
        w = arb(z, eps.upper())
        for _ in range(3):
            mid = w.mid()
            D = 1 - w.cos()
            if not D > 0:
                raise ValueError("root derivative")
            w = mid - (mid - mid.sin() - target) / D
    return n * (w * w / 2 - w * w.sin() - w.cos() + 1) / P


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def row(n):
    P = arb.pi()
    scale = arb(2).log().sqrt() / arb(n).sqrt()
    pairs = []
    for j in range(n // 64, n + 1):
        u = (scale * phase(j, n, P).cos()).exp()
        pairs.append((u, 1 / u))
    results = []
    for den in DEN:
        c = (P / den).cos()
        mats = [(2 * c * u, -u, v, arb(0)) for u, v in pairs]
        while len(mats) > 1:
            mats = [
                multiply(mats[i + 1], mats[i]) for i in range(0, len(mats) - 1, 2)
            ] + ([mats[-1]] if len(mats) % 2 else [])
        x, y, z, w = mats[0]
        if not (x * w - y * z).contains(1):
            raise ValueError("determinant")
        results.append(4 / ((x + w) ** 2 + ((x - w) * c + y - z) ** 2 / (1 - c * c)))
    return results


def verify(data):
    if type(data) is not list or len(data) != len(SIZES):
        raise ValueError("input")
    for n, record in zip(SIZES, data):
        if (
            type(record) is not list
            or len(record) != len(DEN) + 1
            or type(record[0]) is not int
            or n != record[0]
        ):
            raise ValueError("size")
        for a in record[1:]:
            if type(a) is not int or not 0 < a < 10**10:
                raise ValueError("endpoint")
        vals = row(n)
        for a, x in zip(record[1:], vals):
            if not (arb(a) / 10**10 < x < arb(a + 1) / 10**10):
                raise ValueError("incorrect bracket")
        print(n, *(x.str(13) for x in vals), flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    verify(json.loads(Path("values.json").read_text()))
