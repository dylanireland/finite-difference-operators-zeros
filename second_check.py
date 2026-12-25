#!/usr/bin/env python3
"""Second check for the paper "Zeros of finite differences with imaginary step". It shares no code with verify.py.

Python 3.8 or later, no packages, some seconds. This program computes zeros of complex polynomials in floating point.
"""
import cmath
import math
import random

rng = random.Random(1926)


def from_zeros(zs):
    p = [1 + 0j]                                       # highest coefficient first
    for z in zs:
        p = [a - z * b for a, b in zip(p + [0j], [0j] + p)]
    return p


def value(p, z):
    r = 0j
    for a in p:
        r = r * z + a
    return r


def difference(p, h, T):
    """(e^{iT} p(z+ih) - e^{-iT} p(z-ih))/(2i), by shifting the polynomial with Horner's scheme"""
    def shifted(c):
        q = list(p)
        for stop in range(len(q), 1, -1):
            for i in range(1, stop):
                q[i] += c * q[i - 1]
        return q
    e = cmath.exp(1j * T)
    out = [(e * a - b / e) / 2j for a, b in zip(shifted(1j * h), shifted(-1j * h))]
    if T == 0:
        out = out[1:]
    return out


def zeros(p):
    """simultaneous iteration of Aberth"""
    n = len(p) - 1
    p = [a / p[0] for a in p]
    dp = [a * (n - i) for i, a in enumerate(p[:-1])]
    centre = -p[1] / n
    radius = max((abs(value(p, centre)) ** (1 / n), 0.5))
    z = [centre + radius * cmath.exp(2j * math.pi * (k + 0.37) / n) for k in range(n)]
    for _ in range(500):
        largest = 0
        for i in range(n):
            f = value(p, z[i])
            if f == 0:
                continue
            w = value(dp, z[i]) / f - sum(1 / (z[i] - z[j]) for j in range(n) if j != i)
            z[i] -= 1 / w
            largest = max(largest, abs(1 / w))
        if largest < 1e-14 * (1 + radius):
            break
    return z


def need(condition, what):
    if not condition:
        raise SystemExit("ERROR in " + what)


# the smallest strip becomes smaller
gap = 9
for _ in range(2500):
    n = rng.randint(2, 7)
    zs = [complex(rng.uniform(-3, 3), rng.choice([-1, 2, rng.uniform(-1, 2)])) for _ in range(n)]
    a, b = min(z.imag for z in zs), max(z.imag for z in zs)
    if b - a < 0.05:
        continue
    h, T = rng.choice([-1, 1]) * rng.uniform(0.2, 3), rng.choice([0, rng.uniform(0.1, 3.1)])
    ws = zeros(difference(from_zeros(zs), h, T))
    gap = min(gap, b - max(w.imag for w in ws), min(w.imag for w in ws) - a)
need(gap > 0, "the theorem on strips")
print("strips: all zeros of Dp inside the open strip, smallest distance from its border %.1e" % gap)

# but by an amount that can be as small as we like
for T in (0, 0.7, 2.2):
    row = []
    for R in (10, 100, 1000):
        ws = zeros(difference(from_zeros([0, 0, 1j + R, 1j + R]), 1.0, T))
        row.append((min(w.imag for w in ws), 1 - max(w.imag for w in ws)))
    need(all(x > 0 and y > 0 for x, y in row) and max(row[2]) < 0.02 and max(row[2]) < max(row[0]), "the example for strips")
print("strips: p = z^2(z-i-R)^2, h = 1: the new strip tends to the old one for large R")

# simple zeros for strips of width at most h
closest = 9
for _ in range(2500):
    n = rng.randint(2, 7)
    zs = [complex(rng.uniform(-1, 1) * rng.choice([0, 1]), rng.choice([0, 1, rng.random()])) for _ in range(n)]
    ws = zeros(difference(from_zeros(zs), 1.0, rng.choice([0, rng.uniform(0.05, 3.1)])))
    for i in range(len(ws)):
        for j in range(i):
            closest = min(closest, abs(ws[i] - ws[j]))
need(closest > 0.05, "the theorem on simple zeros")
print("simple zeros: strip of width h = 1, smallest distance of two zeros of Dp %.3f" % closest)

# a multiple zero for a width that tends to h
widths = []
for k in (2, 4, 8, 16, 64, 1024):
    def side(al):
        b = math.sqrt(1 + (1 - al * al) / k)
        return math.log((1 + al) / (1 - al)) - math.log((b + 1) / (b - 1)) / k
    low, high = 1e-9, 1 - 1e-9
    need(side(low) < 0 < side(high), "the equation for alpha")
    for _ in range(100):
        middle = (low + high) / 2
        low, high = (middle, high) if side(middle) < 0 else (low, middle)
    b = math.sqrt(1 + (1 - low * low) / k)
    widths.append(b + low)
    if k <= 8:
        q = difference(from_zeros([1j * b] + [-1j * low] * k), 1.0, 0)
        need(abs(q[-1]) < 1e-9 and abs(q[-2]) < 1e-9 and abs(q[-3]) > 1, "the multiple zero")
need(all(x > y > 1 for x, y in zip(widths, widths[1:])) and abs(widths[0] - math.sqrt(3)) < 1e-9 and widths[-1] < 1.006, "the widths")
print("a multiple zero of Dp for T = 0, h = 1 and strips of width", ", ".join("%.4f" % w for w in widths))

# the lemmas for 1 + x + ... + x^n
for _ in range(600):
    n = rng.randint(2, 11)
    a, b = rng.uniform(-1, 1), rng.uniform(-1, 1)
    r = [a - b * (-1) ** (n - i) + 0j for i in range(n + 1)]
    zs = zeros(r)
    for z in zs:
        need(abs(z.imag) < 1e-6 or abs(abs(z) - 1) < 1e-6, "the lemma on the unit circle")
    h = rng.uniform(1.05, 4)
    ws = sorted(zeros(difference(r, h, 0)), key=lambda w: w.real)
    need(all(abs(w.imag) < 1e-6 * (1 + abs(w)) for w in ws), "the lemma on real zeros")
    need(all(y.real - x.real > 1e-4 for x, y in zip(ws, ws[1:])), "the lemma on real zeros")
print("the two lemmas for 1 + x + ... + x^n: 600 random cases")

print("CONFIRMED")
