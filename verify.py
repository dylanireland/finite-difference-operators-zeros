#!/usr/bin/env python3
"""Checks for the paper "Zeros of finite differences with imaginary step". Python 3.8 or later, no packages, some seconds.

All computations use fractions. The operator is D p(z) = (e^{iT} p(z+ih) - e^{-iT} p(z-ih))/(2i). On a power it is
    D z^n = sum over k of binomial(n,k) h^k sin(T + k pi/2) z^(n-k).
The angle T is given by m = tan(T/2), so cos T = (1-m^2)/(1+m^2) and sin T = 2m/(1+m^2) are fractions. m = 0 is T = 0.
Polynomials are lists of coefficients, the constant term first.
"""
from fractions import Fraction as Q
from math import comb


def D(p, h, m):
    h, m = Q(h), Q(m)
    c, s = (1 - m * m) / (1 + m * m), 2 * m / (1 + m * m)
    turn = (s, c, -s, -c)
    out = [Q(0)] * len(p)
    for n, a in enumerate(p):
        for k in range(n + 1):
            out[n - k] += Q(a) * comb(n, k) * h ** k * turn[k % 4]
    return strip(out)


def strip(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def times(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def cauchy_index(f, g):
    """number of jumps of g/f from -infinity to +infinity minus the number of jumps from +infinity to -infinity"""
    chain = [strip([Q(x) for x in f]), strip([Q(x) for x in g])]
    while chain[-1]:
        a, b = chain[-2][:], chain[-1]
        while len(a) >= len(b):
            t = a[-1] / b[-1]
            shift = len(a) - len(b)
            for i, y in enumerate(b):
                a[shift + i] -= t * y
            a.pop()
        chain.append(strip([-x for x in a]))
    chain.pop()

    def changes(signs):
        return sum(1 for x, y in zip(signs, signs[1:]) if x != y)
    right = [p[-1] > 0 for p in chain]
    left = [(p[-1] > 0) == (len(p) % 2 == 1) for p in chain]
    return changes(left) - changes(right)


def real_zeros(p):
    """number of different real zeros (Sturm)"""
    return cauchy_index(p, [i * p[i] for i in range(1, len(p))]) if len(p) > 1 else 0


def zeros_to_the_right(p):
    """number of zeros with positive real part, for a real p without zeros on the imaginary axis (Routh and Hurwitz):
    the argument of p(iy) grows by pi (left - right) when y goes from -infinity to infinity"""
    n = len(p) - 1
    even = strip([p[k] * (-1) ** (k // 2) if k % 2 == 0 else Q(0) for k in range(n + 1)])
    odd = strip([p[k] * (-1) ** (k // 2) if k % 2 == 1 else Q(0) for k in range(n + 1)])
    turns = cauchy_index(odd, even) if len(odd) > len(even) else -cauchy_index(even, odd)
    return (n - turns) // 2


def self_interlacing(p):
    """p(-z)/p(z) has a jump of the same kind at every zero of p, and there are deg p real zeros"""
    mirrored = [a if k % 2 == 0 else -a for k, a in enumerate(p)]
    return len(p) > 1 and abs(cauchy_index(p, mirrored)) == len(p) - 1


# the tools, on polynomials with known zeros
assert self_interlacing(times([-3, 1], times([2, 1], [-1, 1])))          # 3, -2, 1
assert not self_interlacing(times([-3, 1], times([-2, 1], [1, 1])))      # 3, 2, -1
assert not self_interlacing([1, 0, 1])
assert zeros_to_the_right(times([5, -2, 1], [3, 1])) == 2                # 1 +- 2i, -3
assert zeros_to_the_right(times([5, 2, 1], [-3, 1])) == 1                # -1 +- 2i, 3
assert zeros_to_the_right([5, 2, 1]) == 0
assert real_zeros(times([-3, 1], [5, 2, 1])) == 1

# stable polynomials, T = 0
p = [1, 19, 20, 10, 10]
q = D(p, 1, 0)
assert zeros_to_the_right(p) == 0 and q == [9, 0, 30, 40]
assert zeros_to_the_right(q) == 2 and real_zeros(q) == 1
print("stable p = 10z^4+10z^3+20z^2+19z+1, T = 0, h = 1: Dp = 40z^3+30z^2+9 has two nonreal zeros with positive real part")

# stable polynomials, T > 0: p = ((z+al)^2+y^2)^2 with al = (h/2) tan(T/2) and large y
cases = 0
for m in (Q(1, 30), Q(1, 5), Q(1, 2), Q(1), Q(3, 2), Q(4), Q(25)):
    for h in (Q(1, 6), Q(1), Q(8)):
        al = h * m / 2
        for power in range(1, 8):
            y = h * max(m, 1 / m) * 4 ** power
            factor = [al * al + y * y, 2 * al, Q(1)]
            f = times(factor, factor)
            q = D(f, h, m)
            if zeros_to_the_right(q) >= 2 and real_zeros(q) == 0:
                assert zeros_to_the_right(f) == 0
                cases += 1
                break
        else:
            raise SystemExit("ERROR: no y found")
print("the same for T > 0:", cases, "pairs (T, h), a stable polynomial of degree 4 found for each")

# 1 + x + ... + x^n, T = 0
steps = [Q(1, 4), Q(1, 2), Q(4, 5), Q(99, 100), Q(1), Q(101, 100), Q(3, 2), Q(2), Q(7), Q(50)]
print("p = 1 + x + ... + x^n, T = 0. S: Dp self-interlacing, x: x times self-interlacing, -: neither")
print("   h =  " + "  ".join("%6s" % h for h in steps))
for n in range(2, 17):
    row = []
    for h in steps:
        q = D([1] * (n + 1), h, 0)
        if q[0] != 0:
            kind = "S" if self_interlacing(q) else "-"
        else:
            kind = "x" if self_interlacing(q[1:]) else "-"
        if h > 1 or (h == 1 and n % 4 in (1, 2)):
            assert kind == "S"
        elif h == 1:
            assert kind == "x"
        elif n % 4 in (0, 3):
            assert kind == "-"
        elif n >= 5:                                   # the remark in the last section
            assert kind == ("S" if h == Q(99, 100) else "-")
        row.append(kind)
    print("n = %2d   " % n + "  ".join("%6s" % k for k in row))

# n = 2 and cot T = h; small and large h for T not 0
for m in (Q(1, 9), Q(1, 3), Q(2, 3)):
    h = (1 - m * m) / (2 * m)
    q = D([1, 1, 1], h, m)
    assert [x / q[-1] for x in q] == [1, 1 + 2 * h * h, 1] and not self_interlacing(q)
for m in (Q(1, 4), Q(2, 3), Q(3)):
    for n in (2, 3, 4, 7):
        assert not self_interlacing(D([1] * (n + 1), Q(1, 1000), m))
        assert self_interlacing(D([1] * (n + 1), 1000, m))
print("T > 0: neither for cot T = h, n = 2 and for h = 1/1000; self-interlacing for h = 1000 (3 angles, n = 2, 3, 4, 7)")

# double zeros of Dp although p has only simple zeros
for h in (Q(1), Q(5, 2)):
    for c in (Q(0), Q(4), Q(-7, 3)):
        assert D([c, h * h, 0, 1], h, 0) == [0, 0, 3 * h]
    for m in (Q(1, 4), Q(1), Q(3)):
        s, cot = 2 * m / (1 + m * m), (1 - m * m) / (2 * m)
        q = D([h * h / s ** 2, 0, 1], h, m)
        assert q == [s * (h * cot) ** 2, 2 * s * h * cot, s] or cot == 0 and q == [0, 0, s]
print("Dp has a double zero for p = z^3+h^2z+c (T = 0) and for p = z^2+h^2/sin^2 T (T > 0)")
print("CONFIRMED")
