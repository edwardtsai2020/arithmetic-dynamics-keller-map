#!/usr/bin/env python3
"""Exact checks for *Arithmetic and dynamical invariants...*.

The symbolic checks use exact rational arithmetic in SymPy.  The finite-field
checks enumerate prime fields; the paper's proof applies to every odd prime
power.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

import sympy as sp


x, y, z = sp.symbols("x y z")
u = 1 + x * y
A = sp.expand(u**3 * z + y**2 * u * (4 + 3 * x * y))
B = sp.expand(y + 3 * x * u**2 * z + 3 * x * y**2 * (4 + 3 * x * y))
C = sp.expand(2 * x - 3 * x**2 * y - x**3 * z)
F = (A, B, C)


def total_degree(poly: sp.Expr) -> int:
    return sp.Poly(sp.expand(poly), x, y, z).total_degree()


def verify_map_and_gateway() -> None:
    jacobian = sp.Matrix(F).jacobian((x, y, z)).det()
    assert sp.expand(jacobian) == -2

    points = (
        (sp.Rational(0), sp.Rational(0), -sp.Rational(1, 4)),
        (sp.Rational(1), -sp.Rational(3, 2), sp.Rational(13, 2)),
        (-sp.Rational(1), sp.Rational(3, 2), sp.Rational(13, 2)),
    )
    images = [tuple(f.subs(dict(zip((x, y, z), p))) for f in F) for p in points]
    assert images == [(-sp.Rational(1, 4), 0, 0)] * 3

    # The projective root attached to an input is [R:T]=[x:u].
    gateway = 2 * A * x**3 - B * x**2 * u + 2 * x * u**2 - C * u**3
    simple_root = 3 * A * x**2 - B * x * u + u**2 - u
    assert sp.expand(gateway) == 0
    assert sp.expand(simple_root) == 0

    # Generic inverse chart for a finite, nonzero simple root r.
    aa, r, s = sp.symbols("aa r s", nonzero=True)
    bb = (1 - s) / r + 3 * r * aa
    cc = r * (1 + s) - r**3 * aa
    xx = r / s
    yy = (1 - s) / r
    zz = aa * s**3 - s * (s + 3) * yy**2
    substitutions = {x: xx, y: yy, z: zz}
    assert sp.cancel(A.subs(substitutions) - aa) == 0
    assert sp.cancel(B.subs(substitutions) - bb) == 0
    assert sp.cancel(C.subs(substitutions) - cc) == 0

    # The r=0 and r=infinity charts.
    aa, bb, cc = sp.symbols("aa bb cc")
    zero_chart = {x: 0, y: bb, z: aa - 4 * bb**2}
    assert tuple(sp.expand(f.subs(zero_chart)) for f in F) == (aa, bb, 0)
    infinity_chart = {
        x: 2 / bb,
        y: -bb / 2,
        z: (5 * (2 / bb) - cc) / (2 / bb) ** 3,
    }
    assert tuple(sp.cancel(f.subs(infinity_chart)) for f in F) == (0, bb, cc)


def verify_degree_growth() -> None:
    first = tuple(total_degree(f) for f in F)
    second_map = tuple(sp.expand(f.subs({x: A, y: B, z: C}, simultaneous=True)) for f in F)
    second = tuple(total_degree(f) for f in second_map)
    assert first == (7, 6, 4)
    assert second == (43, 37, 25)

    M = sp.Matrix(((3, 3, 1), (3, 2, 1), (3, 0, 1)))
    assert M.charpoly().as_expr().factor() == sp.Symbol("lambda") * (
        sp.Symbol("lambda") ** 2 - 6 * sp.Symbol("lambda") - 1
    )
    v = sp.Matrix(first)
    assert M * v == sp.Matrix(second)
    assert M**2 * v == 6 * M * v + v
    orbit = [tuple(v)]
    for _ in range(4):
        v = M * v
        orbit.append(tuple(v))
    assert orbit == [
        (7, 6, 4),
        (43, 37, 25),
        (265, 228, 154),
        (1633, 1405, 949),
        (10063, 8658, 5848),
    ]

    G = (sp.Rational(1, 2) * C, B, A)
    first_g = tuple(total_degree(g) for g in G)
    second_g_map = tuple(
        sp.expand(g.subs({x: G[0], y: G[1], z: G[2]}, simultaneous=True))
        for g in G
    )
    second_g = tuple(total_degree(g) for g in second_g_map)
    assert first_g == (4, 6, 7)
    assert second_g == (19, 31, 37)

    N = sp.Matrix(((3, 0, 1), (3, 2, 1), (3, 3, 1)))
    lam = sp.Symbol("lambda")
    assert N.charpoly(lam).as_expr().factor() == lam * (lam - 1) * (lam - 5)
    vg = sp.Matrix(first_g)
    assert N * vg == sp.Matrix(second_g)
    assert N**2 * vg == 6 * N * vg - 5 * vg
    for n in range(1, 8):
        predicted = sp.Matrix(
            (
                (15 * 5 ** (n - 1) + 1) // 4,
                (25 * 5 ** (n - 1) - 1) // 4,
                (15 * 5 ** (n - 1) - 1) // 2,
            )
        )
        assert N ** (n - 1) * sp.Matrix(first_g) == predicted


def map_mod_prime(px: int, py: int, pz: int, q: int) -> tuple[int, int, int]:
    pu = (1 + px * py) % q
    pa = (pow(pu, 3, q) * pz + py * py * pu * (4 + 3 * px * py)) % q
    pb = (
        py
        + 3 * px * pu * pu * pz
        + 3 * px * py * py * (4 + 3 * px * py)
    ) % q
    pc = (2 * px - 3 * px * px * py - px * px * px * pz) % q
    return pa, pb, pc


def predicted_histogram(q: int) -> dict[int, int]:
    if q % 3 == 0:
        n3 = q * q * (q - 1) // 6
        return {0: 2 * n3, 1: q * q * (q + 1) // 2, 3: n3}
    n3 = (q - 1) * (q * q + 2) // 6
    return {
        0: 2 * n3,
        1: (q**3 + q**2 - 2 * q + 2) // 2,
        3: n3,
    }


def verify_prime_fields(primes: tuple[int, ...] = (3, 5, 7, 11, 13, 17)) -> None:
    for q in primes:
        fibers: Counter[tuple[int, int, int]] = Counter()
        for px in range(q):
            for py in range(q):
                for pz in range(q):
                    fibers[map_mod_prime(px, py, pz, q)] += 1
        histogram = Counter(fibers.values())
        histogram[0] = q**3 - len(fibers)
        assert set(histogram) <= {0, 1, 3}
        assert {k: histogram[k] for k in (0, 1, 3)} == predicted_histogram(q)


def main() -> None:
    verify_map_and_gateway()
    print("[ok] determinant, collision, cubic gateway, and inverse charts")
    verify_degree_growth()
    print("[ok] exact degree recurrences for F and G")
    verify_prime_fields()
    print("[ok] finite-field formulas over F_3, F_5, F_7, F_11, F_13, F_17")
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
