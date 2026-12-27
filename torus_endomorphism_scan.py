#!/usr/bin/env python3
"""Exhaustive small-field search for torus-compatible curve endomorphisms.

For each selected (p,N,X,k), every nonsingular short-Weierstrass model is
enumerated.  The search covers every scalar endomorphism action on E(F_p)
and every geometric automorphism.  A hit must satisfy x(phi(P))=C_X(x(P))
on every signed factor-base point, not merely on a single relation.

Hits are checked on actual decompositions and on the full S_4 resultant
variety.  Fixed-target and transported-target invariance are reported
separately.  Frobenius acts trivially on F_p coordinates and is therefore
covered by the identity action in this base-field test.
"""

import argparse
import math


DEFAULT_SYSTEMS = (
    (61, 31, 2, 5),
    (67, 17, 4, 4),
    (67, 17, 2, 8),
    (103, 13, 8, 4),
)


def square_table(p):
    table = {}
    for y in range(p):
        table.setdefault(y * y % p, []).append(y)
    return table


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 == 0:
            return None
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def multiply(k, P, p, a):
    result = None
    while k:
        if k & 1:
            result = add(result, P, p, a)
        P = add(P, P, p, a)
        k >>= 1
    return result


def chebyshev_table(n, p):
    if n == 0:
        return [1] * p
    previous = [1] * p
    current = list(range(p))
    for _ in range(2, n + 1):
        previous, current = current, [
            (2 * u * cur - prev) % p
            for u, prev, cur in zip(range(p), previous, current)
        ]
    return current


def s3_quadratic(x1, x2, p, a, b):
    s = (x1 + x2) % p
    c = x1 * x2 % p
    return (
        (s * s - 4 * c) % p,
        (-2 * s * (c + a) - 4 * b) % p,
        ((c - a) ** 2 - 4 * s * b) % p,
    )


def resultant2(f, g, p):
    a2, a1, a0 = f
    b2, b1, b0 = g
    return (
        a0 * a0 * b2 * b2 - a0 * a1 * b1 * b2 - 2 * a0 * a2 * b0 * b2
        + a0 * a2 * b1 * b1 + a1 * a1 * b0 * b2 - a1 * a2 * b0 * b1
        + a2 * a2 * b0 * b0
    ) % p


def s4(x1, x2, x3, target_x, p, a, b):
    return resultant2(
        s3_quadratic(x1, x2, p, a, b), s3_quadratic(x3, target_x, p, a, b), p
    )


def endomorphism_candidates(p, a, b, group_order):
    for m in range(1, group_order):
        yield "scalar", m, lambda P, m=m: multiply(m, P, p, a) if P is not None else None
    if b == 0 and p % 4 == 1:
        i = pow(-1, (p + 1) // 4, p)
        yield "aut-j1728", -1, lambda P: (-P[0] % p, i * P[1] % p) if P is not None else None
    if a == 0 and p % 3 == 1:
        zeta = next(z for z in range(2, p) if pow(z, 3, p) == 1)
        for r in (zeta, zeta * zeta % p):
            yield "aut-j0", r, lambda P, r=r: (r * P[0] % p, P[1]) if P is not None else None


def test_hit(p, N, X, a, b, points, torus, factor_base, kind, parameter, phi):
    sigma = chebyshev_table(X, p)
    factor_points = [P for P in points if P[0] in factor_base]
    compatible_targets = []
    for R in points:
        image = phi(R)
        if image is not None and image[0] == sigma[R[0]]:
            compatible_targets.append(R)

    relations = {}
    for P in factor_points:
        for Q in factor_points:
            PQ = add(P, Q, p, a)
            for S in factor_points:
                R = add(PQ, S, p, a)
                if R is not None:
                    relations.setdefault(R, set()).add((P, Q, S))

    actual = actual_bad = 0
    fixed_total = fixed_bad = transformed_total = transformed_bad = 0
    for R in compatible_targets[:8]:
        r = R[0]
        transformed_R = phi(R)
        transformed_x = sigma[r]
        for P, Q, S in relations.get(R, ()):
            actual += 1
            if add(add(phi(P), phi(Q), p, a), phi(S), p, a) != transformed_R:
                actual_bad += 1
        for u in torus:
            for v in torus:
                for w in torus:
                    if s4(u, v, w, r, p, a, b) != 0:
                        continue
                    su, sv, sw = sigma[u], sigma[v], sigma[w]
                    fixed_total += 1
                    fixed_bad += s4(su, sv, sw, r, p, a, b) != 0
                    transformed_total += 1
                    transformed_bad += s4(su, sv, sw, transformed_x, p, a, b) != 0

    return {
        "kind": kind,
        "parameter": parameter,
        "factor_base_size": len(factor_base),
        "affine_targets": len(points),
        "compatible_targets": len(compatible_targets),
        "tested_targets": min(8, len(compatible_targets)),
        "actual": actual,
        "actual_bad": actual_bad,
        "fixed_total": fixed_total,
        "fixed_bad": fixed_bad,
        "transformed_total": transformed_total,
        "transformed_bad": transformed_bad,
    }


def run_system(p, N, X, k, minimum_factor_base=2, report_hits=True):
    squares = square_table(p)
    membership = chebyshev_table(N, p)
    sigma = chebyshev_table(X, p)
    torus = [u for u in range(p) if membership[u] == 1]
    curves = eligible = hits = 0
    reports = []
    for a in range(p):
        for b in range(p):
            if (4 * a**3 + 27 * b * b) % p == 0:
                continue
            curves += 1
            points = []
            x_coordinates = set()
            for x in range(p):
                ys = squares.get((x**3 + a * x + b) % p, [])
                if ys:
                    x_coordinates.add(x)
                    points.extend((x, y) for y in ys)
            factor_base = [u for u in torus if u in x_coordinates]
            if len(factor_base) < minimum_factor_base:
                continue
            eligible += 1
            # No endomorphism can match sigma on a factor-base coordinate
            # whose image is not even an x-coordinate on the curve.
            if any(sigma[u] not in x_coordinates for u in factor_base):
                continue
            factor_points = [P for P in points if P[0] in factor_base]
            for kind, parameter, phi in endomorphism_candidates(p, a, b, len(points) + 1):
                if any(
                    (image := phi(P)) is None or image[0] != sigma[P[0]]
                    for P in factor_points
                ):
                    continue
                hits += 1
                report = test_hit(p, N, X, a, b, points, torus, factor_base, kind, parameter, phi)
                reports.append((a, b, len(points) + 1, report))
                if report_hits:
                    print("HIT", {"p": p, "N": N, "X": X, "k": k, "a": a, "b": b}, report, flush=True)
    summary = {
        "p": p, "N": N, "X": X, "k": k, "curves": curves,
        "eligible": eligible, "hits": hits,
    }
    return summary, reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--system", nargs=4, type=int, action="append", metavar=("P", "N", "X", "K"))
    parser.add_argument("--minimum-factor-base", type=int, default=2)
    parser.add_argument("--quiet-hits", action="store_true")
    args = parser.parse_args()
    systems = args.system or DEFAULT_SYSTEMS
    total_curves = total_eligible = total_hits = 0
    for p, N, X, k in systems:
        summary, _ = run_system(p, N, X, k, args.minimum_factor_base, not args.quiet_hits)
        total_curves += summary["curves"]
        total_eligible += summary["eligible"]
        total_hits += summary["hits"]
        print("SYSTEM", summary, flush=True)
    print("TOTAL", {"curves": total_curves, "eligible": total_eligible, "hits": total_hits})


if __name__ == "__main__":
    main()
