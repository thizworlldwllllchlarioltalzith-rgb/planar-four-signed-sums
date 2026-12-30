"""Enclose the sharp stability coefficients for the six exceptional sizes.

Only the Python standard library is required. Rational interval elimination
proves invertibility and positivity. A second, combinatorial check evaluates
both sides of the path inequality on its explicit optimizing deformation.
"""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

from response_check import a, setup, sine

if not __debug__:
    raise RuntimeError("Run without -O")

EXCEPTIONAL = (4, 5, 7, 8, 10, 13)
ZERO, ONE = a.fixed(0), a.fixed(1)


def product(x, y):
    v = [s * t for s in x for t in y]
    return a.lower(min(v)), a.upper(max(v))


def inverse(x):
    assert x[0] > 0 or x[1] < 0
    return a.lower(1 / x[1]), a.upper(1 / x[0])


def absolute(x):
    return max(0, x[0], -x[1]), max(-x[0], x[1])


def jacobian(n):
    word, d, target = setup(n)
    ang = [d[s] for s in word]
    # Active rows in cyclic order, then zero coordinates in cyclic order.
    rows = []
    for i in range(n):
        code = (word * 2)[i : i + 3]
        active = code in ("0CC", "CC0", "0Y0", "0DA", "AD0", "DAA", "AAD", "UUU")
        row = [ZERO] * n
        score = a.fixed(4)
        for left in range(3):
            for right in range(left + 1, 4):
                ids = [(i + j) % n for j in range(left, right)]
                t = a.add(*(ang[j] for j in ids))
                # A zero distance or an exact right angle is allowed.
                score = a.add(score, a.scale(2, a.cosine(t)))
                contribution = sine(t)
                for j in ids:
                    row[j] = a.add(row[j], contribution)
        if active:
            assert max(score[0], target[0]) <= min(score[1], target[1])
            rows.append(row)
        else:
            assert score[1] < target[0]
    r = len(rows)
    for j, c in enumerate(word):
        if c == "0":
            rows.append([ONE if i == j else ZERO for i in range(n)])
    assert len(rows) == n
    return rows, r


def matrix_inverse(M):
    n = len(M)
    G = [row + [ONE if k == i else ZERO for k in range(n)] for i, row in enumerate(M)]
    for k in range(n):
        j = max(range(k, n), key=lambda j: absolute(G[j][k])[0])
        G[k], G[j] = G[j], G[k]
        p = inverse(G[k][k])
        G[k] = [product(p, v) for v in G[k]]
        G[k][k] = ONE  # identity for every point matrix
        for i in range(n):
            if i != k:
                c = G[i][k]
                G[i] = [a.minus(x, product(c, y)) for x, y in zip(G[i], G[k])]
                G[i][k] = ZERO
    B = [row[n:] for row in G]
    for i, row in enumerate(M):
        for j, col in enumerate(zip(*B)):
            v = a.add(*(product(x, y) for x, y in zip(row, col)))
            assert v[0] <= int(i == j) <= v[1]
    return B


def decimal(j, places=12):
    fac = 10**places
    return f"{j // fac}.{j % fac:0{places}d}"


def enclose(x):
    assert 0 <= x[0] <= x[1] and x[1] - x[0] < Q(1, 10**16)
    return decimal((x[0] * 10**12).__floor__()), decimal((x[1] * 10**12).__ceil__())


def exceptional(n):
    M, r = jacobian(n)
    R = matrix_inverse(M)
    lam = [a.add(*col) for col in zip(*R)]
    low = min(x[0] for x in lam)
    assert low > 0
    mass = a.add(*lam[:r])
    shift = [a.add(*row[:r]) for row in R]
    norms = []
    for j in range(n):
        c = product(mass, inverse(lam[j]))
        vertex = [
            a.scale(Q(1, 2), a.minus(product(c, row[j]), z)) for row, z in zip(R, shift)
        ]
        sm = a.add(*vertex)
        assert sm[0] <= 0 <= sm[1]
        for i, row in enumerate(M):
            t = a.add(*(product(x, y) for x, y in zip(row, vertex)))
            b = a.scale(Q(1, 2), a.minus(c if i == j else ZERO, ONE if i < r else ZERO))
            assert max(t[0], b[0]) <= min(t[1], b[1])
        norms.append(a.add(*(absolute(y) for y in vertex)))
    K = tuple(max(v) for v in zip(*norms))
    assert K[0] > 0
    fastest = [i + 1 for i, z in enumerate(norms) if z[1] >= K[0]]
    print(
        f"n={n} active={r} zero={n - r} min_lambda>{decimal((low * 10**12).__floor__() - 1)} K=[{','.join(enclose(K))}] candidates={fastest}"
    )
    return [
        (n, r, i + 1, *enclose(v), int(i + 1 in fastest), *enclose(K))
        for i, v in enumerate(norms)
    ]


def path(t):
    assert t >= 3
    r = t // 2
    a0 = Q(1, 3 * 2**r - 2 if t % 2 else 2 * (2**r - 1))
    q = (2 + a0) / 3
    w = [None] * (t + 1)
    for j in range(r + 1):
        w[j] = a0 * (2**j - 1)
        w[t - j] = 1 - w[j]
    assert w[0] == 0 and w[-1] == 1 and all(0 <= z <= 1 for z in w)
    h = [Q(1, 2 ** min(i, t - i)) for i in range(t + 1)]
    cost = 0
    for i in range(1, t + 1):
        left, right = 1 - w[i - 1], w[i]
        u, v = (2 * left + right) / 3, (left + 2 * right) / 3
        assert max(u, v) == q
        p, b = 2 * h[i - 1] - h[i], 2 * h[i] - h[i - 1]
        assert min(p, b) >= 0 and u * p + v * b == q * (p + b)
        assert (2 * p + b) / 3 == h[i - 1] and (p + 2 * b) / 3 == h[i]
        cost += p + b
    assert sum(h) == q * cost and Q(2, 3) < q <= Q(3, 4)
    assert 2 * cost / (cost - sum(h)) == 6 / (1 - a0)
    return 6 / (1 - a0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    opt = parser.parse_args()
    rows = []
    for n in EXCEPTIONAL:
        rows += exceptional(n)
    for t in range(3, 257):
        val = path(t)
        if t <= 8:
            print(f"t={t} sharp angular coefficient={val}")
    print("Exact path weights and equality directions verified for 3 <= t <= 256")
    assert path(3) == 8 and path(4) == Q(36, 5)
    if opt.output:
        opt.output.mkdir(parents=True, exist_ok=True)
        with (opt.output / "vertices.csv").open("w", encoding="ascii", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                "n,active_rows,row,vertex_norm_low,vertex_norm_high,possible_largest,K_low,K_high".split(
                    ","
                )
            )
            w.writerows(rows)
    print("PASS exceptional interval slopes and path arithmetic")


if __name__ == "__main__":
    main()
