"""Second, scalar route to every parameter. Rational arithmetic only.

This file does not import the interval Newton routines or any other project
code. The mathematical monotonicity arguments are in the accompanying text.
"""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
S = 10**10
B = 10**34


def lower(x):
    return Q((x * B).__floor__(), B)


def upper(x):
    return -lower(-x)


def atan(x, N):
    # Valid for the positive arguments of size less than 1 used below.
    assert 0 < x < 1
    t = x * x
    val = Q(1, 2 * N + 1)
    for i in range(N - 1, -1, -1):
        val = Q(1, 2 * i + 1) - val * t
    return val * x


def atan_box(t):
    # Reduce the denominator, always outward. For t<.67 the final
    # alternating-series brackets differ by less than 10^-45.
    a, b = lower(t[0]), upper(t[1])
    assert 0 < a <= b < Q(67, 100)
    return lower(atan(a, 135)), upper(atan(b, 134))


# pi = 4 (atan(1/2) + atan(1/3)).
PL = lower(4 * sum(atan(Q(1, j), 77) for j in (2, 3)))
PH = upper(4 * sum(atan(Q(1, j), 76) for j in (2, 3)))
assert 0 < PH - PL < Q(1, 10**32)


@lru_cache(5000)
def cos_point(t):
    # Even partial sum through t^52 and odd through t^50.
    assert 0 <= t <= 4
    p, q = t.numerator, t.denominator
    a = p * p
    b = q * q
    num = 1
    den = 1
    for j in range(26, 0, -1):
        den *= b * 2 * j * (2 * j - 1)
        num = den - a * num
    return Q(num - a**26, den), Q(num, den)


def cosine(t):
    assert 0 <= t[0] <= t[1] <= PL
    return lower(cos_point(t[1])[0]), upper(cos_point(t[0])[1])


def solve_decreasing(left, right, fun, steps=80):
    assert fun(left)[0] > 0 and fun(right)[1] < 0
    for _ in range(steps):
        v = (left + right) / 2
        lo, hi = fun(v)
        if lo > 0:
            left = v
        elif hi < 0:
            right = v
        else:
            assert right - left < Q(1, 10**20)
            break
    assert fun(left)[0] > 0 and fun(right)[1] < 0
    return lower(left), upper(right)


def acos(t):
    return solve_decreasing(
        Q(0), Q(2), lambda v: (cos_point(v)[0] - t[1], cos_point(v)[1] - t[0])
    )


def sqrt_box(n):
    r = isqrt(n * B**2)
    return Q(r, B), Q(r + 1, B)


def scale(k, t):
    v = (k * t[0], k * t[1])
    return min(v), max(v)


def add(*a):
    return tuple(sum(v) for v in zip(*a))


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def div(a, b):
    assert a[0] >= 0 and b[0] > 0
    return lower(a[0] / b[1]), upper(a[1] / b[0])


def fixed(t):
    return Q(t), Q(t)


def g(w):
    return w * (5 + w * w) / (1 - 3 * w * w)


def cos_sin_r(w):
    q = g(w)
    return (1 - q * q) / (1 + q * q), 2 * q / (1 + q * q)


def h2(w):
    c, s = cos_sin_r(w)
    return 4 + (4 + 8 * (c + w * s)) / (1 + w * w)


def get(n):
    m = n // 3
    pi = PL, PH
    if n == 5:
        h = scale(Q(1, 6), add(fixed(37), sqrt_box(345)))
        C = acos(scale(Q(1, 24), minus(sqrt_box(345), fixed(3))))
        word = "0CC0Y"
        d = {"C": C, "Y": minus(pi, scale(2, C))}
    elif n == 7:
        U = scale(Q(1, 7), pi)
        h = add(fixed(4), *(scale(8 - 2 * k, cosine(scale(k, U))) for k in (1, 2, 3)))
        word = "U" * 7
        d = {"U": U}
    elif n in (8, 10, 13):
        j = {8: 1, 10: 0, 13: 2}[n]
        a = {8: 10, 10: 8, 13: 6}[n]

        def diff(w):
            if not j:
                return minus(sqrt_box(2), fixed(1 + g(w)))
            c, s = cos_sin_r(w)
            u = s if j == 1 else 2 * s * c
            return fixed(h2(w) - (2 + 6 * u + 8 * u * u))

        w = solve_decreasing(Q(a, 100), Q(a + 2, 100), diff)
        h = lower(h2(w[1])), upper(h2(w[0]))
        A = scale(2, atan_box(w))
        R = scale(2, atan_box((g(w[0]), g(w[1]))))
        assert 0 < A[0] and 3 * A[1] < R[0] and R[1] < PL / 2
        d = {"A": A, "D": minus(R, A)}
        if j:
            d["C"] = minus(scale(Q(1, 2), pi), scale(j, R))
            assert d["C"][0] > 0
        word = "0CC" + "0DAAD" * j if j else "0DAAD" * 2
    elif n % 3 == 2:
        return scale(Q(1, m + 1), pi), "00X" * m + "0X", {}
    else:
        assert n >= 16 and n % 3 == 1

        def poly(u):
            return add(fixed(1), scale(4, cos_point(m * u)), scale(3, cos_point(u)))

        x = solve_decreasing(PH / (m + 1), PL / m, poly)
        return x, "00X" * (m - 1) + "0Y0X", {"Y": minus(pi, scale(m, x))}
    x = acos(scale(Q(1, 6), minus(h, fixed(10))))
    return x, word, d


def identity_local(n, ang, x, active):
    # A second calculation with unnormalized rows sum sin(t).
    # Use the center derivatives rounded to multiples of 10^-9,
    # and prove a relative bound by solving n transposed linear systems.
    D = 10**9
    rows = []
    err = []

    def sine(t):
        return cosine((PL / 2 - t[1], PH / 2 - t[0]))

    for i in active:
        r = [0] * n
        u = [Q(0)] * n
        for a in range(3):
            ang_t = fixed(0)
            for b in range(a, 3):
                ang_t = add(ang_t, ang[(i + b) % n])
                # sin(t) = cos(pi/2-t); cos is even when t>pi/2.
                if 2 * ang_t[1] < PL:
                    low, high = sine(ang_t)
                elif 2 * ang_t[0] > PH:
                    low, high = cosine((ang_t[0] - PH / 2, ang_t[1] - PL / 2))
                else:
                    low, high = Q(1) - Q(1, 10**22), Q(1)
                    assert ang_t[1] - ang_t[0] < Q(1, 10**20)
                c = round(low * D)
                assert c - 1 <= low * D <= high * D <= c + 1
                for k in range(a, b + 1):
                    r[(i + k) % n] += c
                    u[(i + k) % n] += 1 + upper(x[1] * D * (b - a + 1) / 200)
        rows.append(r)
        err.append(u)
    for j, t in enumerate(ang):
        if t[1] == 0:
            rows.append([D * int(k == j) for k in range(n)])
            err.append([0] * n)
    assert len(rows) == n
    # Integer row elimination on A^T augmented with I.
    U = [
        list(col) + [int(j == k) for j in range(n)] for k, col in enumerate(zip(*rows))
    ]
    from math import gcd

    for k in range(n):
        j = max(range(k, n), key=lambda i: abs(U[i][k]))
        U[k], U[j] = U[j], U[k]
        assert U[k][k]
        for i in range(n):
            if i != k and U[i][k]:
                t = [v * U[k][k] - w * U[i][k] for v, w in zip(U[i], U[k])]
                z = gcd(*t)
                U[i] = [v // z for v in t]
    V = [[Q(t, u[i]) for t in u[n:]] for i, u in enumerate(U)]

    def dp(a, b):
        return sum(k * v for k, v in zip(a, b))

    assert all(
        dp(v, r) == int(i == j) for i, r in enumerate(rows) for j, v in enumerate(V)
    )
    weights = [sum(v) for v in V]
    assert min(weights) > 0
    limit = [dp(weights, col) for col in zip(*err)]
    q = max(dp(list(map(abs, v)), limit) / w for w, v in zip(weights, V))
    assert q < Q(7, 20)
    return upper(q)


def check(file):
    items = iter(map(int, Path(file).read_text(encoding="ascii").split()))
    for n in range(5, 61):
        if n % 3 == 0:
            continue
        assert next(items) == n
        zl, zh, L, k = (next(items) for _ in range(4))
        assert 0 <= zl <= zh <= 3 * S and 0 < L < 100 * S
        assert k == (2 if n == 13 else 1 if n in (5, 7, 8, 10) else 0)
        refs = [list(next(items) for _ in range(n)) for _ in range(k)]
        assert all(0 <= v <= S for ref in refs for v in ref)
        x, word, d = get(n)
        d["X"] = x
        d["0"] = fixed(0)
        assert len(word) == n and x[1] - x[0] < Q(1, 10**20)
        assert zl <= S * x[0] ** 2 < S * x[1] ** 2 <= zh
        if n >= 11 and n % 3 == 2:
            assert L == (n // 3 + 1) * S
        else:
            assert PH * S < L * x[0]
        if n >= 7:
            assert 5 * x[1] < 6
        assert all(0 <= t[0] <= t[1] < x[0] for c, t in d.items() if c != "X")
        if n % 3 == 1 and n < 16:
            assert 100 * L < S * (100 * (n // 3) + 85)
        if n == 8:
            assert L < 3 * S
        angles = [d[c] for c in word]
        assert all(a[0] > 0 or a[1] == 0 for a in angles)
        tot = add(*angles)
        assert tot[0] <= PH and tot[1] >= PL
        target = add(fixed(10), scale(6, cosine(x)))
        active = []
        kinds = {"0CC", "CC0", "0DA", "AD0", "DAA", "AAD", "UUU", "0Y0", "00X", "X00"}
        for i in range(n):
            code = (word * 2)[i : i + 3]
            score = fixed(4)
            for a in range(3):
                for b in range(a + 1, 4):
                    score = add(
                        score, scale(2, cosine(add(*(d[c] for c in code[a:b]))))
                    )
            if code in kinds:
                assert score[0] <= target[1] and score[1] >= target[0]
                active.append(i)
            else:
                assert score[1] < target[0]
        for ref in refs:

            def right(i, s):
                g = div(d[(word * 2)[i + s]], x)
                return ref[i] - 2 <= g[0] * S <= g[1] * S <= ref[i] + 2

            assert any(all(right(i, s) for i in range(n)) for s in range(n))
        if k:
            rho = identity_local(n, angles, x, active)
            print("SCALAR", n, word, "local error <", 1 + int(rho * 10**6), "/ 1000000")
        else:
            print("SCALAR", n, word)
    assert list(items) == []
    print("Algebraic and monotonicity cross-check passed.")


if __name__ == "__main__":
    check(
        sys.argv[1]
        if len(sys.argv) > 1
        else Path(__file__).resolve().parent / "params.txt"
    )
