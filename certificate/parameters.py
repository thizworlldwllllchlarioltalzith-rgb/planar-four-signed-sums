"""Generate and prove inputs for verify.cpp. Python standard library only.

I uses fixed-point rational endpoints and rounds out after each operation.
All validation uses integer or Fraction arithmetic; floats occur only in text
for display. Run with ordinary Python (without -O).
"""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Do not disable Python assertions.")

ROOT = Path(__file__).resolve().parent
K = 10**40
S = 10**10
DELTA = F(1, 100)


def ceil(a, b):
    return -((-a) // b)


def floorf(a):
    return a.numerator // a.denominator


def ceilf(a):
    return -floorf(-a)


class I:
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        assert type(l) is int and type(h) is int and l <= h
        self.l = l
        self.h = h

    def __add__(self, b):
        b = iv(b)
        return I(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, b):
        return self + -iv(b)

    def __rsub__(self, b):
        return -self + iv(b)

    def __mul__(self, b):
        if type(b) is int:
            return I(self.l * b, self.h * b) if b >= 0 else I(self.h * b, self.l * b)
        b = iv(b)
        v = (self.l * b.l, self.l * b.h, self.h * b.l, self.h * b.h)
        return I(min(v) // K, ceil(max(v), K))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = iv(b)
        assert b.l > 0
        return self * I(K * K // b.h, ceil(K * K, b.l))

    @property
    def mid(self):
        return F(self.l + self.h, 2 * K)

    @property
    def mag(self):
        return F(max(-self.l, self.h), K)

    def inside(self, b):
        return b.l < self.l and self.h < b.h


def iv(x):
    if type(x) is I:
        return x
    if type(x) is int:
        return I(x * K, x * K)
    assert type(x) is F
    return I(floorf(x * K), ceilf(x * K))


def pm(x, r):
    c = iv(x)
    e = iv(r).h
    return I(c.l - e, c.h + e)


def ratio(r):
    return f"{float(r):.14f}"


def atan_inv(q):
    # The alternating series brackets arctan(1/q).
    partial = sum(F((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(34))
    return I(iv(partial).l, iv(partial + F(1, 69 * q**69)).h)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
assert PI.l > 314 * K // 100 and 7 * PI.h < 22 * K
COEFF = [iv(F((-1) ** (i // 2), factorial(i))) for i in range(51)]
TAYLOR_ERROR = pm(0, F(4**51, factorial(51)))


@lru_cache(4096)
def trig(l, h):
    t = I(l, h)
    assert t.mag <= 4
    t2 = t * t
    c = COEFF[50]
    s = COEFF[49]
    for j in range(48, -1, -2):
        c = c * t2 + COEFF[j]
    for j in range(47, 0, -2):
        s = s * t2 + COEFF[j]
    return s * t + TAYLOR_ERROR, c + TAYLOR_ERROR


def sin(t):
    return trig(iv(t).l, iv(t).h)[0]


def cos(t):
    return trig(iv(t).l, iv(t).h)[1]


def inverse(A):
    n = len(A)
    a = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(A)]
    for k in range(n):
        i = next(i for i in range(k, n) if a[i][k])
        a[i], a[k] = a[k], a[i]
        b = a[k][k]
        a[k] = [x / b for x in a[k]]
        for i in range(n):
            if i != k and a[i][k]:
                b = a[i][k]
                a[i] = [x - b * y for x, y in zip(a[i], a[k])]
    assert all(a[i][j] == int(i == j) for i in range(n) for j in range(n))
    return [row[n:] for row in a]


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def matvec(A, b):
    return [dot(row, b) for row in A]


def matmul(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def midpoint(A):
    return [[v.mid for v in row] for row in A]


# Values in millionths of a radian, fixing small boxes for the exceptional roots.
EXC = {
    5: ("0CC0Y", dict(X=1694048, C=864627, Y=1412339)),
    7: ("U" * 7, dict(X=1169293, U=448799)),
    8: ("0CC0DAAD", dict(X=1074803, C=557187, D=800465, A=213144)),
    10: ("0DAAD" * 2, dict(X=829937, D=623550, A=161848)),
    13: ("0CC0DAAD0DAAD", dict(X=649877, C=338557, D=490616, A=125504)),
}
EQ = {"C": "0CC", "Y": "0Y0", "U": "UUU", "D": "0DA", "A": "DAA"}
PARTS = [tuple(range(j, k + 1)) for j in range(3) for k in range(j, 3)]


def constraints(tri, t, labels):
    # 16-F^2 - 6(1-cos x). Positive means the target is satisfied.
    val = -6 * (1 - cos(t["X"]))
    grad = {k: iv(0) for k in labels}
    grad["X"] = -6 * sin(t["X"])
    for J in PARTS:
        v = sum(t[tri[j]] for j in J)
        val += 2 * (1 - cos(v))
        for j in J:
            if tri[j] != "0":
                grad[tri[j]] += 2 * sin(v)
    return val, [grad[k] for k in labels]


def system(word, labels, y):
    t = dict(zip(labels, y))
    t["0"] = iv(0)
    vals = [sum(t[c] for c in word) - PI]
    grad = [[iv(word.count(k)) for k in labels]]
    for k in labels[1:]:
        f, g = constraints(EQ[k], t, labels)
        vals.append(f)
        grad.append(g)
    return vals, grad


def prove_root(word, labels, center, r):
    # T(y) = y - R F(y), with R the inverse of the rational midpoint
    # Jacobian. Bound T(center) and T'(box) separately.
    box = [pm(c, r) for c in center]
    f, A = system(word, labels, [iv(c) for c in center])
    R = inverse(midpoint(A))
    shift = matvec(R, f)
    M = matmul(R, system(word, labels, box)[1])
    norm = max(
        sum((v - int(i == j)).mag for j, v in enumerate(row)) for i, row in enumerate(M)
    )
    assert norm < 1 and max(v.mag for v in shift) + r * norm < r
    return box, norm


def solve(n):
    m = n // 3
    if n in EXC:
        word, seed = EXC[n]
        labels = list(seed)
        c = [F(seed[k], 10**6) for k in labels]
        outer, rate = prove_root(word, labels, c, F(1, 10**6))
    elif n % 3 == 1:
        word = "00X" * (m - 1) + "0Y0X"
        labels = ["X", "Y"]
        x = PI.mid / (m + F(86, 100))
        c = [x, F(86, 100) * x]
    else:
        assert n % 3 == 2
        return "00X" * m + "0X", dict(X=PI / (m + 1), **{"0": iv(0)})
    for _ in range(6):
        f, A = system(word, labels, [iv(v) for v in c])
        d = matvec(inverse(midpoint(A)), [v.mid for v in f])
        c = [F(round((a - b) * 10**31), 10**31) for a, b in zip(c, d)]
    inner, _ = prove_root(word, labels, c, F(1, 10**24))
    if n in EXC:
        assert all(t.inside(b) for t, b in zip(inner, outer))
        print("root", n, "max derivative row sum in defining box", ratio(rate))
    t = dict(zip(labels, inner))
    t["0"] = iv(0)
    return word, t


def local_rows(word, t, active):
    n = len(word)
    x = t["X"]
    A = []
    U = []
    for i in active:
        a = [iv(0)] * n
        u = [0] * n
        for J in PARTS:
            indices = [(i + j) % n for j in J]
            v = sum(t[word[k]] for k in indices)
            for k in indices:
                a[k] += 2 * sin(v) / x
                u[k] += len(J)
        A.append(a)
        U.append(u)
    for j, c in enumerate(word):
        if c == "0":
            A.append([iv(int(j == k)) for k in range(n)])
            U.append([0] * n)
    assert len(A) == n
    A0 = midpoint(A)
    R = inverse(A0)
    lam = [sum(col) for col in zip(*R)]
    assert min(lam) > 0
    # |mean gradient - midpoint| <= interval error plus DELTA*U.
    E = [
        [(a - a0).mag + DELTA * u for a, a0, u in zip(row, mid, ur)]
        for row, mid, ur in zip(A, A0, U)
    ]
    E = matmul(E, [[abs(v) for v in row] for row in R])
    q = max(2 * dot(lam, col) / v for col, v in zip(zip(*E), lam))
    assert q < 1
    print("local", n, "minimum multiplier", ratio(min(lam)), "error ratio", ratio(q))


def references(n, word, t):
    if n not in EXC:
        return []
    start = {5: [0], 7: [0], 8: [5], 10: [2], 13: [5, 10]}[n]
    refs = []
    for j in start:
        code = word[j:] + word[:j]
        a = []
        for c in code:
            r = t[c] / t["X"]
            v = floorf(S * r.mid)
            assert v >= 0 and r.l * S >= (v - 2) * K and r.h * S <= (v + 2) * K
            a.append(v)
        refs.append(a)
    return refs


def case(n, f):
    word, t = solve(n)
    assert len(word) == n
    x = t["X"]
    L = PI / x
    assert x.l > 0 and all(v.l > 0 for k, v in t.items() if k != "0")
    assert x.h * 5 <= 6 * K or n == 5
    assert all(v.h < x.l for k, v in t.items() if k != "X")
    if n % 3 == 1 and n in EXC:
        assert L.h * 100 < (n // 3 * 100 + 85) * K
    if n % 3 == 2 and n in EXC:
        assert L.h < (n // 3 + 1) * K
    if n not in EXC and n % 3 == 1:
        y = t["Y"] / x
        assert y.h * 100 < 87 * K and y.l * 100 > 85 * K
    # Account for every cyclic triple. Exact equalities are equations
    # of the solved system, their reversals, or the identity Q(0,0,1).
    eqs = {EQ[k] for k in t if k not in ("0", "X")}
    eqs.add("00X")
    act = []
    slacks = []
    for i in range(n):
        tri = (word * 2)[i : i + 3]
        if tri in eqs or tri[::-1] in eqs:
            act.append(i)
        else:
            v, _ = constraints(tri, t, [k for k in t if k != "0"])
            assert v.l > 0, (n, i, tri, v.l)
            slacks.append(v.l)
    if n in EXC:
        local_rows(word, t, act)
    z = x * x
    # For residue two beyond the exceptions, L=m+1 exactly.
    Lhi = (n // 3 + 1) * S if n not in EXC and n % 3 == 2 else ceil(L.h * S, K)
    if n not in EXC and n % 3 == 2:
        assert L.l * S <= Lhi * K <= L.h * S
    assert Lhi <= 100 * S and z.h <= 3 * K
    ref = references(n, word, t)
    print(n, z.l * S // K, ceil(z.h * S, K), Lhi, len(ref), file=f)
    for row in ref:
        print(*row, file=f)
    value = 10 + 6 * cos(x)
    # Display a guaranteed enclosure of C_n, truncated outward to 12 decimals.
    lo = isqrt(value.l * 10**24 // K)
    hi = isqrt(value.h * 10**24 // K) + 1
    assert hi - lo <= 2
    out = lambda v: f"{v // 10**12}.{v % 10**12:012d}"
    print(
        "case",
        n,
        word,
        "x",
        ratio(x.mid),
        "L",
        ratio(L.mid),
        "C in",
        out(lo),
        out(hi),
        "min inactive slack",
        ratio(F(min(slacks), K)) if slacks else "-",
    )


def make(filename):
    assert 3 * 22 * 25 < 4 * 7 * 61
    with open(filename, "w", encoding="ascii", newline="\n") as f:
        for n in range(5, 61):
            if n % 3:
                case(n, f)
    print("All 37 finite parameter records passed.")


if __name__ == "__main__":
    make(sys.argv[1] if len(sys.argv) > 1 else ROOT / "regenerated.txt")
