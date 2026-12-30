"""Check the explicit perturbations against every choice of indices and signs.

The enclosures use rational angles from check.py and integer bounds for each
pairwise inner product. This script never uses the consecutive-block rule to
maximize the score. The family is sampled at finitely many positive tolerances.
"""

from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations, product as signs
from math import comb
import argparse
import csv

from response_check import a, setup
from stability import ZERO, absolute, path

if not __debug__:
    raise RuntimeError("Run without -O")
PI = a.PL, a.PH
S = 10**26
SIGNINGS = [(1, *v) for v in signs([-1, 1], repeat=3)]


def cos_twice(t):
    z = a.cosine(t)
    return (2 * z[0] * S).__floor__(), (2 * z[1] * S).__ceil__()


def raw_score(angles, target):
    n = len(angles)
    dp = {}
    for i in range(n):
        for j in range(i + 1, n):
            dp[i, j] = cos_twice(a.add(*angles[i:j]))
    bestlo = besthi = 0
    count = 0
    near = []
    cap_floor = (target[0] * S).__floor__()
    for ind in combinations(range(n), 4):
        e = [dp[i, j] for i, j in combinations(ind, 2)]
        for sig in SIGNINGS:
            lo = hi = 4 * S
            for (c, d), (k, l) in zip(e, combinations(sig, 2)):
                if k == l:
                    lo += c
                    hi += d
                else:
                    lo -= d
                    hi -= c
            bestlo = max(bestlo, lo)
            besthi = max(besthi, hi)
            count += 1
            if hi >= cap_floor:
                near.append((ind, sig))
    assert count == 8 * comb(n, 4) and bestlo <= besthi
    return (Q(bestlo, S), Q(besthi, S)), count, near


def distance(angles, opt):
    values = []
    for v in (opt, opt[::-1]):
        for i in range(len(opt)):
            values.append(
                a.add(*(absolute(a.minus(x, y)) for x, y in zip(angles, v[i:] + v[:i])))
            )
    return tuple(min(v) for v in zip(*values))


def output_number(v):
    return f"{float((v[0] + v[1]) / 2):.14g}"


def sample(n, k):
    word, d, s0 = setup(n)
    orig = [d[c] for c in word]
    x0 = d["X"]
    x = a.scale(1 - Q(1, 10**k), x0)
    target = a.add(a.fixed(10), a.scale(6, a.cosine(x)))
    tau = a.minus(target, s0)
    m, b = divmod(n, 3)
    if not b:
        # A symmetric split. x=x0-delta.
        delta = a.minus(x0, x)
        gaps = [delta, delta, a.minus(x, delta)] * m
        length = a.scale(m, delta)
        coeff = 4
    else:
        t = m - int(b == 1)
        coeff = path(t)
        y = (
            a.acos(a.scale(Q(1, 4), a.add(a.fixed(1), a.scale(3, a.cosine(x)))))
            if b == 1
            else ZERO
        )
        length = a.minus(PI, a.add(a.scale(t + 1, x), y))
        h = [Q(1, 2 ** min(i, t - i)) for i in range(t + 1)]
        factor = a.scale(1 / sum(h[1:-1]), length)
        gaps = []
        for i in range(1, t + 1):
            gaps.extend(
                [
                    a.scale(2 * h[i - 1] - h[i], factor),
                    a.scale(2 * h[i] - h[i - 1], factor),
                    a.minus(x, a.scale(h[i], factor)),
                ]
            )
        if b == 1:
            gaps.extend([ZERO, y])
        gaps.extend([ZERO, a.minus(x, factor)])
    assert len(gaps) == n and all(v[0] >= 0 for v in gaps)
    total = a.add(*gaps)
    assert total[0] <= PI[1] and total[1] >= PI[0]
    dist = distance(gaps, orig)
    expected = a.scale(coeff, length)
    assert max(dist[0], expected[0]) <= min(dist[1], expected[1])
    assert dist[1] - dist[0] < Q(1, 10**19) and dist[0] > 0
    score, count, near = raw_score(gaps, target)
    slack = a.minus(target, score)
    assert score[0] > s0[1]
    # The only possible equality is the final 0Y0 with all signs equal.
    # For those indices 8 + 8*cos(y) = 10 + 6*cos(x) by definition.
    # Every other choice is certified strictly below the cap.
    if b == 1:
        assert slack[0] <= 0 <= slack[1] and slack[1] - slack[0] < Q(1, 10**19)
        assert near == [(tuple(range(n - 4, n)), (1, 1, 1, 1))]
        assert gaps[-4:-1] == [ZERO, y, ZERO]
        status = "only_0Y0_by_identity"
    else:
        assert slack[0] > 0 and near == []
        status = "strict"
    ratio = a.div(dist, tau)
    observed = a.div(dist, a.minus(score, s0))
    assert ratio[1] - ratio[0] < Q(1, 10**10)
    data = [
        n,
        k,
        count,
        str(coeff),
        status,
        *map(output_number, [tau, dist, ratio, observed]),
    ]
    return data, dist, tau


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    opt = parser.parse_args()
    rows = []
    tests = {}
    for n in (6, 9, 11, 12, 14, 16, 17, 19, 20, 22, 23, 24, 25):
        for k in (3, 5, 7):
            row, dist, tau = sample(n, k)
            rows.append(row)
            tests[n, k] = dist, tau
    for k in (3, 5, 7):
        z, t = tests[11, k]
        v, u = tests[12, k]
        # The caps are exactly the same by x0=pi/4.
        assert t == u
        r = a.div(z, v)
        assert r[0] <= 2 <= r[1] and r[1] - r[0] < Q(1, 10**14)
        print(
            f"11 and 12 at 10^-{k}: tau={output_number(t)}, displacement/cap={output_number(a.div(z, t))}, {output_number(a.div(v, u))}"
        )
    if opt.output:
        opt.output.mkdir(parents=True, exist_ok=True)
        with (opt.output / "perturbations.csv").open(
            "w", encoding="ascii", newline=""
        ) as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                "n,k,signed_trials,angular_coefficient,cap_status,squared_tolerance_approx,gap_distance_approx,distance_per_cap_approx,distance_per_real_excess_approx".split(
                    ","
                )
            )
            w.writerows(rows)
    print(
        f"PASS {len(rows)} perturbations, {sum(r[2] for r in rows)} signed trials modulo global sign"
    )


if __name__ == "__main__":
    main()
