"""A direct Cartesian cross-check, using no consecutive-block search or DP.

Uses scalar angle intervals from certificate/check.py. The output lists possible
maximizers. The counting proof in the manuscript certifies the list is exact if
its count agrees. The enumeration by itself proves no global lower bound.
"""

from pathlib import Path
import sys, os, csv, subprocess, shutil, tempfile, argparse
from math import comb, isqrt
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "certificate"))
import check as a

if not __debug__:
    raise RuntimeError("Do not use -O")
S = 10**15
HALF = a.PL / 2, a.PH / 2


def sine(t):
    v = a.minus(HALF, t)
    if v[0] >= 0:
        return a.cosine(v)
    if v[1] <= 0:
        return a.cosine(a.scale(-1, v))
    return a.cos_point(max(-v[0], v[1]))[0], Q(1)


def integer(t):
    j = round(S * (t[0] + t[1]) / 2)
    assert j - 1 <= t[0] * S <= t[1] * S <= j + 1
    return j


def setup(n):
    if n == 4:
        d = a.scale(Q(1, 4), (a.PL, a.PH))
        return "UUUU", {"U": d}, a.add(a.fixed(4), a.scale(2, a.sqrt_box(2)))
    if n % 3 == 0:
        x = a.scale(Q(3, n), (a.PL, a.PH))
        w, d = "00X" * (n // 3), {}
    else:
        x, w, d = a.get(n)
    d["0"] = a.fixed(0)
    d["X"] = x
    return w, d, a.add(a.fixed(10), a.scale(6, a.cosine(x)))


def count(n):
    if n in (4, 5, 7, 8, 10, 13):
        return {4: 4, 5: 5, 7: 7, 8: 10, 10: 12, 13: 16}[n]
    m, k = divmod(n, 3)
    return 6 * m - [0, 7, 2][k]


def fixed(j, p=14):
    return f"{j // 10**p}.{j % 10**p:0{p}d}"


def main():
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--output", type=Path)
    out = opt.parse_args().output
    cpp = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cpp:
        raise RuntimeError("C++17 with __int128 required")
    inp = []
    axes = []
    targets = {}
    for n in range(4, 62):
        word, d, f = setup(n)
        assert len(word) == n
        low = (f[0] * S).__floor__()
        high = (f[1] * S).__ceil__()
        assert high - low <= 2
        targets[n] = (
            word,
            fixed(isqrt(f[0] * 10**28 // 1)),
            fixed(isqrt(f[1] * 10**28 // 1) + 1),
        )
        inp.append(f"{n} {low} {high}")
        t = a.fixed(0)
        for j, letter in enumerate(word):
            x, y = integer(a.cosine(t)), integer(sine(t))
            inp.append(f"{x} {y}")
            axes.append(
                (
                    n,
                    j + 1,
                    f"{float((t[0] + t[1]) * 180 / (a.PL + a.PH)):.12f}",
                    x,
                    y,
                    letter,
                )
            )
            t = a.add(t, d[letter])
        assert t[0] <= a.PH and t[1] >= a.PL
    with tempfile.TemporaryDirectory(prefix="direct-", dir=HERE) as tmp:
        exe = Path(tmp) / ("coordinates.exe" if os.name == "nt" else "coordinates")
        subprocess.run(
            [cpp, "-std=c++17", "-O3", "coordinates.cpp", "-o", exe.relative_to(HERE)],
            cwd=HERE,
            check=True,
        )
        data = subprocess.run(
            [exe],
            input="\n".join(inp) + "\n",
            capture_output=True,
            text=True,
            check=True,
            cwd=HERE,
        ).stdout
    results = []
    sol = []
    total = 0
    best = 16 * S
    for line in data.splitlines():
        t, *v = line.split()
        n, *v = map(int, v)
        if t == "W":
            sol.append((n, *v))
            continue
        assert t == "R" and n == 4 + len(results)
        trials, wins, margin = v
        assert trials == comb(n, 4) * 8 and wins == count(n) and margin > 0
        assert wins == sum(s[0] == n for s in sol)
        best = min(best, margin)
        total += trials
        results.append((n, *targets[n], trials, wins, fixed(margin, 15)))
    assert len(results) == 58 and total == 8 * comb(62, 5)
    if out:
        out.mkdir(parents=True, exist_ok=True)
        for filename, h, rows in [
            (
                "angles",
                "n,index,angle_deg_approx,cosine_x_10pow15,sine_x_10pow15,gap_symbol",
                axes,
            ),
            ("responses", "n,i,signed_j,signed_k,signed_l", sol),
            (
                "scores",
                "n,gap_word,score_lower,score_upper,tests_mod_global_sign,maximizers_mod_global_sign,squared_margin_lower",
                results,
            ),
        ]:
            with (out / (filename + ".csv")).open(
                "w", encoding="ascii", newline=""
            ) as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(h.split(","))
                w.writerows(rows)
    print("NORMALIZED CASES", len(results), "from 4 to 61")
    print("SIGNED CHOICES UP TO REVERSAL", total, "POSSIBLE MAXIMIZERS", len(sol))
    print("TESTS WITH BOTH GLOBAL SIGNS", 2 * total)
    print("SMALLEST CERTIFIED SQUARED GAP TO REMAINING CHOICES", fixed(best, 15))
    print("PASS Cartesian score and count comparisons")


if __name__ == "__main__":
    main()
