"""Optional arithmetic checks for the hand proof.

The rational inequalities below can also be checked by squaring on paper.
This script is not needed by the finite search.
"""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O")

pi0, pi1 = Q(314, 100), Q(22, 7)
assert Q(866, 1000) ** 2 < Q(3, 4) < Q(867, 1000) ** 2
assert Q(866, 1000) * (1 - pi1**2 / 96) > Q(775, 1000)
assert Q(225, 1000) * pi1 / 2 < Q(36, 100)
assert Q(87, 100) * pi0 / 2 + Q(2, 3) < 2 * pi0 / 3
assert Q(2) / pi1 * (1 - 2 / (3 * pi0)) > 4 / (3 * pi0)
P = Q(1, 3) / Q(36, 100)
assert 2 - Q(36, 100) * Q(4, 5) > Q(17, 10)
third = -2 + ((Q(14, 3) * Q(7, 5) - Q(3, 2) * Q(2, 5)) * Q(17, 10) - Q(36, 5)) * P
assert third > Q(2, 3)
print("third derivative lower bound", third)

# For 0<t=x/2<=3/5, compare (sqrt(3)/2)*sin(t) with sin(.85*t).
# After division by t the lower polynomial decreases on this range.
a, b, t = Q(17, 20), Q(433, 500), Q(3, 5)
assert a**3 < b and b**2 < Q(3, 4)
margin_y = b - a - (b - a**3) * t**2 / 6 - a**5 * t**4 / 120
assert margin_y > 0
print("lower bound for the normalized sine difference", margin_y)
assert 1 - Q(77, 100) - Q(44, 200) == Q(1, 100)
assert 1 - Q(44, 100) - Q(77, 200) == Q(7, 40)
assert 2 - (Q(77 + 44, 100) - 1) / 5 == Q(1958, 1000)
assert Q(3916, 1000) - 3 > Q(87, 100)
assert Q(3916, 1000) - 2 - 2 * Q(15, 100) > 1

for a, b, c, margin in [(846, 200, 0, 47), (912, 0, 200, 91)]:
    t = [Q(x, 1000) for x in (a, b, c, a + b, b + c, a + b + c)]
    p = [(3 - sum(v**e for v in t)) / d for e, d in [(2, 1), (4, -12), (6, 360)]]
    p.append(-Q(3, 20160))
    bound = p[0] + sum(min(0, p[k]) * Q(36, 25) ** k for k in range(1, 4))
    assert bound > Q(margin, 10000)
    print("small-pair endpoint", a, b, c, "margin >", Q(margin, 10000))

assert 3 * pi1 / 61 < Q(4, 25)
assert 1 - Q(4, 25) ** 2 / 12 > Q(399, 400)
target = Q(1028, 1000)


def vertex(i, t, c):
    r2 = Q(399, 400) - Q(8, 9) * (t * t - t * c + c * c)
    assert r2 > 0
    l, k = (
        (Q(17, 30) * t, Q(14, 15))
        if i == 1
        else (Q(79, 90) * t - Q(7, 45) * c, Q(7, 15))
    )
    assert target < l or (target - l) ** 2 < k * k * r2
    print("long-cycle bound", i, "at", t, c, "exceeds", target)


j = Q(173, 200)
for t, c in [(Q(1, 5), 0), (j, 0), (j, j / 4), (Q(1), Q(1, 4))]:
    vertex(1, t, c)
for t in (j, Q(1)):
    for c in (0, t / 4):
        vertex(2, t, c)
assert 60 * Q(28, 1000) - Q(1, 15) > Q(8, 5)
assert Q(3, 4) < Q(13, 15) ** 2
print("All displayed rational inequalities passed.")
