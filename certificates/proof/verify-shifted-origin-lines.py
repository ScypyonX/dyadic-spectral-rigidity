#!/usr/bin/env python3
"""Verify the asymmetric annular witnesses using rational arithmetic."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


POSITIVE = {
    (1, 6): (99, 160), (1, 4): (150, 150), (1, 2): (121, 238),
    (2, 7): (120, 241), (2, 5): (313, 100), (2, 3): (286, 286),
    (3, 4): (207, 308), (4, 7): (326, 33), (4, 5): (240, 240),
    (5, 8): (166, 331), (5, 6): (261, 262),
}
# Triples are (outer scale in thousandths, inner scale in thousandths, angle in degrees).
OPPOSITE = {
    (1, 5): ((2875, 621, 204), (3100, 630, 156)),
    (1, 3): ((2490, 552, 220), (2800, 593, 221)),
    (3, 7): ((2900, 606, 197), (3200, 642, 163)),
    (3, 5): ((2800, 593, 157), (3100, 630, 158)),
    (5, 7): ((2900, 606, 316), (3200, 642, 316)),
}
PI_LO = F(3141592653589793, 10**15)
PI_HI = PI_LO + F(1, 10**15)


def atan_bounds(x, terms=14):
    value = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(terms))
    return value, value + x**(2*terms+1) / (2*terms+1)


def check_pi():
    a_lo, a_hi = atan_bounds(F(1, 5))
    b_lo, b_hi = atan_bounds(F(1, 239))
    assert PI_LO < 16*a_lo - 4*b_hi
    assert 16*a_hi - 4*b_lo < PI_HI


def cos_series(x, terms=18):
    term = value = F(1)
    for j in range(1, terms):
        term *= -x*x / ((2*j-1)*(2*j))
        value += term
    # The remaining terms alternate with decreasing absolute value.
    return value, value - term*x*x / ((2*terms-1)*(2*terms))


def cos_pi(angle):
    a = min(angle % 2, -angle % 2)
    # The derivative of cosine has absolute value at most one.
    low, high = cos_series(a*PI_LO)
    return low - a*(PI_HI-PI_LO), high + a*(PI_HI-PI_LO)


def power_bounds(base, exponent):
    scale = 10**8
    lo, hi = 0, 4*scale
    target = base**exponent.numerator
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if F(mid, scale)**exponent.denominator <= target:
            lo = mid
        else:
            hi = mid
    return F(lo, scale), F(hi, scale)


def log_bounds(x, terms=32):
    t = (x - 1) / (x + 1)
    assert 0 < t < 1
    lo = 2*sum(t**(2*j+1) / (2*j+1) for j in range(terms))
    hi = lo + 2*t**(2*terms+1) / ((2*terms+1)*(1-t*t))
    return lo, hi


def check(sign, k, l, band, s, t, degrees):
    b_min, b_max = (F(0), F(1, 4)) if band == 0 else (F(1, 4), F(1))
    a_min, a_max = F(k, l)*b_min, F(k, l)*b_max
    s, t = F(s, 1000), F(t, 1000)
    if sign == -1 and (k, l, band) == (1, 5, 0):
        outer_low = 1 + 2*cos_pi(F(1, 9))[0]
    else:
        projection = F(1) if sign == 1 else cos_pi(F(1, l))[0]
        outer_low = 1 + projection*power_bounds(s, a_min)[0] + power_bounds(s, b_min)[0]
    assert outer_low > s
    x_bounds = power_bounds(t, a_max)[0], power_bounds(t, a_min)[1]
    y_bounds = power_bounds(t, b_max)[0], power_bounds(t, b_min)[1]
    ak, bk = cos_pi(F(k*degrees, 180)), cos_pi(F(l*degrees, 180))
    ab = cos_pi(F((l-k)*degrees, 180))
    ck, cl, ckl = ak[1], sign*bk[(sign+1)//2], sign*ab[(sign+1)//2]
    for x in x_bounds:
        for y in y_bounds:
            norm_squared = 1 + x*x + y*y + 2*x*ck + 2*y*cl + 2*x*y*ckl
            assert norm_squared < t*t, (sign, k, l, band)
    log_s_lower = log_bounds(s)[0]
    log_inv_t_upper = log_bounds(1/t)[1]
    assert (t**(-2)-1)*log_s_lower > F(401, 100)*(1-s**(-2))*log_inv_t_upper


def main():
    check_pi()
    covered = set()
    for (k, l), angles in POSITIVE.items():
        for band, (s, t, angle) in enumerate(zip((2990, 3350), (617, 660), angles)):
            check(1, k, l, band, s, t, angle)
        covered.add(("positive", (k, -l, k-l)))
    for (k, l), cases in OPPOSITE.items():
        for band, (s, t, angle) in enumerate(cases):
            check(-1, k, l, band, s, t, angle)
        covered.add(("opposite", (k, -l, k-l)))
    script = Path(__file__).with_name("count-shifted-lines.py")
    candidate_lines = run_path(str(script))["candidate_lines"]
    actual = {(sign, line) for sign, line in candidate_lines()
              if line[2] == line[0] + line[1]}
    assert actual <= covered
    print(f"Verified the annular inequalities on {len(covered)} lines, covering all remaining ell = S cases.")


if __name__ == "__main__":
    main()
