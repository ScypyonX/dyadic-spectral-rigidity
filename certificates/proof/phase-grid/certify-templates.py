#!/usr/bin/env python3
"""Enclose zero phases and Rouché margins on a dyadic mesh with Arb."""

import argparse
from fractions import Fraction

from flint import arb, ctx


SCALE = 1 << 24
MESH = 256
RADII = (Fraction(17, 8), Fraction(9, 4), Fraction(12, 5),
         Fraction(13, 5), Fraction(14, 5), Fraction(29, 10))


def scalar(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def integer(value, mode):
    bound = getattr(value, mode)().unique_fmpz()
    if bound is None:
        raise ArithmeticError("Ambiguous interval rounding")
    return int(bound)


def clipped(value, low, high=None):
    lower = max(value.lower(), arb(low))
    upper = value.upper() if high is None else min(value.upper(), arb(high))
    assert lower <= upper
    return lower.union(upper)


def angle(value):
    # The geometry already implies a valid cosine. Clamp interval overhang.
    # union() may round beyond [-1,1], so use monotonicity on point bounds.
    lower = max(value.lower(), arb(-1))
    upper = min(value.upper(), arb(1))
    assert lower <= upper
    return upper.acos().union(lower.acos())


def sqrt_lower(value):
    return max(arb(0), value.lower()).sqrt()


def abs_lower(value):
    return max(arb(0), value.lower(), -value.upper())


def angle_bounds(value):
    return integer((SCALE * value).lower(), "floor"), integer((SCALE * value).upper(), "ceil")


def center_parameters(degree, probes):
    centers = []
    for radius in RADII:
        r = scalar(radius)
        logarithm = r.log()
        # A rational radius gives a strict bound for both root moduli.
        limit = logarithm - arb(2).log() * degree / (degree - 1)
        cap = integer((4096 * limit).lower(), "floor") - 1
        assert cap >= 4
        disks = []
        for numerator in (cap // 2, 3 * cap // 4, cap):
            rho = scalar(Fraction(numerator, 4096))
            assert (logarithm - rho) * (degree - 1) / degree > arb(2).log()
            exponential = rho.exp()
            disks.append((rho, 2 * rho + 1 - exponential, (rho - 1) * exponential + 1))
        # Increments are rational. Offset the grid to avoid tangencies.
        step = MESH // probes
        left = integer((MESH * (r - 1)).lower(), "ceil")
        right = integer((MESH * (r + 1)).upper(), "floor")
        for numerator in range(left + step // 2, right, step):
            d = scalar(Fraction(numerator, MESH))
            if not r - 1 < d < r + 1:
                continue
            cos_phi = (r * r - d * d - 1) / (2 * d)
            sin_phi = (1 - cos_phi * cos_phi).sqrt()
            phi = angle(cos_phi)
            theta = angle((d * d - 1 - r * r) / (2 * r))
            centers.append((logarithm, d, cos_phi, sin_phi, phi, theta, disks))
    return centers


def templates(a, b, centers, turns):
    entries = []
    delta = clipped(b - a, 0, 1)
    for logarithm, d, cos_phi, sin_phi, phi, theta, disks in centers:
        x, y = (logarithm * a).exp(), (logarithm * b).exp()
        if not y - x < d < x + y:
            continue
        t = (d * d + x * x - y * y) / (2 * d)
        p_square = x * x - t * t
        if not p_square > 0:
            continue
        p = p_square.sqrt()
        alpha, beta = angle(t / x), angle((d - t) / y)
        real_lower = abs_lower(cos_phi + (1 - b) * d + delta * t)
        remainder = x * a * (1 - a) + y * b * (1 - b)
        side_disks = []
        for rho, lead, error in disks:
            height = 2 * (logarithm + rho)
            lip = ((a * height).exp() + (b * height).exp()).sqrt()
            side_disks.append((lead, error, lip))
        for side in (-1, 1):
            imag_lower = abs_lower(sin_phi - side * delta * p)
            derivative = sqrt_lower(real_lower * real_lower + imag_lower * imag_lower)
            tolerance = max(integer((SCALE * (derivative * lead - remainder * error)
                                     / (turns * lip)).lower(), "floor")
                            for lead, error, lip in side_disks)
            if tolerance > 0:
                phase_a = angle_bounds((phi + side * alpha) / turns)
                phase_b = angle_bounds((phi - side * beta) / turns)
                phase_n = angle_bounds(theta / turns)
                entries.append((*phase_a, *phase_b, *phase_n, tolerance))
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=int, default=64)
    parser.add_argument("--degree", type=int, default=1 << 19)
    parser.add_argument("--probes", type=int, default=8)
    args = parser.parse_args()
    m, n = args.mesh, args.degree
    if not 1 <= m <= 8192 or m & (m - 1):
        parser.error("mesh must be a power of two in [1,8192]")
    if not 32768 <= n <= (1 << 25) or n & (n - 1):
        parser.error("degree must be a power of two in [32768,33554432]")
    if not 1 <= args.probes <= MESH // 2 or MESH % args.probes:
        parser.error("probes must divide 256 and be in [1,128]")
    ctx.prec = 128
    centers = center_parameters(n, args.probes)
    turns = 2 * arb.pi()
    print(m, n, SCALE)
    ranges = [scalar(Fraction(2 * i + 1, 2 * m)) + arb(0, scalar(Fraction(1, 2 * m)))
              for i in range(m)]
    for i, a in enumerate(ranges):
        for j in range(i, m):
            entries = templates(a, ranges[j], centers, turns)
            print(i, j, len(entries))
            for entry in entries:
                print(*entry)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
