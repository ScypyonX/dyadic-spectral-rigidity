#!/usr/bin/env python3
"""Use adaptive intervals and asymmetric row norms for uncovered relations."""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


BASE = run_path(str(Path(__file__).with_name("certify-templates.py")))
scalar = BASE["scalar"]
angle = BASE["angle"]
abs_lower = BASE["abs_lower"]
SCALE = BASE["SCALE"]
RADII = (F(17, 16), F(9, 8), F(5, 4), F(3, 2), F(7, 4), F(2), F(17, 8),
         F(9, 4), F(12, 5), F(13, 5), F(14, 5), F(29, 10), F(3), F(25, 8),
         F(13, 4), F(17, 5), F(18, 5), F(15, 4), F(4), F(17, 4), F(9, 2), F(5))


def bounds(lo, hi):
    return scalar((hi + lo) / 2) + arb(0, scalar((hi - lo) / 2).upper())


def weights(height):
    return (2 * height).expm1() / (2 * height)


def prepare(n, probes):
    families = []
    for r_value in RADII:
        r = scalar(r_value)
        logarithm = r.log()
        disks = {}
        for base in (1, 2, F(13, 4)):
            if r_value <= base:
                continue
            limit = (logarithm - scalar(base).log()).lower()
            cap = BASE["integer"]((4096 * limit).lower(), "floor") - 1
            for numerator in (cap // 8, cap // 4, cap // 2, 3 * cap // 4, cap):
                if numerator <= 0 or numerator in disks:
                    continue
                rho = scalar(F(numerator, 4096))
                height = logarithm - rho
                erho = rho.exp()
                lead = 2 * rho + 1 - erho
                if not lead > 0 or not height > 0:
                    continue
                slack = (2 * height / n).exp()
                lower = (weights(height) / slack).lower()
                upper = (weights(-height) * slack).upper()
                disks[numerator] = (2 * (logarithm + rho), lead,
                                    (rho - 1) * erho + 1, lower, upper)
        centers = []
        for k in range(probes):
            d = scalar(r_value - 1 + F(2 * k + 1, probes))
            c = (r * r - d * d - 1) / (2 * d)
            s = (1 - c * c).sqrt()
            phi, theta = angle(c), angle((d * d - 1 - r * r) / (2 * r))
            centers.append((d, c, s, phi, theta))
        families.append((logarithm, centers, [disks[k] for k in sorted(disks)]))
    return families


def reciprocal(line):
    p, q, ell = line
    r = q, p, p + q - ell
    return tuple(-value for value in r) if q < 0 else r


def endpoints(line):
    p, q, ell = line
    if q == 0:
        a = F(ell, p)
        return (a, a), (a, F(1))
    cuts = [(F(0), F(ell, q))]
    if p:
        cuts.append((F(ell - q, p), F(1)))
    if p + q:
        cuts.append((F(ell, p + q),) * 2)
    if not p:
        cuts.append((F(ell, q),) * 2)
    feasible = sorted({(a, b) for a, b in cuts if 0 <= a <= b <= 1})
    assert len(feasible) == 2, (line, feasible)
    return tuple(feasible)


def patterns(line, a, b, minimum_degree, families):
    p, q, ell = line
    g = gcd(p, q)
    negative = (p // g) % 2 == (q // g) % 2 == 1
    turns = 2 * arb.pi()
    length = arb(p * p + q * q).sqrt()
    delta = BASE["clipped"](b - a, 0, 1)
    best_lower, best_upper = arb(1), arb(1)
    shift = scalar(F(q, 2)) if negative else arb(0)
    for logarithm, centers, disks in reversed(families):
        x, y = (logarithm * a).exp(), (logarithm * b).exp()
        remainder = x * a * (1 - a) + y * b * (1 - b)
        caps = [
            (lead, remainder * error, turns * ((a * height).exp() + (b * height).exp()).sqrt(),
             lower, upper)
            for height, lead, error, lower, upper in disks
            if lower > best_lower
        ]
        if not caps:
            continue
        for d, c, s, phi, theta in centers:
            if not y - x < d < x + y:
                continue
            t = (d * d + x * x - y * y) / (2 * d)
            square = x * x - t * t
            if not square > 0:
                continue
            u = square.sqrt()
            real = abs_lower(c + (1 - b) * d + delta * t)
            alpha, beta = angle(t / x), angle((d - t) / y)
            mean = ((p + q) * phi + ell * theta) / turns - shift
            spread = (p * alpha - q * beta) / turns
            for side in (-1, 1):
                phase = mean + side * spread
                nearest = BASE["integer"]((phase.mid() + scalar(F(1, 2))).lower(), "floor")
                distance = abs(phase - nearest).upper() / length
                grid = length / (2 * minimum_degree)
                total = (distance * distance + grid * grid).sqrt().upper()
                imag = abs_lower(s - side * delta * u)
                derivative = BASE["sqrt_lower"](real * real + imag * imag)
                for lead, remainder_bound, lip, lower, upper in caps:
                    if lower > best_lower and derivative * lead - remainder_bound > total * lip:
                        best_lower, best_upper = lower, upper
                        break
                if best_lower > 4:
                    return best_lower, best_upper
        if best_lower > 1:
            # Every subsequent family uses a strictly smaller central radius.
            if not weights(logarithm).upper() > best_lower:
                break
    return best_lower, best_upper


def cover(line, degree, probes, depth_limit, trim_certified_central):
    start, end = endpoints(line)
    if trim_certified_central and line in ((1, -5, -4), (2, -3, -1)):
        # The reciprocal central polynomial has B = 1-A; its range
        # B <= 1/8 is handled by the separate endpoint certificate.
        p, q, ell = line
        a = F(7, 8)
        end = a, (ell - p * a) / q
    other = reciprocal(line)
    families = family_for(degree, probes)
    stack = [(start, end, 0)]
    accepted = 0
    while stack:
        (a0, b0), (a1, b1), depth = stack.pop()
        a, b = bounds(min(a0, a1), max(a0, a1)), bounds(min(b0, b1), max(b0, b1))
        lower, upper = patterns(line, a, b, degree, families)
        c, d = bounds(1 - max(b0, b1), 1 - min(b0, b1)), bounds(1 - max(a0, a1), 1 - min(a0, a1))
        reverse_lower, reverse_upper = patterns(other, c, d, degree, families)
        if lower > 4 * reverse_upper and reverse_lower > 4 * upper:
            accepted += 1
            continue
        if depth == depth_limit:
            return accepted, ((a0, b0), (a1, b1))
        middle = (a0 + a1) / 2, (b0 + b1) / 2
        stack.extend([(middle, (a1, b1), depth + 1), ((a0, b0), middle, depth + 1)])
    return accepted, None


family_for = cache(prepare)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("remaining", type=Path)
    parser.add_argument("--degree", type=int, default=262144)
    parser.add_argument("--probes", type=int, default=16)
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--trim-certified-central", action="store_true")
    args = parser.parse_args()
    if args.degree < 32768 or args.degree & (args.degree - 1) or args.probes <= 0 or args.depth < 0:
        parser.error("degree must be dyadic and at least 32768; probes and depth must be valid")
    if args.trim_certified_central and args.degree < (1 << 18):
        parser.error("the endpoint certificate requires degree at least 262144")
    ctx.prec = 128
    lines = [tuple(map(int, row.split()[:3])) for row in args.remaining.read_text().splitlines()]
    summary = Counter()
    seen = set()
    for line in lines:
        representative = min(line, reciprocal(line))
        if representative in seen:
            continue
        seen.add(representative)
        accepted, remaining = cover(representative, args.degree, args.probes, args.depth,
                                    args.trim_certified_central)
        outcome = "remaining" if remaining else "certified"
        summary[outcome] += 1
        summary["boxes"] += accepted
        coordinates = [] if remaining is None else [str(value) for point in remaining for value in point]
        print(outcome, *representative, accepted, *coordinates, flush=True)
    print(dict(summary))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
