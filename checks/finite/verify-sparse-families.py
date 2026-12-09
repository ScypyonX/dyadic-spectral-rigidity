#!/usr/bin/env python3
"""Arb check of the sparse families that Section 3 removes by hand.

For a dyadic core degree d the coefficient bound leaves, besides the two
tetranomial families (3)-(4) handled by verify-arb.c, three families that the
manuscript excludes analytically:

  trinomials      Y^d + Y^u + delta,            u odd, delta = +1 or -1
  complementary   Y^d + Y^u - Y^(d-u) + 1,      u odd, u < d/2
  constant -1     Y^d + Y^u + Y^v - 1,          u < v, both odd

For every member this program certifies an outer root radius R and an inner
root radius rho and checks S_d(R) > 4 S_d(rho), S_d(t) = sum_{j<d} t^(2j).
By the residue-zero block of Lemma 2 this excludes the polynomial and every
power substitution of it.  It also tests the constants quoted in Section 3.

Acceptance uses Arb only.  Floating point proposes centres; a proposal that
is poor can only make a test fail.  The remaining sign and parity patterns
have a root at 1 or -1; `sign_patterns` enumerates them exactly.

The check is finite.  It is a redundancy for the degrees given on the command
line and does not replace the analytic arguments for larger degrees.
"""

import argparse
import json
from math import inf, nextafter
from multiprocessing import Pool
import os
from pathlib import Path
from time import perf_counter

from flint import acb, arb, ctx
import numpy as np


PREC = 192
RADIUS_LOG2 = -40
START_SCALES = (-2.0, -1.0, 0.0, 1.0, 2.0)


def radius():
    return arb(1) / (1 << -RADIUS_LOG2)


def newton(interior, constant, n, z, rounds):
    """Floating-point Newton steps for Y^n + sum c Y^k + constant."""
    with np.errstate(all="ignore"):
        for _ in range(rounds):
            log = np.log(z)
            top = np.exp(n * log)
            value = top + constant
            slope = n * top
            for k, c in interior:
                term = c * np.exp(k * log)
                value = value + term
                slope = slope + k * term
            z = z * (1 - value / slope)
        log = np.log(z)
        value = np.exp(n * log) + constant
        for k, c in interior:
            value = value + c * np.exp(k * log)
    return z, abs(value)


def propose(interior, constant, n):
    """Approximate roots of largest and smallest modulus, or None."""
    circle = np.exp(1j * np.pi * np.arange(2 * n) / n)
    starts = np.concatenate([np.exp(scale / n) * circle for scale in START_SCALES])
    z, residual = newton(interior, constant, n, starts, 12)
    keep = np.isfinite(residual) & (residual < 1e-6)
    if not keep.any():
        return None
    z = z[keep]
    moduli = abs(z)
    return complex(z[moduli.argmax()]), complex(z[moduli.argmin()])


def value_and_slope(terms, z):
    """Return P(z) and z P'(z) as acb enclosures."""
    value, slope = acb(0), acb(0)
    for k, c in terms:
        if k == 0:
            value += c
        else:
            term = c * z**k
            value += term
            slope += k * term
    return value, slope


def polish(terms, z):
    """Newton steps on midpoints; the result is only a better proposal."""
    point = acb(z.real, z.imag)
    for _ in range(3):
        value, slope = value_and_slope(terms, point)
        step = point * value / slope
        if not step.is_finite():
            break
        point = (point - step).mid()
    return complex(float(point.real), float(point.imag))


def disk(terms, center):
    """Certified bounds |z0| - r and |z0| + r for a root of P in the disk.

    On |z - z0| = r Taylor's formula gives
    |P(z) - P'(z0)(z - z0)| <= |P(z0)| + r^2 sup|P''| / 2, so the inequality
    below is Rouche's hypothesis against the linear function P'(z0)(z - z0).
    """
    r = radius()
    z = acb(center.real, center.imag)
    modulus = abs(z)
    value, slope = value_and_slope(terms, z)
    largest = modulus + r
    curvature = sum(k * (k - 1) * abs(c) * largest**(k - 2) for k, c in terms if k >= 2)
    if abs(value) + curvature * r * r / 2 < abs(slope) / modulus * r:
        return (modulus - r).lower(), (modulus + r).upper()
    return None


def energy(t, n):
    square = t * t
    difference = square - 1
    assert not difference.contains(0)
    return (square**n - 1) / difference


def certify(terms, n):
    """Outer lower bound, inner upper bound and the row ratio lower bound."""
    interior = [(k, c) for k, c in terms if 0 < k < n]
    proposal = propose(interior, terms[0][1], n)
    if proposal is None:
        return None
    outer = disk(terms, polish(terms, proposal[0]))
    inner = disk(terms, polish(terms, proposal[1]))
    if outer is None or inner is None or not (inner[1] < 1 and outer[0] > 1):
        return None
    ratio = energy(outer[0], n) / energy(inner[1], n)
    return outer[0], inner[1], ratio, proposal


TESTS = {
    "trinomials": {
        "outer_power_above_2": lambda outer, inverse_inner, side: outer > 2,
        "inner_power_below_1/2": lambda outer, inverse_inner, side: inverse_inner > 2,
        "one_side_beyond_25/12": lambda outer, inverse_inner, side:
            (outer if side == "outer" else inverse_inner) > arb(25) / 12,
    },
    "complementary": {
        "outer_power_above_12/5": lambda outer, inverse_inner, side: outer > arb(12) / 5,
        "inner_power_below_5/12": lambda outer, inverse_inner, side: inverse_inner > arb(12) / 5,
    },
}


def members(family, n):
    """Yield (label, terms, side on which Section 3 claims the stronger constant)."""
    if family == "trinomials":
        for delta in (1, -1):
            for u in range(1, n, 2):
                yield [u, delta], ((0, delta), (u, 1), (n, 1)), "outer" if 2 * u > n else "inner"
    else:
        for u in range(1, n // 2, 2):
            yield [u, n - u], ((0, 1), (u, 1), (n - u, -1), (n, 1)), None


def start_worker():
    ctx.prec = PREC


def binary64_lower(value):
    """Export a lower endpoint without rounding it upwards."""
    lower = value.lower()
    rounded = float(lower)
    return nextafter(rounded, -inf) if arb(rounded) > lower else rounded


def check_member(job):
    """All decisions are taken here in Arb; the floats returned are for the report."""
    family, n, label, terms, side = job
    result = certify(terms, n)
    if result is None or not result[2] > 4:
        return {"label": label, "excluded": False}
    outer, inner, ratio, _ = result
    outer_power, inverse_inner_power = outer**n, 1 / inner**n
    return {"label": label, "excluded": True, "ratio": binary64_lower(ratio),
            "outer_power": binary64_lower(outer_power),
            "inverse_inner_power": binary64_lower(inverse_inner_power),
            "tests": {name: bool(test(outer_power, inverse_inner_power, side))
                      for name, test in TESTS[family].items()}}


def sparse_family(pool, family, n):
    jobs = [(family, n, *member) for member in members(family, n)]
    rows = pool.map(check_member, jobs, chunksize=max(1, len(jobs) // (8 * pool._processes)))
    passed = [row for row in rows if row["excluded"]]

    def least(key):
        if not passed:
            return None
        row = min(passed, key=lambda item: item[key])
        return {"approximate_lower_bound": row[key], "at": row["label"]}

    return {"members": len(rows), "excluded": len(passed),
            "failed": [row["label"] for row in rows if not row["excluded"]],
            "least_squared_row_ratio": least("ratio"),
            "least_outer_radius_power_d": least("outer_power"),
            "least_inverse_inner_radius_power_d": least("inverse_inner_power"),
            "section_3_constants_confirmed": {name: len(passed) == len(rows)
                                              and all(row["tests"][name] for row in passed)
                                              for name in TESTS[family]}}


def constant_minus_one(n):
    """Real roots of Y^n + Y^u + Y^v - 1 for all odd u < v.

    With y0 >= 3^(1/n) and 0 < y1 <= 3^(-1/n), the polynomial is negative at
    -y0 and positive at y1, while it is positive at -infinity and equals -1 at
    zero.  Hence it has real roots below -y0 and inside (0, y1).
    """
    root = (arb(3).log() / n).exp()
    y0, y1 = root.upper(), (1 / root).lower()
    assert y0 > 1 and 0 < y1 < 1
    outer_powers, inner_powers = [y0], [y1]
    for _ in range(n // 2 - 1):
        outer_powers.append(outer_powers[-1] * y0 * y0)
        inner_powers.append(inner_powers[-1] * y1 * y1)
    outer_base = [outer_powers[-1] * y0 - 1 - p for p in outer_powers]
    inner_base = [inner_powers[-1] * y1 - 1 + p for p in inner_powers]
    count, failed = 0, []
    for i in range(n // 2):
        tail = range(i + 1, n // 2)
        count += len(tail)
        negative, positive = outer_base[i], inner_base[i]
        if not (all(negative - outer_powers[j] < 0 for j in tail)
                and all(positive + inner_powers[j] > 0 for j in tail)):
            failed.append(2 * i + 1)
    assert count == (n // 2) * (n // 2 - 1) // 2
    ratio = energy(y0, n) / energy(y1, n)
    margin_outer = -(outer_base[0] - outer_powers[1])
    margin_inner = inner_base[-2] + inner_powers[-1]
    return {"members": count, "excluded": count if not failed and ratio > 4 else 0,
            "failed_first_exponents": failed,
            "squared_row_ratio_lower_bound": binary64_lower(ratio),
            "least_sign_margin_at_minus_y0": binary64_lower(margin_outer),
            "least_sign_margin_at_y1": binary64_lower(margin_inner)}


def sign_patterns():
    """Classify every sign and parity pattern of a primitive tetranomial.

    The degree is even and at least one interior exponent is odd.  Y -> -Y
    changes the sign of the odd interior terms only.
    """
    table = {}
    for constant in (1, -1):
        for parity in ((1, 0), (0, 1), (1, 1)):
            for signs in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                at_one = 1 + sum(signs) + constant
                at_minus_one = 1 + sum(s * (-1)**p for s, p in zip(signs, parity)) + constant
                key = f"constant {constant:+d}, parities {parity}, signs {signs}"
                if at_one == 0 or at_minus_one == 0:
                    table[key] = "root at 1 or -1"
                    continue
                flipped = tuple(-s if p else s for s, p in zip(signs, parity))
                normal = max(signs, flipped)
                if constant == 1 and sum(parity) == 1:
                    assert normal == (1, 1)
                    table[key] = "family (3)"
                elif constant == 1:
                    assert sorted(normal) == [-1, 1]
                    table[key] = "family (4) or complementary"
                else:
                    assert parity == (1, 1) and normal == (1, 1)
                    table[key] = "constant -1"
    return table


def run(pool, n):
    ctx.prec = PREC
    assert (acb(-3)**5 + 243).contains(0) and (arb(-3)**5 + 243).contains(0)
    start = perf_counter()
    result = {"degree": n, "precision_bits": PREC, "disk_radius_log2": RADIUS_LOG2,
              "trinomials": sparse_family(pool, "trinomials", n),
              "complementary": sparse_family(pool, "complementary", n),
              "constant_minus_one": constant_minus_one(n)}
    result["all_excluded"] = all(result[key]["members"] == result[key]["excluded"]
                                 for key in ("trinomials", "complementary", "constant_minus_one"))
    result["seconds"] = round(perf_counter() - start, 2)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("degrees", type=int, nargs="+")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    args = parser.parse_args()
    if any(n < 128 or n & (n - 1) for n in args.degrees) or args.workers < 1:
        parser.error("degrees must be dyadic and at least 128, the range of the trinomial argument")
    patterns = sign_patterns()
    if args.output:
        args.output.mkdir(parents=True)
        (args.output / "sign-patterns.json").write_text(json.dumps(patterns, indent=2) + "\n")
    ok = True
    with Pool(args.workers, initializer=start_worker) as pool:
        for n in args.degrees:
            row = run(pool, n)
            ok = ok and row["all_excluded"] and all(
                all(row[family]["section_3_constants_confirmed"].values()) for family in TESTS
            )
            if args.output:
                (args.output / f"sparse-{n}.json").write_text(json.dumps(row, indent=2) + "\n")
            print(json.dumps(row), flush=True)
    raise SystemExit(0 if ok else 1)
