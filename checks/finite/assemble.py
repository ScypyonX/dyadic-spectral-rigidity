#!/usr/bin/env python3
"""Check shard completeness and resolve native proposer misses in Arb or FLINT."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from flint import acb, arb, ctx, fmpz_poly
import numpy as np


SCALE = 1 << 44


@cache
def grids(n):
    circle = np.exp(2j * np.pi * (np.arange(n) + 0.13) / n)
    permutation = np.random.default_rng(20261208).permutation(n)
    return [(circle[permutation[:count]], 2) for count in (32, 96, 512, n)] + [(circle, 5)]


def suggest(terms, directions, magnitude):
    u, v, b, n = terms[1][0], terms[2][0], terms[2][1], terms[3][0]
    c = magnitude / n
    centers = np.concatenate((np.exp(-c) * directions, np.exp(c) * directions))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for _ in range(16):
            a, z, d = centers**u, b * centers**v, centers**n
            centers *= 1 - (1 + a + z + d) / (u * a + v * z + n * d)
        residual = abs(1 + centers**u + b * centers**v + centers**n)
    centers = centers[np.isfinite(residual) & (residual < 1e-8)]
    if not len(centers):
        return ()
    moduli = abs(centers)
    return tuple((round(z.real * SCALE), round(z.imag * SCALE))
                 for z in (centers[moduli.argmax()], centers[moduli.argmin()]))


def disk(center, terms):
    z = acb(*center) / SCALE
    r = arb(1) / (1 << 25)
    modulus = abs(z)
    f = sum(c * z**k for k, c in terms)
    slope = sum(k * c * z**(k - 1) for k, c in terms if k)
    curvature = sum(k * (k - 1) * abs(c) * (modulus + r)**(k - 2) for k, c in terms if k > 1)
    if abs(f) + curvature * r**2 / 2 < abs(slope) * r:
        return (modulus - r).lower(), (modulus + r).upper()
    return None


def ratios(large, small, n):
    def energy(radius):
        squared = radius * radius
        return (squared**n - 1) / (squared - 1)

    return energy(large) / energy(small), energy(1 / small) / energy(1 / large)


def resolve(n, u, v, b):
    terms = ((0, 1), (u, 1), (v, b), (n, 1))
    for directions, magnitude in grids(n):
        centers = suggest(terms, directions, magnitude)
        if not centers:
            continue
        outer, inner = (disk(z, terms) for z in centers)
        if outer and inner and 0 < inner[1] < 1 < outer[0]:
            bounds = ratios(outer[0], inner[1], n)
            if all(x > 4 for x in bounds):
                return {"method": "arb_disks", "outer_inner_centers": centers, "ratio_arb": list(map(str, bounds))}
    coefficients = [0] * (n + 1)
    for k, c in terms:
        coefficients[k] = c
    polynomial = fmpz_poly(coefficients)
    factors = polynomial.factor()[1]
    if len(factors) != 1 or factors[0][1] != 1:
        return {"method": "exact_factorization", "factor_degrees_and_multiplicities": [(f.degree(), r) for f, r in factors]}
    roots = polynomial.complex_roots()
    assert len(roots) == n and all(mult == 1 for _, mult in roots)
    magnitudes = [abs(root) for root, _ in roots]
    bounds = ratios(max(x.lower() for x in magnitudes), min(x.upper() for x in magnitudes), n)
    if all(x > 4 for x in bounds):
        return {"method": "arb_all_roots", "ratio_arb": list(map(str, bounds))}
    raise ArithmeticError(f"Not certified at degree {n}: {u}, {v}, {b}. Ratios {bounds}")


def sign_for(n, u, v):
    assert 0 < u < v and u + v < n and ((u + v) % 2 or u % 2 == 1)
    return 1 if (u + v) % 2 else -1


def assemble(n, rows, manifest=None):
    assert rows and n >= 256 and not n & (n - 1)
    assert all(row["degree"] == n and row["shards"] == len(rows) and row["precision_bits"] == 128
               and row["limit"] == 0 and row["subset"] == (manifest is not None) for row in rows)
    assert sorted(row["shard"] for row in rows) == list(range(len(rows)))
    offsets = [0, 0]
    for u in range(1, n // 2):
        offsets.append(offsets[-1] + (n - 2 * u - 1 if u % 2 else n // 2 - u))
    expected_population = (3 * n * n // 8 - n) // 2
    assert offsets[-1] == expected_population
    if manifest is not None:
        assert len(rows) == 1 and len(manifest) == len(set(manifest)) and manifest == sorted(manifest)
        support_set = set(manifest)
        for u, v in manifest:
            sign_for(n, u, v)
        expected_population = len(manifest)
    counts = Counter()
    proofs = []
    seen = set()
    for row in rows:
        shard, shards = row["shard"], row["shards"]
        expected = (expected_population + shards - 1 - shard) // shards
        assert expected == row["expected_pairs"] == row["arb_certified_pairs"] + len(row["unresolved"])
        counts["arb_stream"] += row["arb_certified_pairs"]
        for u, v, b in row["unresolved"]:
            assert b == sign_for(n, u, v) and (u, v) not in seen
            seen.add((u, v))
            if manifest is None:
                offset = (v - u - 1) if u % 2 else (v - u - 1) // 2
                assert (offsets[u] + offset) % shards == shard
            else:
                assert (u, v) in support_set
            proof = resolve(n, u, v, b)
            proofs.append({"support": [u, v, b], **proof})
            counts[proof["method"]] += 1
    assert sum(counts.values()) == expected_population
    bounds = [float.fromhex(row["least_lower_hex"]) for row in rows if row["arb_certified_pairs"]]
    assert all(value > 4 for value in bounds)
    return {"degree": n, "pairs_in_supplied_population": expected_population, "complete_degree": manifest is None,
            "arb_precision_bits": ctx.prec, "dispositions": dict(counts), "orientations_excluded": 2 * expected_population,
            "least_native_proposal_arb_lower_hex": min(bounds).hex() if bounds else None, "fallback_proofs": proofs,
            "unresolved": 0}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degree", type=int)
    parser.add_argument("shards", type=Path, nargs="+")
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    ctx.prec = 128
    manifest = [tuple(map(int, row.split())) for row in args.manifest.read_text().splitlines()] if args.manifest else None
    print(json.dumps(assemble(args.degree, [json.loads(path.read_text()) for path in args.shards], manifest), indent=2))
