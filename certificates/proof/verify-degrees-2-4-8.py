#!/usr/bin/env python3
"""Exhaustively classify the non-lifted degrees 2, 4 and 8 at condition 2."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_poly
import numpy as np


OLD = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "certify-dyadic.py"))
irreducible = OLD["irreducible"]
row_energy = OLD["row_energy"]


def degree_two():
    # The discriminant analysis in degrees-2-4-8.md gives this finite range.
    accepted = []
    for b in range(-4, 5):
        for a in range(-1, 2):
            discriminant = a*a - 4*b
            if discriminant >= 0 and isqrt(discriminant)**2 == discriminant:
                continue
            diagonal = a*a - 2*b if discriminant > 0 else 2*b
            trace = 2 + diagonal
            det = 2*diagonal - a*a
            if 25*det >= 4*trace*trace:
                accepted.append(dict(coefficients=[b, a, 1],
                                     exact_equality=25*det == 4*trace*trace))
    return dict(degree=2, accepted=accepted)


def coefficient_vectors(size, budget):
    if size == 0:
        yield ()
        return
    limit = isqrt(budget)
    for value in range(-limit, limit+1):
        for rest in coefficient_vectors(size-1, budget-value*value):
            yield (value, *rest)


def candidates(degree):
    bound = {4: 11, 8: 6}[degree]
    assert 4**(degree+1) < bound**(degree-1)
    c_max = isqrt(bound-1)
    for constant in range(-c_max, c_max+1):
        if not constant:
            continue
        numerator = (bound-1)*(bound-constant**2)
        integer_budget = (numerator-1)//bound
        for vector in coefficient_vectors(degree-1, integer_budget):
            first_odd = next((value for value in vector[::2] if value), 1)
            if first_odd > 0:
                yield (constant, *vector, 1)


def gram_matrix(roots):
    n = len(roots)
    powers = [[root**j for j in range(n)] for root in roots]
    result = [[arb(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            entry = sum((row[i].conjugate()*row[j]).real for row in powers)
            result[i][j] = result[j][i] = entry
    return result


def strictly_positive_definite(matrix):
    # Unpivoted LDL by Schur complements. Every exact pivot is enclosed.
    for i, row in enumerate(matrix):
        pivot = row[i]
        if not pivot > 0:
            return False
        for j in range(i+1, len(matrix)):
            multiplier = row[j]/pivot
            for k in range(j, len(matrix)):
                matrix[j][k] -= multiplier*row[k]
    return True


def inclusion(gram, eigenvalues):
    lower, upper = eigenvalues[0], eigenvalues[-1]/4
    if lower <= upper:
        return None
    midpoint = float((lower+upper)/2)
    n = len(gram)
    for bits in (8, 16, 24, 32, 40, 48):
        denominator = 1 << bits
        numerator = round(midpoint*denominator)
        threshold = arb(numerator)/denominator
        lower_shift = [[gram[i][j]-(threshold if i == j else 0)
                        for j in range(n)] for i in range(n)]
        upper_shift = [[-gram[i][j]+(4*threshold if i == j else 0)
                        for j in range(n)] for i in range(n)]
        if strictly_positive_definite(lower_shift) and strictly_positive_definite(upper_shift):
            return Fraction(numerator, denominator)
    return None


def exact_rayleigh(gram, vector):
    direction = [round(float(value)*(1 << 24)) for value in vector]
    norm = sum(value*value for value in direction)
    n = len(direction)
    value = sum(gram[i][j]*direction[i]*direction[j]
                for i in range(n) for j in range(n))
    return value/norm


def classify(poly, coefficients, degree):
    for precision in (128, 256, 512):
        ctx.prec = precision
        factors = poly.complex_roots()
        assert len(factors) == degree and all(m == 1 for _, m in factors)
        roots = [root for root, _ in factors]
        radii = [abs(root) for root in roots]
        big = max(radius.lower() for radius in radii)
        small = min(radius.upper() for radius in radii)
        if row_energy(big, degree) > 4*row_energy(small, degree):
            return "row_exclusion", None
        gram = gram_matrix(roots)
        approximate = np.array([[float(value.mid()) for value in row] for row in gram])
        values, vectors = np.linalg.eigh(approximate)
        numerator = exact_rayleigh(gram, vectors[:, -1])
        denominator = exact_rayleigh(gram, vectors[:, 0])
        if numerator > 4*denominator:
            return "rayleigh_exclusion", None
        threshold = inclusion(gram, values)
        if threshold is not None:
            return "strict_inclusion", dict(coefficients=coefficients, shift=str(threshold))
    return "unresolved", coefficients


def classify_degree(degree):
    counts = Counter()
    accepted, unresolved = [], []
    for coefficients in candidates(degree):
        counts["representatives"] += 1
        poly = fmpz_poly(list(coefficients))
        if not irreducible(poly):
            counts["reducible"] += 1
            continue
        outcome, data = classify(poly, coefficients, degree)
        counts[outcome] += 1
        if outcome == "strict_inclusion":
            accepted.append(data)
        elif outcome == "unresolved":
            unresolved.append(data)
    return dict(degree=degree, counts=counts, accepted=accepted, unresolved=unresolved)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", nargs="*", type=int, choices=(2, 4, 8), default=None)
    args = parser.parse_args()
    for degree in args.degrees or (2, 4, 8):
        result = degree_two() if degree == 2 else classify_degree(degree)
        print(json.dumps(result), flush=True)
        if result.get("unresolved"):
            raise RuntimeError(f"Unresolved representatives at degree {degree}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
