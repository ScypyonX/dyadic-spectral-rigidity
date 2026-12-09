#!/usr/bin/env python3
"""Exhaustive Arb certificates for monic irreducible dyadic degrees at κ ≤ 2."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json

from flint import acb, arb, ctx, fmpz_poly
import numpy as np


def polynomial(degree, constant, terms=()):
    values = [constant] + [0] * (degree - 1) + [1]
    for exponent, coefficient in terms:
        values[exponent] = coefficient
    return tuple(values)


def coefficient_candidates(degree, pruned_256=False):
    if pruned_256:
        # The analytic threshold-two reduction and the classified proper
        # dyadic cores leave only the two primitive tetranomial patterns.
        for constant in (1, -2, 2):
            yield polynomial(degree, constant)
        yield polynomial(degree, 1, [(degree // 2, -1)])
        for u, v in combinations(range(1, degree), 2):
            if (u + v) % 2:
                yield polynomial(degree, 1, [(u, 1), (v, 1)])
            elif u % 2 and u + v != degree:
                yield polynomial(degree, 1, [(u, 1), (v, -1)])
        return
    bound = Fraction(5) if degree == 16 else Fraction(9, 2)
    if not Fraction(4) ** (degree + 1) < bound ** (degree - 1):
        raise ValueError(f'No verified companion bound for degree {degree}')
    for constant in (-2, -1, 1, 2):
        budget = (bound - 1) * (bound - constant**2) / bound
        if not 0 < budget <= 4:
            raise ArithmeticError('Sparse enumeration requires an interior budget of at most four')
        for weight in range(4):
            if weight >= budget:
                break
            for support in combinations(range(1, degree), weight):
                for signs in product((-1, 1), repeat=weight):
                    # x -> -x is a unitary column sign change and preserves irreducibility.
                    odd = next((sign for i, sign in zip(support, signs) if i % 2), 1)
                    if odd == 1:
                        yield polynomial(degree, constant, zip(support, signs))


def row_energy(radius, degree):
    # Monotonicity lets us evaluate only the two extreme radial endpoints.
    squared = radius**2
    result = arb(1)
    for _ in range(degree - 1):
        result = 1 + squared * result
    return result


def irreducible(poly):
    factors = poly.factor()[1]
    return len(factors) == 1 and factors[0][1] == 1


def sparse_root_bounds(coefficients):
    # Vectorized Newton iterates propose roots only. A Rouché certificate
    # around each rounded rational center independently proves existence.
    terms = [(j, c) for j, c in enumerate(coefficients) if c]
    n = len(coefficients) - 1
    directions = np.exp(2j * np.pi * (np.arange(n) + 0.13) / n)
    centers = np.concatenate((0.98 * directions, 1.02 * directions))
    with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
        for _ in range(18):
            value = sum(c * centers**j for j, c in terms)
            derivative = sum(j*c*centers**(j-1) for j, c in terms if j)
            centers -= value / derivative
        residual = abs(sum(c*centers**j for j, c in terms))
    centers = centers[np.isfinite(residual) & (residual < 1e-8)]
    if not len(centers):
        return None

    def certified_disk(center):
        denominator = 1 << 40
        point = acb(round(center.real*denominator), round(center.imag*denominator)) / denominator
        radius = arb(1) / (1 << 24)
        modulus = abs(point)
        value = sum(c*point**j for j, c in terms)
        derivative = sum(j*c*point**(j-1) for j, c in terms if j)
        boundary_modulus = modulus + radius
        majorant = sum(j*(j-1)*abs(c)*boundary_modulus**(j-2) for j, c in terms if j >= 2)
        if abs(value) + majorant*radius**2/2 < abs(derivative)*radius:
            return (modulus-radius).lower(), (modulus+radius).upper()
        return None

    outer = certified_disk(centers[abs(centers).argmax()])
    inner = certified_disk(centers[abs(centers).argmin()])
    return (outer[0], inner[1]) if outer and inner and outer[0] > 0 else None


def certify(degree, sparse_occurrence=False, pruned_256=False):
    known = {
        polynomial(degree, 1): 'cyclotomic',
        polynomial(degree, 1, [(degree // 2, -1)]): 'cyclotomic',
        polynomial(degree, -2): 'Eisenstein',
        polynomial(degree, 2): 'Eisenstein',
    }
    counts = Counter()
    remaining = []
    certificates = []
    smallest_row_margin = None
    for coefficients in coefficient_candidates(degree, pruned_256):
        counts['representatives'] += 1
        poly = fmpz_poly(list(coefficients))
        if coefficients in known:
            counts['closed_form'] += 1
            continue
        # ±1 are sufficient to cheaply eliminate many quadrinomials.
        if poly(1) == 0 or poly(-1) == 0:
            counts['reducible'] += 1
            continue
        if not pruned_256 and not irreducible(poly):
            counts['reducible'] += 1
            continue
        proposed = sparse_root_bounds(coefficients) if sparse_occurrence else None
        if proposed:
            radius_ratio = (row_energy(proposed[0], degree).lower() /
                            row_energy(proposed[1], degree).upper())
            if radius_ratio > 4:
                counts['rouche_row_witness'] += 1
                if smallest_row_margin is None or radius_ratio < smallest_row_margin:
                    smallest_row_margin = radius_ratio
                continue
        if pruned_256 and not irreducible(poly):
            counts['reducible'] += 1
            continue
        factors = poly.complex_roots()
        if len(factors) != degree or any(multiplicity != 1 for _, multiplicity in factors):
            counts['unresolved'] += 1
            remaining.append(coefficients)
            continue
        roots = [root for root, _ in factors]
        radii = [abs(root) for root in roots]
        largest_lower = max(radius.lower() for radius in radii)
        smallest_upper = min(radius.upper() for radius in radii)
        row_lower = (row_energy(largest_lower, degree).lower() /
                     row_energy(smallest_upper, degree).upper())
        if row_lower > 4:
            counts['row_witness'] += 1
            if smallest_row_margin is None or row_lower < smallest_row_margin:
                smallest_row_margin = row_lower
            continue
        approximate = np.array([complex(float(root.real.mid()), float(root.imag.mid()))
                                for root in roots])
        vandermonde = approximate[:, None] ** np.arange(degree)
        _, _, vh = np.linalg.svd(vandermonde)
        # Gram is real for a real polynomial. Choose the larger real or imaginary
        # component of the eigenvector, then round to an exact integer vector.
        def exact_direction(vector):
            part = max((vector.real, vector.imag), key=np.linalg.norm)
            return [int(round(value * (1 << 24))) for value in part]

        def rayleigh(vector):
            direction = exact_direction(vector)
            probe = fmpz_poly(direction)
            value = sum(abs(probe(root))**2 for root in roots)
            return value / sum(x*x for x in direction), direction

        upper_energy, high_direction = rayleigh(vh[0].conjugate())
        lower_energy, low_direction = rayleigh(vh[-1].conjugate())
        witness = upper_energy / lower_energy
        if witness > 4:
            counts['rayleigh_witness'] += 1
            scale = 1_000_000
            lower = (witness.lower() * scale).lower().floor().unique_fmpz()
            if lower is None:
                raise ArithmeticError('Could not encode the Arb lower endpoint as a rational')
            certificates.append({
                'coefficients': coefficients,
                'large_rayleigh_vector': high_direction,
                'small_rayleigh_vector': low_direction,
                'kappa_squared_lower': int(lower),
                'lower_denominator': scale,
            })
        else:
            counts['unresolved'] += 1
            remaining.append({'coefficients': coefficients, 'witness': str(witness)})
    if counts['closed_form'] != len(known):
        raise ArithmeticError('Enumeration did not contain all closed-form cases')
    return {
        'degree': degree, 'counts': counts, 'closed_form_coefficients': list(known),
        'analytic_pruning_at_degree_256': pruned_256,
        'row_witness_least_ratio_interval': str(smallest_row_margin),
        'rayleigh_certificates': certificates, 'unresolved': remaining,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('degrees', nargs='+', type=int)
    parser.add_argument('--sparse-roots', action='store_true',
                        help='try two verified local disks before isolating all roots')
    parser.add_argument('--pruned-256', action='store_true',
                        help='use the analytic reduction and certified smaller cores at degree 256')
    args = parser.parse_args()
    ctx.prec = 128
    if any(n < 16 or n & (n - 1) for n in args.degrees):
        parser.error('degrees must be powers of two greater than or equal to 16')
    if args.pruned_256 and args.degrees != [256]:
        parser.error('--pruned-256 is only valid for a single degree 256 search')
    for n in args.degrees:
        print(json.dumps(certify(n, args.sparse_roots, args.pruned_256), ensure_ascii=False), flush=True)
