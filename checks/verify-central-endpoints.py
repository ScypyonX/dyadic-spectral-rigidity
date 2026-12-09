#!/usr/bin/env python3
"""Verify the two central endpoint certificates with exact rational arithmetic."""

import argparse
from fractions import Fraction
from pathlib import Path
from runpy import run_path


MIN_DEGREE = 1 << 13
MIN_IDEAL_RATIO = Fraction(4032, 1000)
ENDPOINTS = (
    (-1, 1, 5, 2875, 619, 204, 97_630_279, 88_699_804, 382),
    (1, 2, 3, 2990, 617, 286, 92_267_239, 88_628_069, 369),
)


def find_origin_primitives():
    here = Path(__file__).resolve().parent
    script = "verify-shifted-origin-lines.py"
    candidates = [here / script]
    candidates.extend(parent / "stage-iii" / "geometry-proof" / script for parent in here.parents)
    return next((candidate for candidate in candidates if candidate.is_file()), None)


def verify_ideal_scales(origin):
    origin["check_pi"]()
    assert origin["PI_HI"] < Fraction(22, 7)
    assert 1 + 2 * origin["cos_pi"](Fraction(1, 9))[0] > Fraction(23, 8)
    for sign, k, l, so, ti, angle, xmin, ymin, norm_bound in ENDPOINTS:
        # The original ideal-zero calculation uses a larger band, b' <= 1/4.
        origin["check"](sign, k, l, 0, so, ti, angle)
        outer, inner = Fraction(so, 1000), Fraction(ti, 1000)
        scale = 10**8
        x_bounds = (Fraction(xmin, scale), Fraction(scale + 1, scale))
        y_bounds = (Fraction(ymin, scale), Fraction(scale + 1, scale))
        assert x_bounds[0] == origin["power_bounds"](inner, Fraction(k, 4 * l))[0]
        assert y_bounds[0] == origin["power_bounds"](inner, Fraction(1, 4))[0]

        cos_k = origin["cos_pi"](Fraction(k * angle, 180))[1]
        sign_index = (sign + 1) // 2
        cos_l = sign * origin["cos_pi"](Fraction(l * angle, 180))[sign_index]
        cos_gap = sign * origin["cos_pi"](Fraction((l - k) * angle, 180))[sign_index]
        for x in x_bounds:
            for y in y_bounds:
                norm_sq = 1 + x * x + y * y + 2 * (x * cos_k + y * cos_l + x * y * cos_gap)
                assert norm_sq < Fraction(norm_bound, 1000) < inner * inner

        log_outer = origin["log_bounds"](outer)
        log_inv_inner = origin["log_bounds"](1 / inner)
        assert (
            (outer * outer - 1) * log_inv_inner[0]
            > 5 * (1 - inner * inner) * log_outer[1]
        )
        assert (
            (inner**-2 - 1) * log_outer[0]
            > MIN_IDEAL_RATIO * (1 - outer**-2) * log_inv_inner[1]
        )

        bound_ab = (1 + Fraction(k, l)) / 8
        assert bound_ab <= Fraction(5, 24)
        assert inner - bound_ab > Fraction(2, 5)
        if (k, l) == (1, 5):
            assert inner - bound_ab > Fraction(7, 15)
        assert outer < 3 < Fraction(6, 5)**8
        assert outer - bound_ab * Fraction(6, 5) > Fraction(13, 5)
        assert inner + bound_ab**2 < 1
        assert outer + bound_ab**2 * Fraction(6, 5) < Fraction(31, 10)
        assert k + l <= 6
        assert log_inv_inner[1] < Fraction(1, 2)
        assert log_outer[1] + log_inv_inner[1] < Fraction(8, 5)
        assert inner / (1 - Fraction(1, 200)) < 1
        assert outer * (1 - Fraction(1, 900)) > 1
        # S/T < 5 < exp(3) implies 2*log(S/T) < 6.
        assert outer / inner < 5 < 1 + 3 + Fraction(9, 2)


def verify_rouche(degree, radius, derivative, curvature, phase_weight):
    remainder = curvature * radius**2 / (2 * (1 - radius))
    phase = phase_weight * Fraction(22, 7) / ((1 - radius) * degree)
    assert derivative * radius > remainder + phase


def verify_threshold_8192(degree):
    inner_radius = Fraction(1, 200)
    outer_radius = Fraction(1, 900)
    verify_rouche(degree, inner_radius, Fraction(7, 15), 1, 6)
    verify_rouche(degree, inner_radius, Fraction(2, 5), 1, 5)
    verify_rouche(degree, outer_radius, Fraction(13, 5), Fraction(31, 10), Fraction(36, 5))

    # e > 8/3 gives (log I)'(1/2) < 6/5 on the reciprocal outer side.
    assert 1 + 1 + Fraction(1, 2) + Fraction(1, 6) + Fraction(1, 24) > Fraction(8, 3)
    grid_loss = Fraction(16, 5 * degree)
    central = 5 * (1 - 2 * (inner_radius + outer_radius) - grid_loss)
    reciprocal = MIN_IDEAL_RATIO * (1 - Fraction(6, 5) * inner_radius - outer_radius - grid_loss)
    lower = min(central, reciprocal)
    assert lower > 4
    return lower


def verify_threshold(degree):
    if degree < 16384:
        return verify_threshold_8192(degree)
    inner_radius = Fraction(1, 340)
    outer_radius = Fraction(1, 1800)
    for radius, derivative, curvature, phase_weight in (
        (inner_radius, Fraction(2, 5), Fraction(1), Fraction(6)),
        (outer_radius, Fraction(13, 5), Fraction(31, 10), Fraction(36, 5)),
    ):
        verify_rouche(degree, radius, derivative, curvature, phase_weight)

    loss_lower = 1 - 2 * (inner_radius + outer_radius) - Fraction(6, degree)
    row_ratio_lower = MIN_IDEAL_RATIO * loss_lower
    assert row_ratio_lower > 4
    return row_ratio_lower


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=16384, help="first dyadic core degree")
    parser.add_argument("--origin-script", type=Path, default=find_origin_primitives())
    args = parser.parse_args()
    if args.degree < MIN_DEGREE or args.degree & (args.degree - 1):
        parser.error(f"--degree must be dyadic and at least {MIN_DEGREE}")
    if args.origin_script is None or not args.origin_script.is_file():
        parser.error("pass --origin-script pointing to verify-shifted-origin-lines.py")

    verify_ideal_scales(run_path(str(args.origin_script)))
    lower = verify_threshold(args.degree)
    print(f"Both orientations of the two end segments are certified for d >= {args.degree}.")
    print(f"Squared row-ratio lower bound: {lower} > 4.")


if __name__ == "__main__":
    main()
