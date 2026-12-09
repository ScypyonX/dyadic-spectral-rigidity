#!/usr/bin/env python3
"""Certify a phase tolerance uniformly over the normalized support triangle."""

from fractions import Fraction

from flint import arb, ctx


R = Fraction(29, 10)
RHO = Fraction(73, 200)
TOLERANCE = Fraction(61, 1250)


def number(x):
    x = Fraction(x)
    return arb(x.numerator)/x.denominator


def interval(lo, hi):
    return number((lo+hi)/2) + arb(0, number((hi-lo)/2).upper())


def certify_domain():
    log_r = number(R).log()
    rho = number(RHO)
    cos = number((R*R-5)/4)
    sin = (1-cos*cos).sqrt()
    linear = 2*rho+1-rho.exp()
    remainder = (rho-1)*rho.exp()+1
    tolerance = number(TOLERANCE)
    cells = [(Fraction(0), Fraction(1), Fraction(0), Fraction(1), 0)]
    passed, deepest = 0, 0
    while cells:
        alo, ahi, blo, bhi, depth = cells.pop()
        if alo > bhi:
            continue
        a, b = interval(alo, ahi), interval(blo, bhi)
        x, y = (a*log_r).exp(), (b*log_r).exp()
        t = (4+x*x-y*y)/4
        p_square = (x*x-t*t).lower()
        p_lower = p_square.sqrt().lower() if p_square > 0 else arb(0)
        g_lower = number(max(Fraction(0), blo-ahi)).lower()
        re = abs(cos+2*(1-b)+(b-a)*t)
        im = sin+g_lower*p_lower
        derivative = (re*re+im*im).sqrt()
        margin = derivative*linear-(x*a*(1-a)+y*b*(1-b))*remainder
        perturbation = ((2*a*(log_r+rho)).exp()+(2*b*(log_r+rho)).exp()).sqrt()
        if margin > tolerance*perturbation:
            passed += 1
            deepest = max(deepest, depth)
            continue
        if depth == 15:
            raise ArithmeticError(f'unverified rectangle: {alo} {ahi} {blo} {bhi}')
        amid, bmid = (alo+ahi)/2, (blo+bhi)/2
        cells.extend((left, right, bottom, top, depth+1)
                     for left, right in ((alo, amid), (amid, ahi))
                     for bottom, top in ((blo, bmid), (bmid, bhi)))
    assert 2*(log_r-rho)*127/128 > 2*arb(2).log()
    print(f'{passed} proved rectangles, maximum subdivision depth {deepest}.')


def lattice_ranges():
    upper_pi = Fraction(22, 7)
    error_limit = TOLERANCE*TOLERANCE
    assert 2*upper_pi*upper_pi/96**2 < error_limit
    for n, L0 in [(16384, 67), (32768, 65)]:
        for L in (L0, 96):
            # Convexity in L^2 extends the checks to the entire interval.
            assert upper_pi**2*(Fraction(1, L*L)+Fraction(L*L, n*n)) < error_limit
        print(f'n >= {n}: shortest nonzero relation has length < {L0}.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run the verifier without optimized Python assertions.')
    ctx.prec = 128
    certify_domain()
    lattice_ranges()
