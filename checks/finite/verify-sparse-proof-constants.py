#!/usr/bin/env python3
"""Check the rational comparisons in the analytic sparse-family proof."""

from fractions import Fraction as F


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    # The proof of log(2) > 2/3 uses the positive atanh series.
    # For pi < 22/7 divide the integral numerator by 1+x^2.
    polynomial = (4, 0, -4, 0, 5, -4, 1)
    numerator = (-4 + polynomial[0], polynomial[1], *(
        (polynomial[i] if i < len(polynomial) else 0) + polynomial[i-2] for i in range(2, 9)
    ))
    assert numerator == (0, 0, 0, 0, 1, -4, 6, -4, 1)
    assert sum(F(coeff, i+1) for i, coeff in enumerate(polynomial)) == F(22, 7)

    assert F(7*7, 8) == F(49, 8) <= F(8**2, 8)
    assert 4*F(2, 3)*F(49, 8) > F(3, 2)*F(22, 7)**2
    stronger = F(25, 12)
    assert stronger**2 - 3 == F(193, 144)
    assert F(13, 12) < F(193, 144) and F(193, 144)**2 < 2
    assert F(7, 2)*F(2, 3) > 1
    assert 2 - F(8, 3*7**2) > F(11, 7)
    assert stronger**2 - 1 == F(481, 144) and F(481, 144)**4 < 2**7

    assert 2*127/(25*(1+stronger**2)) > F(3, 2)
    # exp(3/2) is larger than its first four terms.
    x = F(3, 2)
    assert 1+x+x*x/2+x*x*x/6 > 4
    assert 3**4 > 4**3
    complementary = F(12, 5)
    assert 1 < complementary and (complementary-1)**2 < 2
    assert complementary**7 > 4**4
    print('All rational comparisons in the sparse-family proof passed.')


if __name__ == '__main__':
    main()
