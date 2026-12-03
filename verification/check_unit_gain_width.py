"""Finite checks for the unit-gain reference-width results."""

from fractions import Fraction
from itertools import combinations
from math import ceil, comb, prod, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import linprog


def binomial_count_moments(n, highest_degree):
    """Return exact moments of the unnormalized binomial grid Y=2W-N."""
    counts = [comb(n, charge) for charge in range(n + 1)]
    return [
        Fraction(
            sum(count * (2 * charge - n)**degree for charge, count in enumerate(counts)),
            2**n,
        )
        for degree in range(highest_degree + 1)
    ]


def jacobi_nodes(n, k):
    degree = np.arange(1, k + 1)
    off_diagonal = np.sqrt(degree * (1 - (degree - 1) / n))
    return eigh_tridiagonal(np.zeros(k + 1), off_diagonal, eigvals_only=True)


def check_sparse_quadrature(n, k):
    nodes = jacobi_nodes(n, k)
    charge_nodes = (nodes * sqrt(n) + n) / 2
    charges = np.floor(charge_nodes[:, None] + [-1, 1] + 0.5).astype(int).ravel()
    assert len(set(charges)) == 2 * k + 2
    assert 0 <= charges[0] < charges[-1] <= n
    integer_nodes = [2 * int(charge) - n for charge in charges]
    counts = [comb(n, charge) for charge in range(n + 1)]
    probabilities = []
    for point in integer_nodes:
        other = [value for value in integer_nodes if value != point]
        numerator = sum(
            count * prod(2 * charge - n - value for value in other)
            for charge, count in enumerate(counts)
        )
        denominator = 2**n * prod(point - value for value in other)
        probabilities.append(Fraction(numerator, denominator))
    assert min(probabilities) > 0
    for degree, expected in enumerate(binomial_count_moments(n, 2 * k + 1)):
        actual = sum(
            probability * point**degree
            for probability, point in zip(probabilities, integer_nodes)
        )
        assert actual == expected
    width = charges[-1] - charges[0]
    assert width <= sqrt(n) * nodes[-1] + 3 + 1e-9
    return width


def band_bounds(n, k):
    lower = sqrt(n) * jacobi_nodes(n, k)[-1]
    correction = 4 * (k - 1) ** 2 / (n * (1 - 2 * (k - 2) / n) ** 2)
    if correction >= 1:
        return lower, n
    upper = ceil(max(2 * k, lower / sqrt(1 - correction)))
    if (upper - n) % 2:
        upper += 1
    return lower, min(upper, n)


def minimum_width_lp(n, k):
    scale = sqrt(2 * k * n)
    degrees = np.arange(2 * k + 1)[:, None]
    target = np.array(
        [
            float(moment) / scale**degree
            for degree, moment in enumerate(binomial_count_moments(n, 2 * k))
        ]
    )
    lower, upper = band_bounds(n, k)
    first = max(k, ceil(lower - 1e-9) - 1)
    for width in range(first, upper + 1):
        for start in range(n - width + 1):
            charges = np.arange(start, start + width + 1)
            points = (2 * charges - n) / scale
            matrix = points**degrees
            result = linprog(
                np.zeros(len(points)),
                A_eq=matrix,
                b_eq=target,
                bounds=(0, None),
                method="highs",
            )
            if result.success:
                assert np.allclose(matrix @ result.x, target, atol=1e-8)
                return width
    raise AssertionError(f"No support band found for N={n}, k={k}")


def check_cone_vertices(n, k, width):
    """Check all extreme rays for the symmetric band in exact arithmetic."""
    first = (n - width) // 2
    last = first + width
    assert first + last == n and width >= 2 * k
    counts = [comb(n, charge) for charge in range(n + 1)]
    for roots in combinations(range(first, last + 1), 2 * k):
        values = [prod(charge - root for root in roots) for charge in range(n + 1)]
        for sign in [-1, 1]:
            if min(sign * value for value in values[first : last + 1]) < 0:
                continue
            assert sum(sign * count * value for count, value in zip(counts, values)) >= 0


def two_hit_width(n):
    thresholds = {(0, 0): -2, (0, 1): 3, (1, 0): 1, (1, 1): 0}
    return next(
        width
        for width in range(4, n + 1)
        if width**2 >= 3 * n + thresholds[n % 2, width % 2]
    )


def main():
    for n, k in [(21, 3), (40, 4), (64, 5)]:
        lower, upper = band_bounds(n, k)
        minimum = minimum_width_lp(n, k)
        assert ceil(lower - 1e-9) <= minimum <= upper
    print("Asymmetric-band moment optimizations: 3 higher-hit cases")
    for n in range(4, 45):
        assert minimum_width_lp(n, 2) == two_hit_width(n)
    print("Exact two-hit parity rule versus band optimization: 41 cases")
    for n, k in [(20, 2), (24, 3), (29, 3)]:
        _, upper = band_bounds(n, k)
        check_cone_vertices(n, k, upper)
    print("All polynomial extreme rays at the certified width: 3 cases")
    for n, k in [(64, 2), (128, 3), (256, 5), (1024, 8)]:
        check_sparse_quadrature(n, k)
    print("Positive rounded quadrature with exact binomial moments: 4 cases")


if __name__ == "__main__":
    main()
