"""Exact reduced lex bases for products of split squarefree domains."""

from itertools import product
from math import prod

import numpy as np
from sage.all import PolynomialRing, matrix


def powers(values, degree, prime):
    """Return small modular Vandermonde rows without integer-power overflow."""
    values = np.asarray(values, dtype=np.int64)
    table = np.ones((len(values), degree + 1), dtype=np.int64)
    for exponent in range(1, degree + 1):
        table[:, exponent] = (table[:, exponent - 1] * values) % prime
    return table


def dense_coefficients(terms, n):
    # Terms in a fixture are the canonical sparse input to both solvers.
    if not terms:
        return np.zeros((1,) * n, dtype=np.int64)
    indices = np.asarray([expo for expo, _ in terms], dtype=np.intp)
    coefficients = np.zeros(tuple(indices.max(axis=0) + 1), dtype=np.int64)
    coefficients[tuple(indices.T)] = [coeff for _, coeff in terms]
    return coefficients


def tensor_values(case):
    """Evaluate along one axis at a time, reducing modulo p after each axis."""
    prime = case["prime"]
    roots = case["roots"]
    tensor = dense_coefficients(case["generators"][0], len(roots))
    if max(tensor.shape) * (prime - 1)**2 > np.iinfo(np.int64).max:
        raise ValueError("matrix product would overflow int64")
    for axis, domain in enumerate(roots):
        tensor = np.moveaxis(tensor, axis, 0)
        rows = powers(domain, tensor.shape[0] - 1, prime)
        tensor = (rows @ tensor.reshape(tensor.shape[0], -1)).reshape(
            len(domain), *tensor.shape[1:]) % prime
        tensor = np.moveaxis(tensor, 0, axis)
    return tensor


def broadcast_values(case):
    """Earlier control that applies every sparse monomial to the full grid."""
    prime = case["prime"]
    roots = case["roots"]
    terms = case["generators"][0]
    n = len(roots)
    degrees = [max((expo[i] for expo, _ in terms), default=0) for i in range(n)]
    tables = [powers(domain, degree, prime) for domain, degree in zip(roots, degrees)]
    total = np.zeros(tuple(map(len, roots)), dtype=np.int64)
    if (prime - 1)**2 > np.iinfo(np.int64).max:
        raise ValueError("scalar product would overflow int64")
    for exponents, coefficient in terms:
        term = coefficient
        for i, (table, degree) in enumerate(zip(tables, exponents)):
            shape = (1,) * i + (-1,) + (1,) * (n - i - 1)
            term = (term * table[:, degree].reshape(shape)) % prime
        total = (total + term) % prime
    return total


def staircase(points):
    """Lex standard monomials by the sizes of fibers over the suffix coordinates."""
    if not points[0]:
        return [()]
    counts = {}
    for point in points:
        suffix = point[1:]
        counts[suffix] = counts.get(suffix, 0) + 1
    return [(i, *monomial)
            for i in range(max(counts.values()))
            for monomial in staircase([p for p, count in counts.items() if count > i])]


def corners(standard):
    """Find the minimally nonstandard monomials."""
    standard_set = set(standard)
    n = len(standard[0])
    border = {mono[:i] + (mono[i] + 1,) + mono[i + 1:]
              for mono in standard for i in range(n)} - standard_set
    return sorted(mono for mono in border
                  if all(exponent == 0 or
                         mono[:i] + (exponent - 1,) + mono[i + 1:] in standard_set
                         for i, exponent in enumerate(mono)))


def interpolation_basis(ring, points):
    standard = staircase(points)
    if len(standard) != len(points):
        raise ValueError("point set must be distinct")
    leading = corners(standard)
    prime = int(ring.characteristic())
    rows = []
    for point in points:
        rows.append([prod(pow(x, degree, prime) for x, degree in zip(point, expo)) % prime
                     for expo in standard + leading])
    values = matrix(ring.base_ring(), rows)
    coeffs = values[:, :len(standard)].solve_right(values[:, len(standard):])
    basis = []
    for lead, col in zip(leading, coeffs.columns(), strict=True):
        terms = {expo: -coeff for expo, coeff in zip(standard, col, strict=True) if coeff}
        if any(expo >= lead for expo in terms):
            raise ArithmeticError("interpolant contains a term above its lex leader")
        basis.append(ring({**terms, lead: 1}))
    return basis


def simple_lex_basis(ring, points):
    """Use a univariate shape basis when the last coordinate separates the points."""
    if not points:
        return [ring.one()]
    if len(points) == 1:
        return [x - v for x, v in zip(ring.gens(), points[0], strict=True)]
    suffix = [point[-1] for point in points]
    if len(set(suffix)) != len(points):
        return interpolation_basis(ring, points)
    univariate = PolynomialRing(ring.base_ring(), "z")
    z = univariate.gen()
    last = ring.gens()[-1]
    vanishing = univariate.prod(z - value for value in suffix)
    return [vanishing(last), *[
        x - univariate.lagrange_polynomial(list(zip(suffix, column, strict=True)))(last)
        for x, column in zip(ring.gens()[:-1], zip(*points), strict=False)
    ]]


def solve_grid(method, case, generators):
    # Candidate arithmetic is only for the bounded fixture panel.
    roots = case["roots"]
    prime = case["prime"]
    if len(roots) != generators[0].parent().ngens():
        raise ValueError("one domain is required per variable")
    if any(not domain or len({x % prime for x in domain}) != len(domain) for domain in roots):
        raise ValueError("domains must be nonempty and have distinct field elements")
    shape = tuple(map(len, roots))
    if prod(shape) > 200_000:
        raise ValueError("grid exceeds the experiment limit")
    phase = broadcast_values if method == "grid-broadcast" else tensor_values
    table = phase(case)
    points = [tuple(roots[i][index] for i, index in enumerate(row))
              for row in np.argwhere(table == 0).tolist()]
    ring = generators[0].parent()
    if method == "grid-shape":
        basis = simple_lex_basis(ring, points)
    elif method in {"grid-tensor", "grid-broadcast"}:
        basis = interpolation_basis(ring, points) if points else [ring.one()]
    else:
        raise ValueError(f"unknown grid method {method}")
    return basis, {"points": len(points)}
