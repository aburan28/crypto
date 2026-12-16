"""Dense linear algebra over Z/nZ for prime n.

Used by the index-calculus step: relations among factor-base points give a
linear system for their discrete logarithms modulo the (prime) group order.
Gauss-Jordan elimination is enough at the sizes used here.
"""

from __future__ import annotations


def solve_mod_prime(rows: list[list[int]], rhs: list[int], n: int) -> tuple[list[int | None], int]:
    """Solve rows * v = rhs over Z/nZ (n prime) by Gauss-Jordan elimination.

    Returns (values, rank).  values[j] is the unique value of unknown j, or
    None if the system leaves unknown j free (its value depends on a free
    unknown).  Raises ValueError if the system is inconsistent.
    """
    if len(rows) != len(rhs):
        raise ValueError("rows and rhs have different lengths")
    if not rows:
        return [], 0
    ncols = len(rows[0])
    if any(len(row) != ncols for row in rows):
        raise ValueError("ragged matrix")
    # Augmented matrix, reduced mod n (the inputs are not modified).
    M = [[v % n for v in row] + [b % n] for row, b in zip(rows, rhs)]

    pivot_cols: list[int] = []
    r = 0  # next pivot row
    for c in range(ncols):
        pivot = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if pivot is None:
            continue
        M[r], M[pivot] = M[pivot], M[r]
        inv = pow(M[r][c], -1, n)
        M[r] = [v * inv % n for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(v - f * w) % n for v, w in zip(M[i], M[r])]
        pivot_cols.append(c)
        r += 1
        if r == len(M):
            break

    # Rows r.. are now all zero on the left; their right side must be zero too.
    for i in range(r, len(M)):
        if M[i][ncols] != 0:
            raise ValueError("inconsistent system")

    # M is in reduced row echelon form.  Row k reads
    #   v[pivot_cols[k]] + sum_{free j} M[k][j] * v[j] = M[k][ncols],
    # so a pivot unknown is determined exactly when its row has no free entry.
    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(ncols) if c not in pivot_set]
    values: list[int | None] = [None] * ncols
    for k, c in enumerate(pivot_cols):
        if all(M[k][j] == 0 for j in free_cols):
            values[c] = M[k][ncols]
    return values, len(pivot_cols)
