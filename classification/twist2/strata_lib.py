"""Enumerate Nakayama strata branches (T, c), filter, and compute the 2-power twist reps.

T  : closed atom set (T = A cap ZT)
c  : character of Lambda^sat / Lambda (Lambda = ZT); branch = generic eta restricting to c
"""
import itertools, math
from functools import reduce

# ---------------- integer linear algebra ----------------
def snf(A):
    """U A V = D with U,V unimodular. A: list of rows. Returns D,U,V."""
    m, n = len(A), len(A[0])
    D = [row[:] for row in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    def swap_rows(M, i, j): M[i], M[j] = M[j], M[i]
    def swap_cols(M, i, j):
        for r in M: r[i], r[j] = r[j], r[i]
    def add_row(M, src, dst, k):  # row dst += k row src
        M[dst] = [a + k * b for a, b in zip(M[dst], M[src])]
    def add_col(M, src, dst, k):
        for r in M: r[dst] += k * r[src]
    t = 0
    while t < min(m, n):
        # pivot: smallest nonzero |entry| in submatrix
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if D[i][j] != 0 and (piv is None or abs(D[i][j]) < abs(D[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None: break
        i, j = piv
        swap_rows(D, t, i); swap_rows(U, t, i)
        swap_cols(D, t, j); swap_cols(V, t, j)
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = D[i][t] // D[t][t]
                if q: add_row(D, t, i, -q); add_row(U, t, i, -q)
                if D[i][t] != 0:
                    swap_rows(D, t, i); swap_rows(U, t, i); done = False; break
            if not done: continue
            for j in range(t + 1, n):
                q = D[t][j] // D[t][t]
                if q: add_col(D, t, j, -q); add_col(V, t, j, -q)
                if D[t][j] != 0:
                    swap_cols(D, t, j); swap_cols(V, t, j); done = False; break
            if not done: continue
            # divisibility
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if D[i][j] % D[t][t] != 0:
                        add_row(D, i, t, 1); add_row(U, i, t, 1); done = False; break
                if not done: break
        if D[t][t] < 0:
            D[t] = [-x for x in D[t]]; U[t] = [-x for x in U[t]]
        t += 1
    return D, U, V

def inv_unimod(V):
    n = len(V)
    M = [V[i][:] + [int(i == j) for j in range(n)] for i in range(n)]
    # fraction-free Gauss-Jordan with rationals
    from fractions import Fraction
    M = [[Fraction(x) for x in r] for r in M]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    R = [[int(x) for x in r[n:]] for r in M]
    return R

def hnf(rows):
    """Row Hermite normal form (as tuple of tuples), removing zero rows."""
    M = [list(r) for r in rows if any(r)]
    if not M: return ()
    n = len(M[0]); r0 = 0
    for c in range(n):
        # gcd-reduce column c among rows r0..
        while True:
            nz = [i for i in range(r0, len(M)) if M[i][c] != 0]
            if not nz: break
            p = min(nz, key=lambda i: abs(M[i][c]))
            M[r0], M[p] = M[p], M[r0]
            changed = False
            for i in range(r0 + 1, len(M)):
                if M[i][c]:
                    q = M[i][c] // M[r0][c]
                    M[i] = [a - q * b for a, b in zip(M[i], M[r0])]
                    if M[i][c]: changed = True
            if not changed: break
        if r0 < len(M) and M[r0][c] != 0:
            if M[r0][c] < 0: M[r0] = [-x for x in M[r0]]
            for i in range(r0):
                q = M[i][c] // M[r0][c]
                M[i] = [a - q * b for a, b in zip(M[i], M[r0])]
            r0 += 1
    return tuple(tuple(r) for r in M[:r0])

def in_lattice(v, H):
    v = list(v)
    for row in H:
        c = next(j for j, x in enumerate(row) if x)
        if v[c] % row[c]: return False
        q = v[c] // row[c]
        v = [a - q * b for a, b in zip(v, row)]
    return not any(v)

