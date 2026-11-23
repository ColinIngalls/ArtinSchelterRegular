"""Exact integer helpers: lcm, Bareiss determinant, Smith form with checks."""
from math import gcd


def lcm(a, b):
    return a * b // gcd(a, b)


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def det(M):
    """Exact determinant by fraction-free Gaussian elimination (Bareiss)."""
    A = [r[:] for r in M]
    n, sign, prev = len(A), 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k]), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def smith(M):
    """U*M*V = D with U, V unimodular, D diagonal (divisibility not needed)."""
    m, n = len(M), len(M[0])
    A = [r[:] for r in M]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    for t in range(min(m, n)):
        nz = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j]]
        if not nz:
            break
        _, i, j = min(nz)
        A[t], A[i] = A[i], A[t]; U[t], U[i] = U[i], U[t]
        for r in A + V:
            r[t], r[j] = r[j], r[t]
        while True:
            dirty = False
            for i in range(t + 1, m):
                if A[i][t]:
                    q = A[i][t] // A[t][t]
                    A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                    U[i] = [a - q * b for a, b in zip(U[i], U[t])]
                    if A[i][t]:
                        A[t], A[i] = A[i], A[t]; U[t], U[i] = U[i], U[t]
                    dirty = True
            for j in range(t + 1, n):
                if A[t][j]:
                    q = A[t][j] // A[t][t]
                    for r in A + V:
                        r[j] -= q * r[t]
                    if A[t][j]:
                        for r in A + V:
                            r[t], r[j] = r[j], r[t]
                    dirty = True
            if not dirty:
                break
    assert matmul(matmul(U, M), V) == A
    assert all(A[i][j] == 0 for i in range(m) for j in range(n) if i != j)
    assert abs(det(V)) == 1 and abs(det(U)) == 1
    return U, A, V


