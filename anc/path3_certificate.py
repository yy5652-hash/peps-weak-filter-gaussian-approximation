"""Exact two-sided certificate for D_2(P) on a weakly filtered three-vertex path.

Standard library only.  This example is an illustration (Remark 2.5 of
PAPER_peps.tex); it is not used in any proof.  The construction follows an
independent AI referee check of the proof draft.

The vertices are a, m, z, with Bell pairs (a,u) and (v,z), where u and v
are the two qubits at m.  The middle vertex carries the filter
F = I + |phi+><phi+|/257 on its two qubits (u,v); the end
vertices carry identity filters.  Then the Gram ratio is (258/257)^2 and
eta * Delta = 2*(258^2/257^2 - 1) = 1030/66049 < 1/64.
Unnormalised amplitudes in bit order (a,u,v,z):
    w = 514 * [a=u, v=z] + [a=z, u=v].
Lower bound:  every 2-local operator has zero (0000,1111) entry, since these
strings differ on all three vertices, so D_2(P) >= |P_(0000,1111)|.
Upper bound:  K = (Q_L + Q_R)/2 - I/4 (Q_L, Q_R the Bell projectors) is
2-local; t I +- (P - K) > 0 is certified by exact Gaussian elimination.
"""
from fractions import Fraction as F
from itertools import product

assert 2 * (F(258, 257) ** 2 - 1) == F(1030, 66049) < F(1, 64)
basis = tuple(product(range(2), repeat=4))
w = [514 * int(a == u and v == c) + int(a == c and u == v) for a, u, v, c in basis]
norm2 = sum(x * x for x in w)
lower = F(w[0] * w[-1], norm2)
assert lower == F(265225, 1058844)
upper = F(62921, 250000)
for sign in (-1, 1):
    m = []
    for i, (a, u, v, c) in enumerate(basis):
        row = []
        for j, (b, x, y, d) in enumerate(basis):
            left = F(int(a == u and b == x and (v, c) == (y, d)), 2)
            right = F(int(v == c and y == d and (a, u) == (b, x)), 2)
            err = F(w[i] * w[j], norm2) - (left + right) / 2 + F(int(i == j), 4)
            row.append(upper * int(i == j) + sign * err)
        m.append(row)
    for k in range(len(basis)):          # exact LDL^T: all pivots positive
        piv = m[k][k]
        assert piv > 0
        for i in range(k + 1, len(basis)):
            f = m[i][k] / piv
            for j in range(k + 1, len(basis)):
                m[i][j] -= f * m[k][j]
print(f"eta*Delta = 1030/66049 < 1/64")
print(f"{lower} = {float(lower):.6f} <= D_2(P) < {upper} = {float(upper):.6f}")
print("path certificate passed")
