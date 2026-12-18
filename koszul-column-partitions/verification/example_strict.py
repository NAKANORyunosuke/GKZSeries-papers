"""Checks for Example 9.2 (Q_inc differs from B); columns are indexed from 0 in the code.

The paper indexes the columns from 1; the printed output does the same.
All arithmetic is exact (Python fractions and integers).
"""
import random
import sys

import gkz_tools as T
import relative_links as RL

if not __debug__:
    sys.exit("run without -O: the checks are assert statements")


def one_based(faces):
    return sorted(tuple(sorted(v + 1 for v in F)) for F in faces)


pts = [(0, 0), (4, 0), (4, 4), (0, 4), (1, 0), (4, 1), (3, 4), (0, 3)]
A = [[1] * 8, [p[0] for p in pts], [p[1] for p in pts]]
beta = (1, 2, 2)
w0 = [1, 0, 1, 0, 10, 10, 10, 10]
w = [1000 * x + p for x, p in zip(w0, [3, 7, 1, 5, 2, 11, 13, 17])]

facets = T.triangulation(A, w)
assert one_based(facets) == [(1, 2, 4), (2, 3, 4)], one_based(facets)
K = T.faces_of(facets)

# the rotation g = [[1,0,0],[4,0,-1],[0,1,0]] is unimodular, fixes beta and
# permutes the columns 1->2->3->4->1, 5->6->7->8->5
g = [[1, 0, 0], [4, 0, -1], [0, 1, 0]]
assert T.det(g) == 1
cols = T.columns_of(A)
perm = [1, 2, 3, 0, 5, 6, 7, 4]
for j in range(8):
    assert [sum(g[i][k] * cols[j][k] for k in range(3)) for i in range(3)] == list(cols[perm[j]])
assert [sum(g[i][k] * beta[k] for k in range(3)) for i in range(3)] == list(beta)

# relations showing that the edges are not in Gamma
# beta + a_1 + 2 a_2 = 2 a_5 + 2 a_6 and beta + a_2 + 3 a_4 = a_1 + 2 a_7 + 2 a_8
for i in range(3):
    assert beta[i] + A[i][0] + 2 * A[i][1] == 2 * A[i][4] + 2 * A[i][5]
    assert beta[i] + A[i][1] + 3 * A[i][3] == A[i][0] + 2 * A[i][6] + 2 * A[i][7]
# the only points with both coordinates at most 2 are (0,0) and (1,0)
assert [p for p in pts if max(p) <= 2] == [(0, 0), (1, 0)]
# Z A = Z^3: a_1, a_5 - a_1, a_6 - a_2
assert [A[i][0] for i in range(3)] == [1, 0, 0]
assert [A[i][4] - A[i][0] for i in range(3)] == [0, 1, 0]
assert [A[i][5] - A[i][1] for i in range(3)] == [0, 0, 1]
assert abs(T.det([[A[i][j] for j in (0, 1, 3)] for i in range(3)])) == 16
assert abs(T.det([[A[i][j] for j in (1, 2, 3)] for i in range(3)])) == 16

good = {G for G in K if G and T.is_good(A, beta, sorted(G), bound=14)}
gamma = K - good
assert one_based(gamma) == [(), (1,), (2,), (3,), (4,)], one_based(gamma)
print("facets of Delta_w:", one_based(facets))
print("Gamma:", one_based(gamma))


def in_U(X):
    return all(T.det([[X[i][j] for j in sorted(F)] for i in range(3)]) != 0 for F in facets)


# P_Lambda = 5 (constant) at A, at random matrices and at special matrices in U
random.seed(7)
tests = [("A", A)]
for k in range(4):
    tests.append(("random %d" % k, [[random.randint(-30, 30) for _ in range(8)] for _ in range(3)]))
Xb = tests[1][1]
specials = []
Xs = [r[:] for r in Xb]
for i in range(3):
    Xs[i][2] = 3 * Xs[i][0]          # x_3 parallel to x_1
specials.append(("x_3 = 3 x_1", Xs))
Xs = [r[:] for r in Xb]
for i in range(3):
    Xs[i][2] = Xs[i][0] + Xs[i][1]   # x_1, x_2, x_3 coplanar
specials.append(("x_3 = x_1 + x_2", Xs))
Xs = [r[:] for r in Xb]
for i in range(3):
    Xs[i][0] = Xs[i][2] + 2 * Xs[i][3]  # x_1, x_3, x_4 coplanar
specials.append(("x_1 = x_3 + 2 x_4", Xs))
for name, X in tests + specials:
    assert in_U(X), name
    P = T.profile(T.h_table(X, good, 3), 3)
    print(name, "P_Lambda coefficients:", P)
    assert P == [5, 0, 0, 0], (name, P)

ok, data = RL.compare(K, gamma, tests[1][1], 3)
assert ok
nonzero = {(tuple(sorted(v + 1 for v in G)), z): dm for (G, z), dm in data.Hdim.items() if dm}
print("nonzero dim H^z(Y_F):", nonzero)
assert nonzero[((), 2)] == 3
for v in (1, 2, 3, 4):
    assert nonzero[((v,), 1)] == 1
assert ((), 1) not in nonzero
# graph for D = 2, r = -1: vertices F with |F| <= 1 and H^1(Y_F) != 0,
# joined through G = empty set with H^2(Y_empty) != 0
vertices = sorted(F for (F, z) in nonzero if z == 1 and len(F) <= 1)
assert vertices == [(1,), (2,), (3,), (4,)]
print("graph component for D = 2:", vertices, "-> block {1,2,3,4} of Q_inc")
print("all checks passed")
