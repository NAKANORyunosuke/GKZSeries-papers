"""Checks for the example of Section 9 (columns are indexed from 0 in the code).

The paper indexes the columns from 1; the printed output does the same.
All arithmetic is exact (Python fractions).
"""
import random
import sys

import gkz_tools as T
import relative_links as RL

if not __debug__:
    sys.exit("run without -O: the checks are assert statements")


def one_based(faces):
    return sorted(tuple(sorted(v + 1 for v in F)) for F in faces)


pts = [(0, 0), (4, 0), (4, 4), (0, 4), (3, 0), (4, 1), (0, 3), (1, 4)]
A = [[1] * 8, [p[0] for p in pts], [p[1] for p in pts]]
beta = (1, 2, 2)
# An integral weight with the same regular triangulation as the weight of the
# paper; only Delta_w enters the data below.
w0 = [1, 0, 1, 0, 10, 10, 10, 10]
w = [1000 * x + p for x, p in zip(w0, [3, 7, 1, 5, 2, 11, 13, 17])]

facets = T.triangulation(A, w)
assert one_based(facets) == [(1, 2, 4), (2, 3, 4)], one_based(facets)
K = T.faces_of(facets)
good = {G for G in K if G and T.is_good(A, beta, sorted(G), bound=14)}
gamma = K - good
assert one_based(gamma) == [(), (1,), (3,)], one_based(gamma)
print("facets of Delta_w:", one_based(facets))
print("Gamma:", one_based(gamma))
# beta + 3 a_2 = 2 a_5 + 2 a_6 and beta + 3 a_4 = 2 a_7 + 2 a_8
for (j, k, l) in [(1, 4, 5), (3, 6, 7)]:
    assert all(beta[i] + 3 * A[i][j] == 2 * A[i][k] + 2 * A[i][l] for i in range(3))

# determinants of the facets and the normalized volume 32 of the square
assert abs(T.det([[A[i][j] for j in (0, 1, 3)] for i in range(3)])) == 16
assert abs(T.det([[A[i][j] for j in (1, 2, 3)] for i in range(3)])) == 16


def in_U(X):
    return all(T.det([[X[i][j] for j in sorted(F)] for i in range(3)]) != 0 for F in facets)


random.seed(4)
Xg = [[random.randint(1, 30) for _ in range(8)] for _ in range(3)]
Xs = [r[:] for r in Xg]
for i in range(3):
    Xs[i][2] = 3 * Xs[i][0]
expected = {"A": [2, 1, 0, 0], "generic": [2, 1, 0, 0], "x_3 = 3 x_1": [2, 2, 0, 0]}
for X, name in [(A, "A"), (Xg, "generic"), (Xs, "x_3 = 3 x_1")]:
    assert in_U(X), name
    P = T.profile(T.h_table(X, good, 3), 3)
    print(name, "P_Lambda coefficients:", P)
    assert P == expected[name], (name, P)
    # rank of the Koszul differential N_(1) (x) E^* -> N_(2): 6 - [x_1 || x_3]
    bases, mats = T.koszul_matrices(X, good, 2)
    assert len(bases[0]) == 7 and len(bases[1]) == 6
    r = T.rank(mats[0])
    assert r == (5 if name == "x_3 = 3 x_1" else 6), (name, r)

ok, data = RL.compare(K, gamma, Xg, 3)
assert ok
nonzero = {(tuple(sorted(v + 1 for v in G)), z): dm for (G, z), dm in data.Hdim.items() if dm}
print("nonzero dim H^z(Y_F):", nonzero)
assert nonzero == {((), 2): 1, ((1,), 1): 1, ((3,), 1): 1, ((2, 4), 1): 1,
                   ((1, 2, 4), 0): 1, ((2, 3, 4), 0): 1}
print("all checks passed")
