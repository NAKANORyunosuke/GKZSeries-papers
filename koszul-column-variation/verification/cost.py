"""Sizes of the matrices delta, d^z and Q in the two examples, and measured running times.

Run with: python3 cost.py   (do not use -O)
Internally the columns are indexed from 0 (column x_j of the paper is index j - 1).
The sizes and generic ranks stated in Remark 6.3 are checked by assert statements;
the running times are only printed.
It also prints the time of the rank computations of delta and d^z at 20 random matrices.
These times depend on the machine and on this pure-Python implementation, and they are
not used in the paper (the README gives only the running times of whole scripts).
"""
import random
import time
from fractions import Fraction as Fr
from math import comb
import gkz_tools as T
import relative_links as RL

if not __debug__:
    raise SystemExit("run without -O: the checks are assert statements")


def report(name, Sig0, Sig1, X0, D, z, e, sampler, ntime=20):
    data = RL.Data(Sig0, Sig1, e)
    S = set(data.S)
    p = D - z - 1
    bases, mats = T.koszul_matrices(X0, S, D)
    delta = mats[p]
    rows, colsn = len(delta), len(delta[0])
    rho = T.rank(delta)
    terms, d = data.CD(X0, D)
    dz = d[z]
    rho_d = T.rank(dz)
    g = RL.cycle_order(data, X0, D, z, enumerate_tau=False) if all(x != 0 for r in X0 for x in r) else None
    print(f"{name}: delta {rows}x{colsn} (generic rank {rho}), d^{z} {len(dz)}x{len(dz[0])} (rank {rho_d})"
          + (f", Q {g['b']}x{g['ell']}" if g else ""))
    print(f"   maximal minors for J_(p,1): delta has C({colsn},{rho})*C({rows},{rho}) = "
          f"{comb(colsn, rho) * comb(rows, rho)} minors of size {rho}; d^{z} has "
          f"{comb(len(dz[0]), rho_d) * comb(len(dz), rho_d)} minors of size {rho_d}")
    pts = [sampler() for _ in range(ntime)]
    t0 = time.perf_counter()
    for X in pts:
        _, m = T.koszul_matrices(X, S, D)
        T.rank(m[p])
    t1 = time.perf_counter()
    for X in pts:
        _, dd = data.CD(X, D)
        T.rank(dd[z])
    t2 = time.perf_counter()
    print(f"   time for the rank at {ntime} random points: delta {t1 - t0:.2f} s, d^{z} {t2 - t1:.2f} s"
          " (T^z computed once before)")
    return (rows, colsn, rho), (len(dz), len(dz[0]), rho_d), (g['b'], g['ell']) if g else None


random.seed(2)
# Example 6.1 (columns 0..4; the relative faces are those meeting {1,2} in 0-based indices)
K1 = T.faces_of([frozenset([0, 1, 2]), frozenset([1, 2, 4])])
G1 = {frozenset(), frozenset([0]), frozenset([4])}


def samp1():
    while True:
        X = [[Fr(random.randint(1, 9)) for _ in range(5)] for _ in range(3)]
        if all(T.det([[X[i][v] for v in sorted(F)] for i in range(3)]) for F in ([0, 1, 2], [1, 2, 4])):
            return X


X61 = [[Fr(c[i]) for c in [(1, 1, 2), (1, 2, 1), (2, 1, 1), (1, 1, 1), (2, 3, 4)]] for i in range(3)]
sizes61 = report("Example 6.1, N, D = 2, p = 0", K1, G1, X61, 2, 1, 3, samp1)
assert sizes61 == ((7, 6, 6), (3, 2, 2), (10, 4)), sizes61

# Example 6.2, N_1, D = 3, p = 0
fac = [frozenset(v - 1 for v in f) for f in ([1, 2, 4, 5], [1, 3, 4, 6], [2, 3, 4, 6])]
K2 = T.faces_of(fac)
Gam = {frozenset(), frozenset([0]), frozenset([1]), frozenset([2])}
Sig1 = Gam | {frozenset([0, 1]), frozenset([0, 2]), frozenset([1, 2])}


def samp2():
    while True:
        X = [[Fr(random.randint(1, 9)) for _ in range(6)] for _ in range(4)]
        if all(T.rank([[X[i][v] for v in sorted(F)] for i in range(4)]) == 4 for F in fac):
            return X


X62 = [[Fr(c[i]) for c in [(1, 1, 1, 3), (2, 3, 3, 2), (1, 2, 4, 4), (3, 4, 3, 1), (1, 3, 4, 3), (4, 4, 2, 2)]]
       for i in range(4)]
sizes62 = report("Example 6.2, N_1, D = 3, p = 0", K2, Sig1, X62, 3, 2, 4, samp2)
assert sizes62 == ((34, 52, 34), (4, 4, 4), (21, 9)), sizes62
assert comb(52, 34) == 42671977361650

# a pair for which C^D is larger than the Koszul complex: the edges {1,2}, {1,3} relative to the vertices
K3 = T.faces_of([frozenset([0, 1]), frozenset([0, 2])])
G3 = {frozenset(), frozenset([0]), frozenset([1]), frozenset([2])}
data3 = RL.Data(K3, G3, 3)
X3 = [[Fr(x) for x in r] for r in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
terms3, _ = data3.CD(X3, 1)
b3, _ = T.koszul_matrices(X3, set(data3.S), 1)
print("edges {1,2},{1,3} relative to the vertices, e = 3, D = 1: b_1 =", len(terms3[1]),
      ", dim K^1 = dim M_(1) =", len(b3[0]))
assert (len(terms3[1]), len(b3[0])) == (8, 0)
print("all checks of Remark 6.3 passed")
