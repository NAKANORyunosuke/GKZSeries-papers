"""Checks of Example 6.1 (d = 3) of the paper.

A has the columns a_1 = (1,2,3), a_2 = (1,0,2), a_3 = (1,3,1), a_4 = (1,1,2),
a_5 = (1,3,0), the weight is w = (29,33,24,38,35) and beta = (1,2,2).
Internally the columns are indexed from 0 (column a_j of the paper is index j - 1);
all printed column indices and faces are numbered from 1, as in the paper.
The main values of the example are checked by assert statements.
Run with: python3 example_jump.py   (needs SymPy for the curve check; do not use -O)
"""
import itertools
import random
from fractions import Fraction
import sympy as sp
import gkz_tools as T
import relative_links as RL

if not __debug__:
    raise SystemExit("run without -O: the checks are assert statements")


def lab(F):
    """Face (0-based set) -> label with 1-based vertices, e.g. {0,1,2} -> '123'."""
    return ''.join(str(v + 1) for v in sorted(F)) or 'empty'


def labs(Fs):
    return [lab(G) for G in sorted(Fs, key=lambda G: (len(G), sorted(G)))]


pts = [(2, 3), (0, 2), (3, 1), (1, 2), (3, 0)]
A = [[1] * 5, [p[0] for p in pts], [p[1] for p in pts]]
w = [29, 33, 24, 38, 35]
beta = (1, 2, 2)
F = T.triangulation(A, w)
K = T.faces_of(F)
good = {G for G in K if G and T.is_good(A, beta, sorted(G), bound=14)}
Gam = K - good
births = T.births(good)
print("facets of Delta_w:", labs(F))
print("Gamma:", labs(Gam))
print("beta in NA:", T.in_NA(A, beta))
print("|G|_Gamma for G in Delta - Gamma:", sorted((lab(G), b) for G, b in births.items()))
assert labs(F) == ['123', '235']
assert labs(Gam) == ['empty', '1', '5']
assert not T.in_NA(A, beta)
assert all(b == 1 for b in births.values())

# Koszul homology and P_Lambda at A, at X_1 and at X_0 (x_5 = 2 x_1)
random.seed(3)
cols_gen = [(1, 1, 2), (1, 2, 1), (2, 1, 1), (1, 1, 1), (2, 3, 4)]    # X_1
cols_spec = [(1, 1, 2), (1, 2, 1), (2, 1, 1), (1, 1, 1), (2, 2, 4)]   # X_0
Xg = [[c[i] for c in cols_gen] for i in range(3)]
Xs = [[c[i] for c in cols_spec] for i in range(3)]
for X in (Xg, Xs):
    assert all(T.det([[X[i][v] for v in sorted(G)] for i in range(3)]) != 0 for G in F)
expected_P = {"A": [2, 1, 0, 0], "X_1": [2, 1, 0, 0], "X_0 (x_5 = 2 x_1)": [2, 2, 0, 0]}
expected_graph = {"X_1": dict(mu=0, ell=4, b=10, rankQ=4, kz=0, min_tau_direct=0),
                  "X_0 (x_5 = 2 x_1)": dict(mu=0, ell=4, b=10, rankQ=3, kz=1, min_tau_direct=1)}
for X, name in [(A, "A"), (Xg, "X_1"), (Xs, "X_0 (x_5 = 2 x_1)")]:
    P = T.profile(T.h_table(X, good, 3), 3)
    print(name, "dim H_p(Theta;N)_D for D = 0..3:", [T.koszul_homology(X, good, D) for D in range(4)],
          "; coefficients of P_Lambda:", P)
    assert P == expected_P[name], (name, P)
    ok, data = RL.compare(K, Gam, X, 3)
    print("  C^D agrees with the Koszul homology:", ok)
    assert ok
    res = RL.cycle_order(data, X, 2, 1)
    S2, S1, S0, val = res['witness']
    shown = {k: res[k] for k in ('kz', 'mu', 'ell', 'b', 'rankQ', 'dimT', 'min_order', 'min_tau_direct')}
    print("  D = 2, z = 1:", shown, "(b is m); nonzero Pi_tau of least |tau| at",
          "S_2 =", [j + 1 for j in S2], "S_1 =", [j + 1 for j in S1], "S_0 =", [j + 1 for j in S0], "value", val)
    assert res['check']
    if X is Xs:
        assert not S2 and len(S0) == 1 and val != 0
    if name in expected_graph:
        for k, v in expected_graph[name].items():
            assert res[k] == v, (name, k, res[k], v)
Hnz = {(lab(G), z): dm for (G, z), dm in data.Hdim.items() if dm}
print("nonzero dim H^z(Y_F):", Hnz)
assert Hnz == {('empty', 2): 1, ('1', 1): 1, ('5', 1): 1, ('23', 1): 1, ('123', 0): 1, ('235', 0): 1}

# rank of delta: K_1 -> K_0 in degree 2 drops exactly when x_1 and x_5 are parallel
seen = set()
for trial in range(200):
    X = [[random.randint(-4, 4) for _ in range(5)] for _ in range(3)]
    if trial % 2:  # make x_5 a multiple of x_1
        c = random.choice([-2, -1, 2, 3])
        for i in range(3):
            X[i][4] = c * X[i][0]
    if any(T.det([[X[i][v] for v in sorted(G)] for i in range(3)]) == 0 for G in F):
        continue
    bases, mats = T.koszul_matrices(X, good, 2)
    assert len(mats[0]) == 7 and len(mats[0][0]) == 6
    r = T.rank(mats[0])
    par = T.rank([[X[i][0], X[i][4]] for i in range(3)]) < 2
    assert r == (5 if par else 6), (X, r)
    seen.add(par)
assert seen == {True, False}
print("rank of delta (7 x 6) is 6 off and 5 on the locus where x_1 and x_5 are parallel: checked at random points")

# orders along the curves x_5(u) = 2 x_1 + u^k y
u = sp.symbols("u")
for k in (1, 2):
    X = [[sp.Integer(Xg[i][v]) for v in range(5)] for i in range(3)]
    y = [1, -2, 5]
    for i in range(3):
        X[i][4] = 2 * X[i][0] + u ** k * y[i]
    bases, mats = T.koszul_matrices(X, good, 2)
    M = sp.Matrix(mats[0])
    minors = [sp.factor(M.extract([r for r in range(7) if r != s], list(range(6))).det())
              for s in range(7)]
    orders = [min(sp.Poly(m, u).monoms())[0] if m != 0 else None for m in minors]
    g = sp.gcd_list([m for m in minors if m != 0])
    print("k =", k, "orders at u = 0 of the 6-minors of delta:", orders, "gcd:", sp.factor(g))
    quo = sp.cancel(g / u ** k)
    assert quo.is_number and quo != 0, g
    m5 = []
    for rows in itertools.combinations(range(7), 5):
        for cols in itertools.combinations(range(6), 5):
            dd = M.extract(list(rows), list(cols)).det().subs(u, 0)
            if dd != 0:
                m5.append(dd)
                break
        if m5:
            break
    print("  some 5-minor is a unit at u = 0:", bool(m5))
    assert m5

# dependence on the basis: X_0 in the basis x_1, x_2, x_3
cols_frame = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (Fraction(1, 4),) * 3, (2, 0, 0)]
Xf = [[Fraction(c[i]) for c in cols_frame] for i in range(3)]
ok, data = RL.compare(K, Gam, Xf, 3)
assert ok
res = RL.cycle_order(data, Xf, 2, 1)
shown = {k: res[k] for k in ('kz', 'mu', 'ell', 'b', 'rankQ')}
print("X_0 in the basis x_1, x_2, x_3: C^D agrees with the Koszul homology:", ok, ";", shown, "(b is m)")
assert res['check'] and (res['mu'], res['ell'], res['b'], res['kz']) == (1, 0, 0, 1)
print("all checks of Example 6.1 passed")
