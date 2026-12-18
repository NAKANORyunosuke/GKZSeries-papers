"""Checks of Example 6.2 of the paper (a filtration with two nonzero quotients, e = 4).

Delta has the facets {1,2,4,5}, {1,3,4,6}, {2,3,4,6} and Gamma consists of the empty
face and {1}, {2}, {3}.  Internally the vertices and columns are indexed from 0
(vertex v of the paper is v - 1 here); all printed vertices and faces are numbered
from 1, as in the paper.  The main values of the example are checked by assert
statements.  The arithmetic is exact (fractions); SymPy is not needed.
Run with: python3 example_filtration.py   (do not use -O)
The script uses only the definitions (Koszul complexes from the monomial bases)
and the construction of C^D in relative_links.py; it does not use the results of the paper,
except where it says so.
"""
import random
from fractions import Fraction as Fr
from itertools import combinations
import gkz_tools as T
import relative_links as RL

if not __debug__:
    raise SystemExit("run without -O: the checks are assert statements")

e = 4
facets = [frozenset(v - 1 for v in f) for f in ([1, 2, 4, 5], [1, 3, 4, 6], [2, 3, 4, 6])]
K = T.faces_of(facets)
Gam = {frozenset(), frozenset([0]), frozenset([1]), frozenset([2])}
S = {F for F in K if F not in Gam}
birth = T.births(S)
lab = lambda F: ''.join(str(v + 1) for v in sorted(F)) or 'empty'
two = {G for G in S if birth[G] == 2}
assert two == {frozenset(p) for p in ([0, 1], [0, 2], [1, 2])}, two
assert all(birth[G] == 1 for G in S - two)
print("faces with |G|_Gamma = 2:", sorted(map(lab, two)), "; all others in Delta - Gamma: 1")
Sig = {r: Gam | {G for G in S if birth[G] > r} for r in range(-1, e + 1)}
pairs = {(0, 1): "N_1", (1, 2): "N/N_1", (0, 2): "N"}


def cols(c):
    return [[Fr(c[v][i]) for v in range(6)] for i in range(4)]


def in_U(X):
    return all(T.rank([[X[i][v] for v in sorted(F)] for i in range(4)]) == len(F) for F in facets)


def det4(X, idx=(0, 1, 2, 3)):
    return T.det([[X[i][v] for v in idx] for i in range(4)])


base = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1), (1, 2, 3, 4)]
Xg = cols(base)                                   # generic
Xa = cols(base[:3] + [(1, 1, 1, 0)] + base[4:])   # x4 = x1 + x2 + x3
Xb = cols(base[:2] + [(1, 1, 0, 0)] + base[3:])   # x3 = x1 + x2
for X in (Xg, Xa, Xb):
    assert in_U(X)
print("det(x1 x2 x3 x4) at X_g, X_a, X_b:", det4(Xg), det4(Xa), det4(Xb))


def ctab(X):
    out = {}
    for (r, rp) in pairs:
        Sint = {G for G in S if r < birth[G] <= rp}
        for D in range(e + 1):
            out[(r, rp, D)] = tuple(T.koszul_homology(X, Sint, D))
    return out


# 1. C^D agrees with the Koszul homology, and the numbers c_p(r,r';D)
random.seed(1)
Xr = None
while Xr is None or not in_U(Xr):
    Xr = [[Fr(random.randint(-7, 7)) for _ in range(6)] for _ in range(4)]
tabs = {}
for name, X in (("X_g", Xg), ("random", Xr), ("X_a", Xa), ("X_b", Xb)):
    for (r, rp) in pairs:
        ok, data = RL.compare(Sig[r], Sig[rp], X, e)
        assert ok, (name, r, rp)
    tabs[name] = ctab(X)
assert tabs["X_g"] == tabs["random"]
print("C^D computes the Koszul homology at all four points (0 <= D <= 4, all three quotients)")
# Table 2 (at X_g) and the changes at X_a (det(x1 x2 x3 x4) = 0) and X_b (moreover x3 = x1 + x2)
table2 = {(0, 1): {0: (0,), 1: (3, 0), 2: (1, 0, 0), 3: (0, 0, 0, 0), 4: (0, 1, 0, 0, 0)},
          (1, 2): {0: (0,), 1: (0, 0), 2: (3, 0, 0), 3: (0, 6, 0, 0), 4: (0, 0, 3, 0, 0)},
          (0, 2): {0: (0,), 1: (3, 0), 2: (4, 0, 0), 3: (0, 6, 0, 0), 4: (0, 0, 2, 0, 0)}}
expected = {"X_g": {}, "X_a": {(0, 1, 3): (1, 1, 0, 0)},
            "X_b": {(0, 1, 3): (1, 1, 0, 0), (0, 1, 2): (2, 1, 0), (0, 2, 2): (5, 1, 0)}}
for n, changes in expected.items():
    for (r, rp), rows in table2.items():
        for D, row in rows.items():
            assert tabs[n][(r, rp, D)] == changes.get((r, rp, D), row), (n, r, rp, D, tabs[n][(r, rp, D)])
print("Table 2 and the changes at X_a and X_b: checked")
for (r, rp), nm in pairs.items():
    for D in range(e + 1):
        row = [tabs[n][(r, rp, D)] for n in ("X_g", "X_a", "X_b")]
        print(f"  c_p({r},{rp};{D}) ({nm}) at X_g, X_a, X_b:", row)

# 2. nonzero cohomology of the complexes Y_F
datas = {}
for (r, rp), nm in pairs.items():
    datas[(r, rp)] = RL.Data(Sig[r], Sig[rp], e)
    nz = sorted(((len(F), lab(F)), z, d) for (F, z), d in datas[(r, rp)].Hdim.items() if d)
    print(f"nonzero dim H^z(Y_F) for {nm}:", [(f[1], z, d) for f, z, d in nz])
    datas[(r, rp)].nonzero = {(f[1], z): d for f, z, d in nz}
assert datas[(0, 1)].nonzero == {('empty', 3): 1, ('1', 2): 1, ('2', 2): 1, ('3', 2): 1, ('4', 2): 1,
                                 ('12', 1): 1, ('13', 1): 1, ('14', 1): 1, ('23', 1): 1, ('24', 1): 1,
                                 ('346', 1): 1, ('1245', 0): 1, ('1346', 0): 1, ('2346', 0): 1}
assert datas[(1, 2)].nonzero == {('empty', 2): 3, ('1', 1): 2, ('2', 1): 2, ('3', 1): 2,
                                 ('12', 0): 1, ('13', 0): 1, ('23', 0): 1}
assert datas[(0, 2)].nonzero == {('empty', 2): 2, ('1', 1): 1, ('2', 1): 1, ('3', 1): 1, ('4', 2): 1,
                                 ('14', 1): 1, ('24', 1): 1, ('346', 1): 1,
                                 ('1245', 0): 1, ('1346', 0): 1, ('2346', 0): 1}

# 3. the decisive maps T^2_{empty,{v}} for N_1, and the rank of d^2 for D = 3
d01 = datas[(0, 1)]
blocks = {(lab(G), lab(F)): m for (G, F, z), m in d01.M.items() if z == 2 and any(any(x) for x in m)}
print("nonzero blocks of T^2 for N_1:", {k: [[str(x) for x in r] for r in m] for k, m in blocks.items()})
assert set(blocks) == {("empty", str(v)) for v in (1, 2, 3, 4)}
trials = 0
while trials < 60:
    X = [[Fr(random.randint(-5, 5)) for _ in range(6)] for _ in range(4)]
    if trials % 2:  # put x4 into the span of x1, x2, x3
        a = [random.randint(-3, 3) for _ in range(3)]
        for i in range(4):
            X[i][3] = sum(a[k] * X[i][k] for k in range(3))
    if not in_U(X):
        continue
    trials += 1
    terms, d = d01.CD(X, 3)
    r_d = T.rank(d[2])
    r_x = T.rank([[X[i][v] for v in range(4)] for i in range(4)])
    c0 = T.koszul_homology(X, Sig[0] - Sig[1], 3)[0]
    assert r_d == r_x and c0 == 4 - r_x, (r_d, r_x, c0)
print("D = 3: rank d^2 = rank(x1 x2 x3 x4) and c_0(0,1;3) = 4 - rank, at 60 points (30 with det = 0)")

# 4. D = 2: c_1(0,1;2) = c_1(0,2;2) = 1 exactly when x1, x2, x3 are dependent
trials = 0
while trials < 60:
    X = [[Fr(random.randint(-5, 5)) for _ in range(6)] for _ in range(4)]
    if trials % 3 == 1:
        for i in range(4):
            X[i][2] = 2 * X[i][0] - 3 * X[i][1]
    if trials % 3 == 2:
        for i in range(4):
            X[i][3] = X[i][0] + X[i][1] - X[i][2]
    if not in_U(X):
        continue
    trials += 1
    dep = T.rank([[X[i][v] for v in range(3)] for i in range(4)]) < 3
    for (r, rp) in ((0, 1), (0, 2)):
        Sint = {G for G in S if r < birth[G] <= rp}
        assert T.koszul_homology(X, Sint, 2)[1] == int(dep)
    assert T.koszul_homology(X, two, 2) == [3, 0, 0]
print("D = 2: c_1(0,1;2) = c_1(0,2;2) = [x1, x2, x3 dependent], N/N_1 constant, at 60 points")

# 5. chains of length two in d^1 for D = 1 (N_1)
long_blocks = sorted((lab(G), lab(F), z) for (G, F, z), m in d01.M.items()
                     if len(F) - len(G) >= 2 and any(any(x) for x in m) and z == 1)
print("blocks of T^1 for N_1 from chains of length two:", long_blocks)
assert long_blocks == [('3', '346', 1), ('4', '346', 1)]


def rank_trunc(data, X, D, z, maxlen):
    U = {F: data.UF_basis(F, X, D) for F in data.K}
    src = [(F, k, u) for F in data.K for k in range(data.Hdim[(F, z)]) for u in range(len(U[F]))]
    tgt = [(F, k, u) for F in data.K for k in range(data.Hdim[(F, z + 1)]) for u in range(len(U[F]))]
    idx = {t: i for i, t in enumerate(tgt)}
    mat = [[Fr(0)] * len(src) for _ in tgt]
    for j, (F, k, u) in enumerate(src):
        for G in data.K:
            key = (G, F, z)
            if key not in data.M or not U[G] or len(F) - len(G) > maxlen:
                continue
            coeff = RL.solve(U[G], U[F][u])
            for i2, row in enumerate(data.M[key]):
                for u2, c in enumerate(coeff):
                    if row[k] and c:
                        mat[idx[(G, i2, u2)]][j] += row[k] * c
    return T.rank(mat) if mat and mat[0] else 0, len(tgt), len(src)


for name, X in (("X_g", Xg), ("X_a", Xa), ("X_b", Xb)):
    full = rank_trunc(d01, X, 1, 1, 99)
    one = rank_trunc(d01, X, 1, 1, 1)
    print(f"  D = 1, d^1 for N_1 at {name}: size {full[1]}x{full[2]}, rank {full[0]};"
          f" without the chains of length two: rank {one[0]}")
    assert full == (8, 12, 11) and one[0] == (7 if name == "X_b" else 8), (name, full, one)

# 6. the spectral sequence for D = 3: the differential E^1 from index 2 to index 1, degree 1 -> 0,
#    is the connecting map H_1(N/N_1)_3 -> H_0(N_1)_3; its rank is dim H_0(N_1)_3 - rank(H_0(N_1)_3 -> H_0(N)_3)


def n0_12(X, D=3):
    S1 = {G for G in S if birth[G] <= 1}
    S2 = set(S)
    b2, m2 = T.koszul_matrices(X, S2, D)
    b1, m1 = T.koszul_matrices(X, S1, D)
    # H_0(N_1)_D -> H_0(N)_D : K_0(N_1) subset K_0(N); rank = dim(K_0(N_1) + im delta_N) - rank delta_N
    idx = {bb: i for i, bb in enumerate(b2[0])}
    inc = []
    for bb in b1[0]:
        v = [0] * len(b2[0])
        v[idx[bb]] = 1
        inc.append(v)
    imN = [list(c) for c in zip(*m2[0])] if m2[0] and m2[0][0] else []
    rN = T.rank(imN) if imN else 0
    rho = T.rank(inc + imN) - rN
    h0 = len(b1[0]) - (T.rank(m1[0]) if m1[0] and m1[0][0] else 0)
    return h0 - rho, h0


for name, X in (("X_g", Xg), ("X_a", Xa), ("X_b", Xb)):
    print(f"  D = 3 at {name}: rank of E^1 differential H_1(N/N_1) -> H_0(N_1), dim H_0(N_1):", n0_12(X))
assert n0_12(Xg)[0] == 0 and n0_12(Xa)[0] == 1 and n0_12(Xb)[0] == 1

# 7. orders along the curve x4(u) = (1,1,1,u^k): dim_C coker(delta (x) C[u]/(u^m)) = min(k, m)


def coker_trunc(k, m, D=3):
    S1 = {G for G in S if birth[G] <= 1}
    # matrices at u = 0 and the derivative part: delta(u) = delta_0 + u^k delta_1 (x4 enters linearly)
    X0 = cols(base[:3] + [(1, 1, 1, 0)] + base[4:])
    X1 = [[Fr(0)] * 6 for _ in range(4)]
    X1[3][3] = Fr(1)
    _, M0 = T.koszul_matrices(X0, S1, D)
    _, M1 = T.koszul_matrices([[X0[i][v] + X1[i][v] for v in range(6)] for i in range(4)], S1, D)
    A0 = M0[0]
    A1 = [[M1[0][i][j] - A0[i][j] for j in range(len(A0[0]))] for i in range(len(A0))]
    nr, nc = len(A0), len(A0[0])
    big = [[Fr(0)] * (nc * m) for _ in range(nr * m)]
    for a in range(m):          # block (a, b): coefficient of u^(a-b)
        for bb in range(a + 1):
            blk = A0 if a == bb else (A1 if a - bb == k else None)
            if blk is None:
                continue
            for i in range(nr):
                for j in range(nc):
                    if blk[i][j]:
                        big[a * nr + i][bb * nc + j] = Fr(blk[i][j])
    return nr * m - T.rank(big)


for k in (1, 2):
    dims = [coker_trunc(k, m) for m in (1, 2, 3)]
    print(f"  curve with k = {k}: dim H_0(N_1)_3 (x) C[u]/(u^m) for m = 1, 2, 3:", dims)
    assert dims == [min(k, m) for m in (1, 2, 3)]

# 8. the graph of Section 4 for D = 3, z = 2 and N_1, at two matrices with nonzero entries
c1 = [(1, 1, 1, 3), (2, 3, 3, 2), (1, 2, 4, 4), (3, 4, 3, 1), (1, 3, 4, 3), (4, 4, 2, 2)]
c0 = list(c1)
c0[3] = tuple(c1[0][i] + c1[1][i] + c1[2][i] for i in range(4))
for name, cc in (("X_2", c1), ("X_3 (x4 = x1 + x2 + x3)", c0)):
    X = cols(cc)
    assert in_U(X) and all(x != 0 for row in X for x in row)
    res = RL.cycle_order(d01, X, 3, 2, enumerate_tau=False)
    print(f"  graph at {name}: dim Z = {res['dimT']}, m = {res['b']}, ell = {res['ell']}, mu = {res['mu']},"
          f" rank Q = {res['rankQ']}, k_2 = {res['kz']}, check = {res['check']}")
    assert res['check']
    assert (res['dimT'], res['b'], res['ell'], res['mu']) == (3, 21, 9, 0)
    assert (res['rankQ'], res['kz']) == ((9, 0) if name == "X_2" else (8, 1))

# 9. the cocycles and the linear form kappa of the text (Example 6.2, D = 3 and D = 1, N_1)
#    kappa(sum_sigma c_sigma eps_sigma) = c_124 - c_134 + c_234 on Y_empty^3


def eps(*labels):
    """Dict face -> coefficient from labels such as ('124', 1) with 1-based vertices."""
    return {frozenset(int(ch) - 1 for ch in l): Fr(c) for l, c in labels}


def dY(vec):
    """d_Y on a dict face -> coefficient, inside the pair (Delta, Sigma_1)."""
    out = {}
    for H, c in vec.items():
        for v in range(6):
            G = H | {v}
            if v not in H and G in K and G not in Sig[1]:
                out[G] = out.get(G, 0) + c * T_sign(v, H)
    return {G: c for G, c in out.items() if c}


def T_sign(v, H):
    return (-1) ** sum(1 for h in H if h < v)


def partial(F, v, vec):
    """The map partial_v of (3.4) from Y_F to Y_{F - v}."""
    c = sum(1 for u in F if u < v)
    return {H: (-1) ** (len(H) + c) * x for H, x in vec.items()}


kappa_coeff = eps(('124', 1), ('134', -1), ('234', 1))


def kappa(vec):
    return sum(kappa_coeff.get(H, 0) * c for H, c in vec.items())


edges_S = [H for H in K if len(H) == 2 and H not in Sig[1]]
assert all(kappa(dY({H: Fr(1)})) == 0 for H in edges_S)
reps7 = {1: eps(('124', 1), ('125', 1)), 2: eps(('124', 1), ('125', 1)),
         3: eps(('134', 1), ('136', 1)), 4: eps(('124', 1), ('145', -1))}
vals7 = []
for v, vec in reps7.items():
    assert all(v - 1 in H and len(H) == 3 and H in K - Sig[1] for H in vec) and dY(vec) == {}
    vals7.append(kappa(partial(frozenset([v - 1]), v - 1, vec)))
print("kappa vanishes on d_Y Y_empty^2; values of kappa on the images of the cocycles in Y_{v}^2:",
      [str(x) for x in vals7])
assert vals7 == [-1, -1, 1, -1]
reps8 = {(1, 2): eps(('124', 1), ('125', 1)), (1, 3): eps(('134', 1), ('136', 1)),
         (1, 4): eps(('124', 1), ('145', -1)), (2, 3): eps(('234', 1), ('236', 1)),
         (2, 4): eps(('124', 1), ('245', 1))}
for (i, j), vec in reps8.items():
    F = frozenset([i - 1, j - 1])
    assert all(F <= H and len(H) == 3 and H in K - Sig[1] for H in vec) and dY(vec) == {}
    k_i = kappa(partial(F, j - 1, vec))   # to the summand of {i}
    k_j = kappa(partial(F, i - 1, vec))   # to the summand of {j}
    assert k_i == kappa(vec) != 0 and k_j == -kappa(vec)
print("edge cocycles: kappa-coordinates at the two ends are kappa(y) and -kappa(y), kappa(y) =",
      [str(kappa(vec)) for vec in reps8.values()])
assert [kappa(vec) for vec in reps8.values()] == [1, -1, 1, 1, 1]
print("all checks of Example 6.2 passed")
