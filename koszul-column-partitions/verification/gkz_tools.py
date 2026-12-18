"""Small exact tools for the examples of the paper.

Everything is computed directly from the definitions:
regular triangulations by equality sets, semigroup membership by enumeration,
and the Koszul complex of a Stanley--Reisner module of a relative simplicial
complex by its monomial basis.  No result of the paper is used here.
Indices of columns start at 0 in this file.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement

PRIME = 2147483647


def det(m):
    m = [[Fraction(x) for x in row] for row in m]
    n = len(m)
    d = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if m[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f:
                m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    return d


def rank(rows, modp=None):
    """Rank of a matrix given as a list of rows, exactly over Q or modulo a prime."""
    if modp:
        m = [[x % modp for x in row] for row in rows]
    else:
        m = [[Fraction(x) for x in row] for row in rows]
    if not m:
        return 0
    ncol = len(m[0])
    r = 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        if modp:
            inv = pow(m[r][c], modp - 2, modp)
            m[r] = [(x * inv) % modp for x in m[r]]
        else:
            m[r] = [x / m[r][c] for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                if modp:
                    m[i] = [(a - f * b) % modp for a, b in zip(m[i], m[r])]
                else:
                    m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
        if r == len(m):
            break
    return r


def columns_of(A):
    d, n = len(A), len(A[0])
    return [tuple(A[i][j] for i in range(d)) for j in range(n)]


def triangulation(A, w):
    """Facets of Delta_w: equality sets of forms p with p(a_j) <= w_j (Lemma 2.1 of [HG])."""
    d, n = len(A), len(A[0])
    cols = columns_of(A)
    facets = []
    for sigma in combinations(range(n), d):
        M = [[A[i][j] for j in sigma] for i in range(d)]
        if det(M) == 0:
            continue
        # solve p M = w_sigma
        Mt = [[Fraction(M[i][k]) for i in range(d)] + [Fraction(w[sigma[k]])] for k in range(d)]
        # Gaussian elimination on Mt (d equations in p)
        for c in range(d):
            piv = next(r for r in range(c, d) if Mt[r][c] != 0)
            Mt[c], Mt[piv] = Mt[piv], Mt[c]
            Mt[c] = [x / Mt[c][c] for x in Mt[c]]
            for r in range(d):
                if r != c and Mt[r][c] != 0:
                    f = Mt[r][c]
                    Mt[r] = [a - f * b for a, b in zip(Mt[r], Mt[c])]
        p = [Mt[i][d] for i in range(d)]
        vals = [sum(p[i] * cols[j][i] for i in range(d)) for j in range(n)]
        if any(vals[j] > w[j] for j in range(n) if j not in sigma):
            continue
        if any(vals[j] == w[j] for j in range(n) if j not in sigma):
            raise ValueError("weight not generic")
        facets.append(frozenset(sigma))
    return facets


def faces_of(facets):
    out = set()
    for f in facets:
        for k in range(len(f) + 1):
            for g in combinations(sorted(f), k):
                out.add(frozenset(g))
    return out


def in_NA(A, b):
    """Membership in the semigroup NA for a homogeneous A whose first row is (1,...,1)."""
    cols = columns_of(A)
    deg = b[0]
    if deg < 0 or deg != int(deg):
        return False
    reach = {tuple(0 for _ in b)}
    for _ in range(int(deg)):
        reach = {tuple(x + y for x, y in zip(r, c)) for r in reach for c in cols}
    return tuple(b) in reach


def is_good(A, gamma, H, bound=8):
    """gamma in NA + Z A_H, tested by gamma + m * sum_{j in H} a_j in NA for 0 <= m <= bound."""
    cols = columns_of(A)
    s = [sum(cols[j][i] for j in H) for i in range(len(gamma))]
    for m in range(bound + 1):
        if in_NA(A, [g + m * x for g, x in zip(gamma, s)]):
            return True
    return False


def births(relfaces):
    """b(G) = least cardinality of an element of relfaces contained in G."""
    return {G: min(len(F) for F in relfaces if F <= G) for G in relfaces}


def monomials(support_sets, nvars, degree):
    """Exponent vectors of degree `degree` whose support lies in support_sets."""
    out = []
    for combo in combinations_with_replacement(range(nvars), degree):
        if frozenset(combo) in support_sets:
            a = [0] * nvars
            for v in combo:
                a[v] += 1
            out.append(tuple(a))
    return out


def koszul_matrices(X, S, D):
    """Matrices of the Koszul differentials delta_p : K_{p+1} -> K_p in degree D.

    X: e x n matrix (list of rows), S: set of frozensets (the elements of K minus L'),
    the module is C[K,L'] with basis the monomials with support in S.
    Basis of K_p(Theta;Q)_D: pairs (monomial of degree D-p, p-subset of range(e)).
    delta(m (x) e_{i_1}...e_{i_p}) = sum_k (-1)^k Theta_{i_k} m (x) (omit i_k), k from 0.
    """
    e, n = len(X), len(X[0])
    bases = []
    for p in range(D + 1):
        mons = monomials(S, n, D - p)
        bases.append([(m, I) for m in mons for I in combinations(range(e), p)])
    mats = {}
    for p in range(D):
        src, tgt = bases[p + 1], bases[p]
        index = {b: i for i, b in enumerate(tgt)}
        M = [[0] * len(src) for _ in range(len(tgt))]
        for j, (m, I) in enumerate(src):
            for k, i in enumerate(I):
                J = I[:k] + I[k + 1:]
                for v in range(n):
                    if X[i][v] == 0:
                        continue
                    mm = list(m)
                    mm[v] += 1
                    mm = tuple(mm)
                    supp = frozenset(t for t in range(n) if mm[t])
                    if supp not in S:
                        continue
                    M[index[(mm, J)]][j] += (-1) ** k * X[i][v]
        mats[p] = M
    return bases, mats


def koszul_homology(X, S, D, modp=None):
    """Return the list c_p = dim H_p(Theta;Q)_D for 0 <= p <= D."""
    bases, mats = koszul_matrices(X, S, D)
    ranks = {p: rank(mats[p], modp) if mats[p] and mats[p][0] else 0 for p in mats}
    out = []
    for p in range(D + 1):
        out.append(len(bases[p]) - ranks.get(p, 0) - ranks.get(p - 1, 0))
    return out


def interval(relfaces, a, b):
    bt = births(relfaces)
    return {G for G in relfaces if a < bt[G] <= b}


def h_table(X, relfaces, e, modp=None):
    """h_r(D) = dim H_0(Theta; N/N_r)_D for -1 <= r <= e, 0 <= D <= e."""
    h = {}
    for r in range(-1, e + 1):
        S = interval(relfaces, r, e)
        for D in range(e + 1):
            h[r, D] = koszul_homology(X, S, D, modp)[0]
    return h


def profile(h, e):
    """Coefficients of P(t) = sum (h_{r-1}(D) - h_r(D)) t^{D-r} for one lattice."""
    P = [0] * (e + 1)
    for D in range(e + 1):
        for r in range(0, D + 1):
            P[D - r] += h[r - 1, D] - h[r, D]
    return P
