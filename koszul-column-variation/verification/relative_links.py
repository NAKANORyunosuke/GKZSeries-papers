"""Exact check of the complex C^D, the counts c_p and the cycle order.

For a pair of subcomplexes L' of K of a simplicial complex and columns x_v in Q^e,
this file builds
  * the complexes Y_F, the maps (varsigma, pi, chi) and the transferred map M,
  * the complex C^D of finitely generated vector spaces,
  * the Koszul complex of C[K, L'] on Theta = sum_v x_v s_v (from gkz_tools),
and compares the cohomology of C^D with the Koszul homology.
It also builds the bipartite graph, the space P and the matrix Q of the
proposition on the cycle order, and compares k_z with mu + (ell - rank Q).
Everything is exact over Q.  Vertex indices start at 0.
"""
from fractions import Fraction
from itertools import combinations
import gkz_tools as T


def nullspace(rows, ncols):
    """Basis of {x : rows x = 0} over Q."""
    m = [[Fraction(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        m[r] = [x / m[r][c] for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        x = [Fraction(0)] * ncols
        x[f] = Fraction(1)
        for i, c in enumerate(piv):
            x[c] = -m[i][f]
        out.append(x)
    return out


def rank(rows):
    return T.rank(rows) if rows and rows[0] else 0


def solve(cols, target):
    """Coefficients c with sum c_i cols[i] = target (cols independent)."""
    n = len(cols)
    rows = [[cols[i][k] for i in range(n)] + [-target[k]] for k in range(len(target))]
    ns = nullspace(rows, n + 1)
    for v in ns:
        if v[n] != 0:
            return [x / v[n] for x in v[:n]]
    raise ValueError("not in span")


def sign_insert(v, H):
    """epsilon_v wedge epsilon_H = sign * epsilon_{H + v}."""
    return (-1) ** sum(1 for h in H if h < v)


class Data:
    def __init__(self, K, Lp, e):
        self.K = sorted({frozenset(F) for F in K}, key=lambda F: (len(F), sorted(F)))
        self.Lp = {frozenset(F) for F in Lp}
        self.S = [H for H in self.K if H not in self.Lp]
        self.e = e
        self.V = sorted({v for F in self.K for v in F})
        self._build_Y()
        self._build_M()

    def _build_Y(self):
        """Y_F with basis eps_H and the maps varsigma, pi, chi in each degree."""
        self.Y = {}
        for F in self.K:
            basis = {}
            for H in self.S:
                if F <= H:
                    basis.setdefault(len(H) - len(F), []).append(H)
            zmax = max(basis) if basis else -1
            dmat = {}
            for z in range(zmax + 1):
                src = basis.get(z, [])
                tgt = basis.get(z + 1, [])
                idx = {H: i for i, H in enumerate(tgt)}
                M = [[Fraction(0)] * len(src) for _ in tgt]
                for j, H in enumerate(src):
                    for v in self.V:
                        if v in H:
                            continue
                        G = H | {v}
                        if G in idx:
                            M[idx[G]][j] += sign_insert(v, H)
                dmat[z] = M
            sdr = {}
            for z in range(zmax + 1):
                n = len(basis.get(z, []))
                # cocycles Z, coboundaries B
                Zb = nullspace(dmat[z], n) if dmat[z] else [
                    [Fraction(int(i == k)) for i in range(n)] for k in range(n)]
                prev = dmat.get(z - 1)
                Bb = []
                if prev:
                    cols = [[prev[i][j] for i in range(n)] for j in range(len(prev[0]))]
                    for c in cols:
                        if rank(Bb + [c]) > len(Bb):
                            Bb.append(c)
                Hb = []
                for c in Zb:
                    if rank(Bb + Hb + [c]) > len(Bb) + len(Hb):
                        Hb.append(c)
                Cb = []
                for k in range(n):
                    c = [Fraction(int(i == k)) for i in range(n)]
                    if rank(Bb + Hb + Cb + [c]) > len(Bb) + len(Hb) + len(Cb):
                        Cb.append(c)
                sdr[z] = (Bb, Hb, Cb)
            self.Y[F] = (basis, dmat, sdr)

    def coords(self, F, z, vec):
        """Split vec in Y_F^z into (B, H, C) coordinates."""
        Bb, Hb, Cb = self.Y[F][2][z]
        c = solve(Bb + Hb + Cb, vec)
        return c[:len(Bb)], c[len(Bb):len(Bb) + len(Hb)], c[len(Bb) + len(Hb):]

    def chi(self, F, z, vec):
        """chi_F : Y_F^z -> Y_F^{z-1}; inverse of d on the coboundaries, zero elsewhere."""
        basis, dmat, sdr = self.Y[F]
        nprev = len(basis.get(z - 1, []))
        if z == 0 or nprev == 0:
            return [Fraction(0)] * nprev
        b, h, c = self.coords(F, z, vec)
        Bb = sdr[z][0]
        Cprev = sdr[z - 1][2]
        # images d(Cprev) form a basis of B in some order; express B part
        dC = [[sum(dmat[z - 1][i][j] * cv[j] for j in range(nprev))
               for i in range(len(vec))] for cv in Cprev]
        bvec = [sum(b[k] * Bb[k][i] for k in range(len(Bb))) for i in range(len(vec))]
        if not any(bvec):
            return [Fraction(0)] * nprev
        cc = solve(dC, bvec)
        return [sum(cc[k] * Cprev[k][i] for k in range(len(Cprev))) for i in range(nprev)]

    def _build_M(self):
        """M^z_{GF} : H_z(F) -> H_{z+1}(G), as matrices, by the chain formula."""
        self.Hdim = {(F, z): len(self.Y[F][2][z][1]) if z in self.Y[F][2] else 0
                     for F in self.K for z in range(self.e + 2)}
        self.M = {}
        for F in self.K:
            for z in range(self.e + 1):
                if self.Hdim[(F, z)] == 0:
                    continue
                Hb = self.Y[F][2][z][1]
                for k, h in enumerate(Hb):
                    # current element: dict G -> vector in Y_G^z
                    cur = {F: (z, list(h))}
                    while cur:
                        nxt = {}
                        for G, (zz, vec) in cur.items():
                            for v in sorted(G):
                                G2 = G - {v}
                                # partial: eps_H (x) phi_G -> (-1)^{|H|} sign eps_H (x) phi_{G2}
                                s = (-1) ** sum(1 for u in G if u < v)
                                basisG = self.Y[G][0][zz]
                                z2 = zz + 1
                                basis2 = self.Y[G2][0].get(z2, [])
                                idx = {H: i for i, H in enumerate(basis2)}
                                out = [Fraction(0)] * len(basis2)
                                for i, H in enumerate(basisG):
                                    if vec[i]:
                                        out[idx[H]] += (-1) ** len(H) * s * vec[i]
                                # record pi of it
                                if any(out):
                                    _, hc, _ = self.coords(G2, z2, out)
                                    key = (G2, F, z)
                                    mat = self.M.setdefault(
                                        key, [[Fraction(0)] * self.Hdim[(F, z)]
                                              for _ in range(self.Hdim[(G2, z2)])])
                                    for i in range(len(hc)):
                                        mat[i][k] += hc[i]
                                    # continue with -chi
                                    ch = self.chi(G2, z2, out)
                                    ch = [-x for x in ch]
                                    if any(ch):
                                        old = nxt.get(G2)
                                        if old:
                                            ch = [a + b for a, b in zip(old[1], ch)]
                                        nxt[G2] = (zz, ch)
                        cur = {G: val for G, val in nxt.items() if any(val[1])}
        # note: after -chi the degree goes back to zz, the next partial raises it again

    # exterior algebra helpers
    def wedge_basis(self, D):
        return list(combinations(range(self.e), D))

    def UF_basis(self, F, X, D):
        """Basis of wedge^D U_F inside wedge^D E^*, as coordinate vectors on f^*_J."""
        rows = [[X[i][v] for i in range(self.e)] for v in sorted(F)]
        ann = nullspace(rows, self.e) if rows else [
            [Fraction(int(i == k)) for i in range(self.e)] for k in range(self.e)]
        J = self.wedge_basis(D)
        out = []
        for sub in combinations(range(len(ann)), D):
            vec = []
            for Jc in J:
                m = [[ann[s][j] for j in Jc] for s in sub]
                vec.append(T.det(m) if D else Fraction(1))
            out.append(vec)
        return out

    def CD(self, X, D):
        """C^D: terms[z] is the list of basis triples (F, k, u) of C^D_z, and d[z] the matrix of d^z."""
        U = {F: self.UF_basis(F, X, D) for F in self.K}
        terms = {}
        for z in range(self.e + 1):
            terms[z] = [(F, k, u) for F in self.K for k in range(self.Hdim[(F, z)])
                        for u in range(len(U[F]))]
        d = {}
        for z in range(self.e):
            src, tgt = terms[z], terms.get(z + 1, [])
            idx = {t: i for i, t in enumerate(tgt)}
            mat = [[Fraction(0)] * len(src) for _ in tgt]
            for j, (F, k, u) in enumerate(src):
                for G in self.K:
                    key = (G, F, z)
                    if key not in self.M or not U[G]:
                        continue
                    coeff = solve(U[G], U[F][u])
                    for i2, row in enumerate(self.M[key]):
                        if row[k] == 0:
                            continue
                        for u2, c in enumerate(coeff):
                            if c:
                                mat[idx[(G, i2, u2)]][j] += row[k] * c
            d[z] = mat
        return terms, d

    def cohomology(self, X, D):
        terms, d = self.CD(X, D)
        out = {}
        for z in range(self.e + 1):
            b = len(terms[z])
            rz = rank(d[z]) if z in d and d[z] and terms.get(z + 1) else 0
            rprev = rank(d[z - 1]) if z - 1 in d and d[z - 1] and terms[z] else 0
            out[z] = b - rz - rprev
        return out


def compare(K, Lp, X, e, Dmax=None):
    """Return (ok, data): ok is True if dim H^z(C^D) = dim H_{D-z}(Theta; C[K, L'])_D
    for 0 <= z <= D and 0 <= D <= Dmax (default e)."""
    data = Data(K, Lp, e)
    S = set(data.S)
    ok = True
    for D in range(0, (Dmax if Dmax is not None else e) + 1):
        kos = T.koszul_homology(X, S, D)
        coh = data.cohomology(X, D)
        for p in range(D + 1):
            if kos[p] != coh.get(D - p, 0):
                ok = False
                print("mismatch", D, p, kos[p], coh.get(D - p, 0))
    return ok, data


# ---------------------------------------------------------------- cycle order
def cycle_order(data, X, D, z, enumerate_tau=True):
    """k_z by the direct rank, and mu + ell - rank Q by the bipartite graph.

    The frame is the standard basis of Q^e, so alpha_{iv} = X[i][v].
    """
    e = data.e
    # T = ker M^z on all faces
    blocks = [(F, k) for F in data.K for k in range(data.Hdim[(F, z)])]
    tblocks = [(G, k) for G in data.K for k in range(data.Hdim[(G, z + 1)])]
    tidx = {t: i for i, t in enumerate(tblocks)}
    Mz = [[Fraction(0)] * len(blocks) for _ in tblocks]
    for j, (F, k) in enumerate(blocks):
        for G in data.K:
            key = (G, F, z)
            if key in data.M:
                for i2, row in enumerate(data.M[key]):
                    Mz[tidx[(G, i2)]][j] += row[k]
    Tb = nullspace(Mz, len(blocks)) if tblocks else [
        [Fraction(int(i == k)) for i in range(len(blocks))] for k in range(len(blocks))]
    dimT = len(Tb)
    # coordinates on T: x = sum t_a Tb[a]
    VK = data.V
    gam = {}
    for v in VK:
        # T(V \ v): t with components zero on faces containing v
        rows = [[Tb[a][j] for a in range(dimT)] for j, (F, k) in enumerate(blocks) if v in F]
        sub = nullspace(rows, dimT) if rows else [
            [Fraction(int(i == k)) for i in range(dimT)] for k in range(dimT)]
        # linear forms on T vanishing on sub: annihilator of sub in (Q^dimT)^*
        forms = nullspace(sub, dimT) if sub else [
            [Fraction(int(i == k)) for i in range(dimT)] for k in range(dimT)]
        gam[v] = forms
    # graph
    lefts = list(combinations(range(e), D))
    rights = [(v, I, k) for v in VK for I in combinations(range(e), D - 1)
              for k in range(len(gam[v]))]
    edges = []
    for (v, I, k) in rights:
        for i in range(e):
            if i in I or X[i][v] == 0:
                continue
            J = tuple(sorted(I + (i,)))
            sg = (-1) ** sum(1 for j in I if j < i)
            edges.append(((v, I, k, i), J, (v, I, k), sg, Fraction(X[i][v])))
    nodes = [('L', J) for J in lefts] + [('R', r) for r in rights]
    nid = {x: i for i, x in enumerate(nodes)}
    # spanning forest by a stack-based traversal, and potentials g
    adj = {x: [] for x in nodes}
    for idx_e, (_, J, r, sg, al) in enumerate(edges):
        adj[('L', J)].append((idx_e, ('R', r)))
        adj[('R', r)].append((idx_e, ('L', J)))
    g = {}
    forest = set()
    for root in nodes:
        if root in g:
            continue
        g[root] = Fraction(1)
        queue = [root]
        while queue:
            x = queue.pop()
            for idx_e, y in adj[x]:
                if y in g:
                    continue
                al = edges[idx_e][4]
                # alpha g_J = g_r
                if x[0] == 'L':
                    g[y] = al * g[x]
                else:
                    g[y] = g[x] / al
                forest.add(idx_e)
                queue.append(y)
    cyc = [i for i in range(len(edges)) if i not in forest]
    lam = [edges[i][4] * g[('L', edges[i][1])] / g[('R', edges[i][2])] for i in cyc]
    b = len(cyc)
    # Psi in variables (u_e, w_e)
    ne = len(edges)
    rows = []
    for J in lefts:
        EJ = [i for i in range(ne) if edges[i][1] == J]
        if not EJ:
            continue
        # gamma_J matrix: rows = edges at J, columns = coordinates of T
        G = [[sum(gam[edges[i][0][0]][edges[i][0][2]][a] * 0 for a in range(1))] for i in EJ]
        G = [[gam[edges[i][0][0]][edges[i][0][2]][a] for a in range(dimT)] for i in EJ]
        # left null vectors of G give conditions on u
        Gt = [[G[r][c] for r in range(len(EJ))] for c in range(dimT)]
        for y in nullspace(Gt, len(EJ)):
            row = [Fraction(0)] * (2 * ne)
            for r, i in enumerate(EJ):
                row[i] = y[r]
            rows.append(row)
    for r in rights:
        row = [Fraction(0)] * (2 * ne)
        for i in range(ne):
            if edges[i][2] == r:
                row[ne + i] = Fraction(edges[i][3])
        if any(row):
            rows.append(row)
    for i in forest:
        row = [Fraction(0)] * (2 * ne)
        row[i] = Fraction(1)
        row[ne + i] = Fraction(-1)
        rows.append(row)
    Psi = nullspace(rows, 2 * ne)
    proj = [[vec[i] for i in cyc for vec_ in [0]] + [] for vec in Psi]
    proj = []
    for vec in Psi:
        row = []
        for i in cyc:
            row += [vec[i], vec[ne + i]]
        proj.append(row)
    ell = rank(proj) if proj and proj[0] else 0
    ker_pr = len(Psi) - ell
    ker_gam = 0
    for J in lefts:
        EJ = [i for i in range(ne) if edges[i][1] == J]
        G = [[gam[edges[i][0][0]][edges[i][0][2]][a] for a in range(dimT)] for i in EJ]
        ker_gam += dimT - (rank(G) if G and G[0] else 0)
    mu = ker_gam + ker_pr
    # basis of P and Q
    Pb = []
    for row in proj:
        if rank(Pb + [row]) > len(Pb):
            Pb.append(row)
    Qrows = []
    for j in range(b):
        Qrows.append([Pb[a][2 * j + 1] - lam[j] * Pb[a][2 * j] for a in range(len(Pb))])
    rQ = rank(Qrows) if Qrows and Qrows[0] else 0
    # direct k_z
    terms, d = data.CD(X, D)
    kz = len(terms[z]) - (rank(d[z]) if d.get(z) and d[z] and terms.get(z + 1) else 0)
    # independent check of the order side: build the polynomials Pi_{S2 S1}
    # from the minors of B and evaluate the derivatives at lambda needed to determine the minimum
    ellB = len(Pb)
    Bmat = [[Pb[a][r] for a in range(ellB)] for r in range(2 * b)]  # 2m x ell, rows xi_1, eta_1, ...

    def det(M):
        return T.det(M) if M else Fraction(1)

    min_tau = None
    witness = None
    for s2 in (range(ellB // 2 + 1) if enumerate_tau else []):
        s1 = ellB - 2 * s2
        for S2 in combinations(range(b), s2):
            rest = [j for j in range(b) if j not in S2]
            for S1 in combinations(rest, s1):
                # b(S2,S1,S') for all S' subset of S1
                bval = {}
                for t in range(s1 + 1):
                    for Sp in combinations(S1, t):
                        rows = []
                        for j in sorted(S2 + S1):
                            if j in S2:
                                rows += [Bmat[2 * j], Bmat[2 * j + 1]]
                            elif j in Sp:
                                rows.append(Bmat[2 * j])
                            else:
                                rows.append(Bmat[2 * j + 1])
                        bval[Sp] = det(rows)
                for t0 in range(s1 + 1):
                    if min_tau is not None and s2 + t0 >= min_tau:
                        break
                    for S0 in combinations(S1, t0):
                        val = Fraction(0)
                        for Sp, bv in bval.items():
                            if set(S0) <= set(Sp):
                                term = (-1) ** len(Sp) * bv
                                for j in Sp:
                                    if j not in S0:
                                        term *= lam[j]
                                val += term
                        if val != 0:
                            min_tau = s2 + t0
                            witness = (S2, S1, S0, val)
                            break
    if ellB == 0:
        min_tau = 0
    if not enumerate_tau:
        return dict(kz=kz, mu=mu, ell=ell, b=b, rankQ=rQ, dimT=dimT,
                    min_order=ell - rQ, Bmat=Bmat, lam=lam,
                    check=(kz == mu + ell - rQ))
    return dict(kz=kz, mu=mu, ell=ell, b=b, rankQ=rQ, dimT=dimT,
                min_order=ell - rQ, min_tau_direct=min_tau, witness=witness,
                check=(kz == mu + ell - rQ and min_tau == ell - rQ))
