# Verification scripts for "Variation of the columns in the Koszul complexes"

These scripts check the examples of Section 6 of the paper
R. Nakano, *Variation of the columns in the Koszul complexes for logarithmic series solutions of homogeneous A-hypergeometric systems*.
All the arithmetic is exact (Python fractions, and SymPy for one check).
The main values stated in the paper are checked by `assert` statements, so a script that finishes without an error has reproduced them.

| Script | Checks |
| --- | --- |
| `example_jump.py` | Example 6.1: the complexes `Delta_w` and `Gamma`, `P_Lambda` at `A`, `X_1` and `X_0` (`2+t`, `2+t`, `2+2t`), the rank of `Q` for the standard basis (`4` at `X_1`, `3` at `X_0`), the gcd of the 6-minors along the curves, `u^k` up to a nonzero constant for `k = 1, 2`, and `(mu, ell, m)` in the basis `x_1, x_2, x_3` |
| `example_filtration.py` | Example 6.2: Table 2 and its changes, the spaces `H^z(Y_F)`, the maps `T^2`, the ranks `0, 1, 1` of the differential on `E^1` at `X_g`, `X_a`, `X_b`, the rank `8` of the `12 x 11` matrix of `d^1` for `D = 1` and the rank `7` without the chains of length two at `X_b`, the dimensions `1, 1, 1` and `1, 2, 2` along the curves, the graph at `X_2` and `X_3` (`rank Q = 9, 8`), and the cocycles and the linear form `kappa` used in the text |
| `cost.py` | Remark 6.3: the sizes `7 x 6`, `3 x 2`, `10 x 4` and `34 x 52`, `4 x 4`, `21 x 9`, and `b_1 = 8 > 0`; it also prints running times, which are not used in the paper |
| `relative_links.py` | the complexes `Y_F`, the maps of (3.3), the map `T` of (3.5), the complex `C^D` and the graph of Section 4 (used by the scripts above) |
| `gkz_tools.py` | regular triangulations, semigroup membership by a bounded search, and Koszul complexes of Stanley-Reisner modules of relative simplicial complexes from their monomial bases (used by the scripts above) |

## How to run

From this directory:

```sh
python3 example_jump.py &&
python3 example_filtration.py &&
python3 cost.py
```

From another directory, run `python3 /path/to/verification/example_jump.py` and so on; Python then finds the modules `gkz_tools.py` and `relative_links.py` in the directory of the script.
Do not run them with `python3 -O`, which removes the `assert` statements; the scripts stop with a message if they are run that way.

The checks were run with Python 3.13.5 and SymPy 1.14.0 (2026-12-17); `example_jump.py` took about 2 seconds, `example_filtration.py` about 13 seconds and `cost.py` about 2 seconds.
Only `example_jump.py` needs SymPy.

## Indices

The code indexes the columns, the vertices and the rows from `0`; the paper indexes them from `1`.

| Paper | Code |
| --- | --- |
| column `x_j`, `a_j`, vertex `j` | index `j - 1` (for example `x_1`, `x_5` of Example 6.1 are `X[i][0]`, `X[i][4]`) |
| face `{1,2,4}` | `frozenset({0, 1, 3})` |
| basis vector `f_i` of `C^e` | index `i - 1` |
| edge `gamma_j` outside the spanning forest, `j = 1, ..., m` | index `j - 1` |
| rows `2j-1`, `2j` of the matrix `B` (rows of `xi_j`, `eta_j`) | rows `2j-2`, `2j-1` |

The printed output numbers the columns, vertices, faces and edges from `1`, as in the paper.
Filtration indices `r` and degrees `D`, `z`, `p` are the same in the paper and in the code.

## Names in the code

Some names in `relative_links.py` come from an earlier draft.

| Paper | Code |
| --- | --- |
| pair `Upsilon` in `Sigma`, `S = Sigma - Upsilon`, rank `e` | `Data(K, Lp, e)`, `K`, `Lp`, `S` |
| `dim H^z(Y_F)` | `Hdim[(F, z)]` |
| `T^z_{GF}` of (3.5) | `M[(G, F, z)]` |
| `wedge^D E_F^perp` | `UF_basis(F, X, D)` |
| `Z = ker T^z`, forms `psi_{v,k}` | `Tb`, `dimT`, `gam[v]` in `cycle_order` |
| `m`, edges `gamma_j` outside the forest, products `lambda_j` | `b`, `cyc`, `lam` |
| coordinates `xi`, `eta` | the variables `u_e`, `w_e` of `Psi` |
| basis of `W`, matrices `B` and `Q` | `Pb`, `Bmat`, `Qrows` |
