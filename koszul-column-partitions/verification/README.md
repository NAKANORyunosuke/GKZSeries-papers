# Verification scripts for "Partitions of the columns in the Koszul complexes"

These scripts check the examples of Section 9 of the paper
R. Nakano, *Partitions of the columns in the Koszul complexes for logarithmic series solutions of homogeneous A-hypergeometric systems*.
All the arithmetic is exact (Python fractions).
The main values stated in the paper are checked by `assert` statements, so a script that finishes with `all checks passed` has reproduced them.

| Script | Checks |
| --- | --- |
| `example_partition.py` | Example 9.1: the maximal faces `{1,2,4}` and `{2,3,4}` of `Delta_w`, `Gamma = {∅, {1}, {3}}`, the relations `beta + 3a_2 = 2a_5 + 2a_6` and `beta + 3a_4 = 2a_7 + 2a_8`, `|det| = 16` on both faces, `P_{Lambda_0}` at `A`, at a matrix with random entries and at a matrix with `x_3 = 3x_1` (`2+t`, `2+t`, `2+2t`), the ranks `6`, `6`, `5` of the Koszul differential `N_(1) ⊗ E^* → N_(2)`, and the nonzero spaces `H^z(Y_F)` |
| `example_strict.py` | Example 9.2: the maximal faces, `Gamma = {∅, {1}, {2}, {3}, {4}}`, the rotation `g_0` and the relations along the edges, `P_{Lambda_0} = 5` at `A`, at matrices with random entries and at two special matrices, the nonzero spaces `H^z(Y_F)`, and the vertices `{1}, …, {4}` of the graph for `D = 2` |
| `relative_links.py` | the complexes `Y_F` and their Koszul complexes (used by the scripts above) |
| `gkz_tools.py` | regular triangulations, semigroup membership by a bounded search, and Koszul complexes of Stanley-Reisner modules of relative simplicial complexes from their monomial bases (used by the scripts above) |

`relative_links.py` and `gkz_tools.py` are the same files as in `koszul-column-variation/verification/`.

## How to run

From this directory:

```sh
python3 example_partition.py &&
python3 example_strict.py
```

From another directory, run `python3 /path/to/verification/example_partition.py` and so on; Python then finds the modules `gkz_tools.py` and `relative_links.py` in the directory of the script.
Do not run them with `python3 -O`, which removes the `assert` statements; the scripts stop with a message if they are run that way.
The scripts need only the Python standard library.

The checks were run with Python 3.13.5 (2026-12-19); each script took about 2 seconds.

## Indices

The code indexes the columns from `0`; the paper indexes them from `1`, and the printed output does the same.
For example, the face `{1,2,4}` is `frozenset({0, 1, 3})` in the code.

In `example_partition.py`, the weight is the integer vector `1000·w0 + (3,7,1,5,2,11,13,17)`.
The paper uses a real weight close to `w0`; both give the same complex `Delta_w`.
