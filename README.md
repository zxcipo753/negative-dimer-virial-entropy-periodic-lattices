# Negative Dimer Entropy Corrections and Virial Coefficients on Vertex-Transitive Bipartite Lattices of Every Rank at Least Two

Peiwei Wu and Qian Peng · 2026-12-30

[Read the paper](main.pdf) · [TeX source](main.tex) · [Exact verifier](verify.py) · [Citation](CITATION.cff)

For every integer $d\ge 2$, each construction gives a connected, simple,
vertex-transitive bipartite graph with a free, cofinite $\mathbb Z^d$ action
and ball growth of order $R^d$. Both positivity conjectures in
[Federbush v5, I.4 and II.3](https://arxiv.org/abs/2105.10772v5) fail on each
graph. The first negative indices are independent of the chosen rank.

| Cell | Degree | First negative entropy correction | First negative virial coefficient |
| --- | ---: | ---: | ---: |
| $K_{4,4}$ | 5 | $a_{25}$ | $m_{45}$ |
| $K_{6,6}$ | 7 | $a_{18}$ | $m_{35}$ |

Here $p$ is the fraction of covered vertices. The coefficients $m_k$ expand
pressure per vertex in powers of $p$. The $a_k$ expand the entropy per
vertex after subtraction of the mean-field term in equation (2).
The identity $m_k=1/k-(k-1)a_k$ for $k\ge2$ forces the two failures
to occur at different indices.

The matrix coordinate fixes the local matching calculation, and the
affine coordinate supplies the periods. Section 2 gives the generators,
the site symmetries and a crossing-free periodic straight-line embedding
in three dimensions for the degree-seven graph. Section 3 proves the
thermodynamic and fixed-density limits near zero and exact agreement
through the required order on every indicated finite periodic quotient.

[Lunars Research](https://github.com/DiscreteAlias/monomer-dimer-virial/blob/5e37cc2cfc80928a7f7f98fc92a2875f3db7ee70/paper/Monomer-Dimer-Signs.tex)
found sign changes on unit-contact lattices in ranks four and six,
including examples of degree four.
[Sections 12–13 of their audit](https://github.com/DiscreteAlias/monomer-dimer-virial/blob/5e37cc2cfc80928a7f7f98fc92a2875f3db7ee70/audit/Dimensions.tex#L323-L354)
describe separate constructions in arithmetic progressions of ranks.
The [degree-five calculation in Section 12](https://github.com/DiscreteAlias/monomer-dimer-virial/blob/5e37cc2cfc80928a7f7f98fc92a2875f3db7ee70/audit/previous/verify.log#L11-L13)
gives the same two exact coefficients as Theorem 1.
Theorems 1 and 2 cover degrees five and seven, respectively, in every
rank starting at two. The ordinary hypercubic lattices lie outside
these constructions.

## Reproduce the calculations

Run from this directory with Python 3 and assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The verifier uses integers and `fractions.Fraction`. It reads no files and
requires no third-party packages. A successful run prints the four exact
fractions, three square-cell controls and `All exact checks passed.` It
exits with status zero and writes nothing to standard error.

- `transvections` and `reflections` check the matrix identities, local
  induction steps and bounds excluding reduced words through lengths 91
  and 71. The word arguments in Section 2 apply to all such words.
- `geometry` checks the signed edge rules, degree, site orbits, conjugacies
  and translation vectors in the small ranks $d\in\{2,3\}$ for degree five
  and $d\in\{2,3,7\}$ for degree seven. Section 2 proves the all-rank
  assertion algebraically for every $d\ge2$. The embedding is proved there
  by a finite genericity argument.
- `tree_series` compares vertex deletion and triangular extraction with
  whole-cell matching polynomials and Lagrange inversion. It checks the
  density after composition and every coefficient through orders 45 and
  35, respectively. For $K_{4,4}$ a labelled edge-subset count gives a
  third route. Section 4 describes the arithmetic and the checks on
  strict positivity at all earlier orders.
- `controls` checks $a_{10}$ and $m_{30}$ for a strip, a tree of squares
  and a two-axis graph. The strip calculation uses both transfer matrices
  and vertex deletion on rings of 62 and 63 cells. The two-axis calculation
  keeps track of deleted sites to account for returns to previous cells.

## Check the files and build the paper

Verify the distributed files before recompiling. A local PDF build can
have a different creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic -X compile main.tex
```

The checksum list covers the citation, this guide, the paper, its source
and the verifier. Correspondence may be addressed to
[Qian Peng](mailto:qianpeng@student.unimelb.edu.au).
