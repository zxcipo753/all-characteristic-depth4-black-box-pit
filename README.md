# Specializing products of bounded-degree polynomials over arbitrary fields

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)  
[GitHub repository](https://github.com/zxcipo753/all-characteristic-depth4-black-box-pit) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25692939)

## Main result

We test formal polynomial identities for sums of at most $k$ products in $n$ variables. Each factor has total degree at most $\delta$. The sum of factor degrees in each product is at most $d$, counting repetitions. The construction works over arbitrary fields. Over a small finite field the oracle may need to accept extension-field points.

Write $\ell=\min(n,k-1)$. The moving affine section in Theorem 1 gives a deterministic black-box hitting set of size at most

$$
\binom{\ell+d}{d}\bigl(1+d(H-1)\bigr)
\le C(k,\delta)n^\delta(d+1)^k.
$$

Equations (12)–(14) specify $H$ independently of $d$. For fixed $\delta$, the logarithm of $C$ is polynomially bounded in $k$. For quadratics, Section 7 gives $H\le n^2 2^{40k^3}$. A direct grid in (14a) gives polynomial time for fixed $\delta$, polylogarithmic $k$ in $n$ and $d=O(\log n/\log\log n)$.

For four quadratic products, the power of $n$ falls from 19 in the fixed-coordinate bound (4) to 2. The new prefactor can be large. At $d=16$ the fixed-coordinate bound is smaller at $n=100$, while the compressed moving bound is smaller at $n=500$. The program checks these two comparisons arithmetically.

## Optimality and scope

- **Evaluation points.** When $d\ge\delta$, one gate includes every polynomial of degree at most $\delta$. Same-field evaluation therefore requires at least $\binom{n+\delta}{\delta}$ points. Over an infinite field this matches the power of $n$ for fixed $k,\delta,d$.
- **Parameter degree.** For $k\ge2$ over an infinite field, a universal substitution faithful for gate ratios and affine in $b=\ell$ free variables has optimal degree $\Theta_{k,\delta}(n^\delta)$ in its one additional parameter, uniformly for $d\ge\delta$. For another fixed $b$, the dimension lower bound is $\Omega_{b,\delta}(n^\delta)$. Padding works when $b\ge\ell$.
- **Total degree.** With $k,\delta,d$ fixed, $k\ge2$, $d\ge\delta$, and a fixed number $a\ge k-1$ of variables, Theorem 2 gives the optimal order $\Theta_{k,\delta,d,a}(n^{\delta/a})$ for arbitrary universal polynomial substitutions over an infinite field.
- **Prescribed coordinates.** Corollary 1 gives the sufficient parameter threshold $\delta^{r+1}$ for $r$ independent ratios. The telescope in Section 9 takes $k=r+1$ and requires $d\ge\delta^k$. Its sharpness concerns the prescribed choice of free coordinates.

The results leave open a uniform joint polynomial exponent in $k,\delta$ and quasipolynomial testing for general depth-three circuits of unrestricted top fan-in.

## Reproduce the finite checks

Run from this directory with Python 3.8 or later and assertions enabled. The program uses only the standard library, fixed random seeds and exact arithmetic. It reads no external files.

~~~sh
OMP_NUM_THREADS=1 python3 -B verify.py
~~~

The program runs the fixed-coordinate and moving-section tests in sequence. Success ends with **PASS** and exit status 0. Section 10 describes which instances are checked. The proofs establish the universal statements.

| Computation | Scope |
| --- | --- |
| Joint values and small projections | Two sets of upper-orthant counts, 26,332 binary multisets and seven parity pairs |
| Specialization | Ten factored telescopes, 30 product-family trials sampled with replacement and 890 affine parameter pairs |
| Three-gate ratio samples | 36 finite relation spaces through degree two, including eight ranks computed over $\mathbb F_2(b)$ by grouping the two free-variable exponents |
| Fixed-coordinate grids | 9,100 positions over $\mathbb Q$ and 213,150 each over $\mathbb F_{1009}$ and $\mathbb F_{2^{16}}$ |
| Moving sections | Small grids of 460 and 299 positions, direction checks away from the interpolation nodes, and a ten-column quadratic evaluation matrix |
| Direct quadratic grid | 593,125 positions in each of $\mathbb F_{256}$ and $\mathbb F_{101}$, including repetitions |
| Local tests | Truncated lengths and tensor Taylor interpolation over $\mathbb Q,\mathbb F_2,\mathbb F_3$ |

## Integrity and build

The manifest covers the other six files, including the hidden Zenodo metadata. Check it before rebuilding, since a fresh compilation may change PDF metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
~~~

The bibliography is included in the LaTeX source.
