# Specializing products of bounded-degree polynomials over arbitrary fields

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

**The [current manuscript source](main.tex) contains revisions beyond the [archived PDF](main.pdf).** The PDF reproduces the earlier text deposited at [Zenodo 25694369](https://doi.org/10.5281/zenodo.25694369). The revised source has not been typeset in this copy.

[Verification program](verify.py) · [Citation metadata](CITATION.cff) · [GitHub repository](https://github.com/zxcipo753/all-characteristic-depth4-black-box-pit) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25692939)

## Main result

We test formal polynomial identities for sums of at most $k$ products in $n$ variables. Each factor has total degree at most $\delta$. The sum of factor degrees in each product is at most $d$, counting repetitions. The construction works over arbitrary fields. Over a small finite field the oracle may need to accept extension-field points.

Write $\ell=\min(n,k-1)$. The moving affine section in Theorem 1 gives a deterministic black-box hitting set of size at most

$$
\binom{\ell+d}{d}\bigl(1+d(H-1)\bigr)
\le C(k,\delta)n^\delta(d+1)^k.
$$

The section is chosen from the bounds and the grid scalars alone. Field operations for point construction are counted separately. With a supplied upper bound $\rho$ on the transcendence degree of the ratios, use $\ell=\min(n,\rho)$ and replace $k$ by $\rho+1$.

Equations (12)–(16) specify $H$ independently of $d$. For fixed $\delta$, $\log_2 C=O_\delta(k^{1+\delta!})$. For quadratics, Section 7 gives $H\le n^2 2^{6k^3}$. The leading constant 6 is asymptotically exact for these size formulas. A direct grid in (14a) gives polynomial time for fixed $\delta$, polylogarithmic $k$ in $n$ and $d=O(\log n/\log\log n)$.

## What changed

The [first preprint](https://doi.org/10.5281/zenodo.25692940) used a joint norm and a fixed-coordinate construction, including the rank promise and sharpness example. The archived manuscript added short projections, moving sections and degree bounds for universal maps. For four quadratic products, the power of $n$ falls from 19 in the fixed-coordinate bound (4) to 2. The new prefactor can be large. At $d=16$ the fixed-coordinate bound is smaller at $n=100$, while the rectangular compressed bound is smaller at $n=500$. Dense interpolation beats both at these two dimensions. For the compressed direct grid in Section 7 the first improvement over the dense count occurs at $n=1072$ for $n\ge3$ and $d=16$. These are counts with repetitions.

The current source uses the separate column degrees in a smaller final grid (2a). Section 7 eliminates affine entries at every degree and tightens the quadratic estimate. Section 8 distinguishes explicit bounds from the number of points needed if efficient construction is dropped. The separate formal companion to the archived manuscript concerns selected results of that earlier text only.

## Optimality and scope

- **Same-field queries.** Over an infinite field put $N_i=\binom{n+i}{i}$ and $d=q\delta+h$, $0\le h<\delta$. The exact minimum for one product is $M=q(N_\delta-1)+N_h$, attained explicitly in characteristic zero. For at most $k$ products the minimum lies in $[M,kM]$ by a nonconstructive argument. Thus the explicit test has the optimal power of $n$ for fixed $k,\delta,d$ with $d\ge\delta$. This comparison does not bound the number of extension-field evaluations.
- **Parameter degree.** For $k\ge2$ over an infinite field, a universal substitution faithful for gate ratios and affine in $b=\ell$ free variables has optimal degree $\Theta_{k,\delta}(n^\delta)$ in its one additional parameter, uniformly for $d\ge\delta$. For another fixed $b$, the dimension lower bound is $\Omega_{b,\delta}(n^\delta)$. Padding works when $b\ge\ell$.
- **Total degree.** With $k,\delta,d$ fixed, $k\ge2$, $d\ge\delta$, and a fixed number $a\ge k-1$ of variables, Theorem 2 gives the optimal order $\Theta_{k,\delta,d,a}(n^{\delta/a})$ for arbitrary universal polynomial substitutions over an infinite field.
- **Prescribed coordinates.** Corollary 1 gives the sufficient parameter threshold $\delta^{r+1}$ for $r$ independent ratios. The telescope in Section 9 takes $k=r+1$ and requires $d\ge\delta^k$. Its sharpness concerns the prescribed choice of free coordinates.

## Reproduce the finite checks

Run from this directory with Python 3.8 or later and assertions enabled. The program uses only the standard library, fixed random seeds and exact arithmetic. It reads no external files.

~~~sh
OMP_NUM_THREADS=1 python3 -B verify.py
~~~

The program runs the fixed-coordinate and moving-section tests in sequence. Success ends with **PASS** and exit status 0. Section 10 describes which instances are checked. The proofs establish the universal statements.

| Example | What is checked |
| --- | --- |
| Norms and projections | Coefficient values, joint roots with multiplicities, small marginals and parity examples |
| Specialization | Telescoping identities, finite relation spaces including ranks over $\mathbb F_2(b)$, and interpolation away from the nodes |
| Moving sections | For $(n,k,\delta,d)=(4,2,1,3)$ the rectangular and reduced grids use 460 and 250 positions. The same sample circuits are tested on both. |
| Degree descent | Reduced widths, mixed cubic coefficients and the quadratic prefactor |
| One product | Small degree partitions and unisolvence of the eight-point example for $(n,\delta,d)=(2,2,3)$ |
| Local tests | Truncated lengths and tensor Taylor interpolation over $\mathbb Q,\mathbb F_2,\mathbb F_3$ |

## Integrity and build

The manifest covers the other six files, including the archived PDF and the hidden Zenodo metadata. Check it before rebuilding. Rebuilding replaces the archived PDF and changes its digest.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
~~~

The bibliography is included in the LaTeX source. The preferred citation identifies the archived manuscript. The revised files have no separate release number or DOI.
