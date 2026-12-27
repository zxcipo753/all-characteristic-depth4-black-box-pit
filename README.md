# Specializing products of bounded-degree polynomials over arbitrary fields

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

## Result

The paper gives a deterministic black-box polynomial identity test for a sum of at most $k$ products of polynomials of total degree at most $\delta$. The formal degree bound $d$ limits the sum of the factor degrees in each product, counting repetitions. The test uses only $n,k,\delta,d$ and an evaluation oracle. Small fields can require extension-field queries because the test concerns formal identities.

Put $\ell=\min(n,k-1)$, $m=n-\ell$, $B=\delta^{\ell+1}$ and $M=\binom{m+B}{B}$. Theorem 1 bounds the number of queries by

$$
\binom{n}{\ell}\binom{\ell+d}{d}\bigl(1+d(M-1)\bigr).
$$

For each choice of $\ell$ free coordinates, the construction combines a simplex grid on those coordinates with a polynomial curve through a second simplex grid on the remaining coordinates. When $m=0$, only the free grid is needed. The query count and construction cost are polynomial in $n,d$ for fixed $k,\delta$. With a promise that the ratios of the nonzero gates have transcendence degree at most $b$, one can use $\ell=\min(n,b)$ regardless of the number of gates.

Theorem 2 proves the specialization criterion. Theorem 5 shows that its degree threshold is sharp when the free coordinates are prescribed. The example gives no lower bound on arbitrary hitting sets. General depth-three PIT with unrestricted top fan-in remains outside the polynomial-time guarantee.

## Reproduce the finite checks

Run the following from the directory containing the paper with Python 3.8 or later. The program uses the standard library, a fixed random seed and exact arithmetic. It requires no network or input files. Keep assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -B verify.py
```

A successful run ends in `PASS` and exits with status 0. The program checks symbolic norm identities, repeated joint diagonals, the degree threshold, finite coefficient ranks, interpolation and hitting-set evaluations. Thirty additional trials, sampled with replacement, test specialization of product families.

For four quadratic products of formal degree four, the full grid sizes include repeated positions.

| Field | Variables | Curve values | Query positions |
| --- | ---: | ---: | ---: |
| $\mathbb Q$ | 4 | 65 | 9,100 |
| $\mathbb F_{1009}$ | 5 | 609 | 213,150 |
| $\mathbb F_{2^{16}}$ | 5 | 609 | 213,150 |

A separate degree-66 example checks 10,033 curve values at one fixed free triple. The first nonzero value is at index 153, immediately after the interpolation nodes. Section 9 gives the precise scope of the computations. The general assertions about valuations, independence and hitting sets follow from the proofs in the paper.

## Build and integrity

Check the distributed files before rebuilding. The manifest covers the six other files, including the hidden Zenodo metadata file.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

Build the self-contained LaTeX source with Tectonic. The bibliography is included in the source. A local rebuild can change PDF metadata and its checksum.

```sh
tectonic main.tex
```
