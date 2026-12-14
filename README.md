# Left-invariant metrics of negative Ricci curvature on complex simple Lie groups

[Read the paper (PDF, 144 pages)](paper/Complex_Simple_Ricci.pdf) · [TeX source](paper/Complex_Simple_Ricci.tex) · [Reproduce the checks](REPRODUCING.md) · [中文说明](README.zh-CN.md)

**Zhigang Li**  
Research manuscript · 14 December 2026

## Abstract

Which complex simple Lie groups admit left-invariant Riemannian metrics of strictly negative Ricci curvature? This research manuscript gives a computer-assisted classification: such a metric exists exactly when the complex rank is at least two. The rank-one case is governed by the real six-dimensional Lie algebra sl(2,C). The manuscript shows that every real positive-definite inner product on this Lie algebra gives a Ricci tensor with a positive direction, ruling out even nonpositive Ricci curvature. For higher rank, the manuscript gives explicit metrics in seven complex types and uses earlier constructions for the remaining types.

The finite arithmetic checks are reproducible from the code in this repository. The analytic estimates and the reduction to those checks remain open to independent mathematical review.

**Keywords:** negative Ricci curvature; left-invariant Riemannian metrics; complex simple Lie groups and Lie algebras; SL(2,C); homogeneous Riemannian geometry; computer-assisted proof.

## Classification

**Theorem 1.1.** Let $G$ be a connected complex Lie group with nonabelian simple complex Lie algebra. Regard $G$ as a real Lie group. The following are equivalent.

1. There is a complete left-invariant Riemannian metric $g$ on $G$ with $\operatorname{Ric}_g<0$.
2. There is a left-invariant Riemannian metric $h$ on $G$ with $\operatorname{Ric}_h\preceq 0$.
3. The complex rank of $G$ is at least two.

All inner products are real and positive definite. The inequalities refer to the full Levi–Civita Ricci tensor as a quadratic form. Every left-invariant Riemannian metric is complete. The statement therefore passes to every connected group with the same real Lie algebra. No Hermitian symmetry, right invariance or orthogonality between the Cartan summands is imposed.

## The obstruction in rank one

**Theorem 1.2.** For every real positive definite inner product $g$ on the six-dimensional real Lie algebra $\mathfrak{sl}(2,\mathbb C)_{\mathbb R}$,

$$
\max_{g(X,X)=1}\operatorname{Ric}_g(X,X)>0.
$$

The positive direction may depend on the metric. In particular, a negative semidefinite Ricci tensor with a nontrivial kernel is also excluded.

**Corollary to Theorem 1.2 and Goto–Uesu.** Every left-invariant Riemannian metric on $\mathrm{SL}(2,\mathbb C)$ has indefinite Ricci tensor. With the Ricci endomorphism $R_g=g^{-1}\operatorname{Ric}_g$,

$$
\lambda_{\min}(R_g)<0<\lambda_{\max}(R_g).
$$

Indeed, [Goto and Uesu, Proposition 1 (1981)](https://doi.org/10.2206/kyushumfs.35.65) show that a connected complex Lie group admitting a left-invariant metric with nonnegative Ricci tensor is abelian. This gives a negative direction. Theorem 1.2 gives a positive direction. Zero eigenvalues are allowed. This corollary is recorded here as a consequence of the manuscript.

## The seven higher-rank constructions

The [1983 announcement, p. 68](https://inmabb.criba.edu.ar/revuma/pdf/v31n1y2/p052-083.pdf#page=17) identifies eight complex types outside the classical sufficient condition. One is $A_1$. Proposition 3.1 supplies explicit metrics for the other seven. The [1984 construction of Dotti Miatello, Leite and Miatello](https://doi.org/10.1007/BF00151509) covers the remaining complex types.

| Type | Representative | Real dimension |
|---|---|---:|
| $A_2$ | $\mathrm{SL}(3,\mathbb C)$ | 16 |
| $B_2=C_2$ | $\mathrm{SO}(5,\mathbb C)$ | 20 |
| $B_3$ | $\mathrm{SO}(7,\mathbb C)$ | 42 |
| $C_3$ | $\mathrm{Sp}(3,\mathbb C)$ | 42 |
| $C_4$ | $\mathrm{Sp}(4,\mathbb C)$ | 72 |
| $C_5$ | $\mathrm{Sp}(5,\mathbb C)$ | 110 |
| $G_2$ | $G_2(\mathbb C)$ | 28 |

Here $\mathrm{Sp}(n,\mathbb C)$ acts on $\mathbb C^{2n}$. With the normalization in §3, all seven examples satisfy $\operatorname{Ric}_g<-10^{-5}g$. The rank condition concerns complex simple groups. The classification of arbitrary real simple Lie groups lies outside this result.

## Run the verification

From the repository root, use Python 3.10 or later with assertions enabled. The manuscript checks use only the standard library and run offline.

~~~bash
python -B verification/verify.py
~~~

The last line of a successful run is `PASS: all arithmetic checks completed.` See the [recorded output](results/verify.txt) and the [guide to the proof and independent computations](REPRODUCING.md). The scripts check explicit finite claims. The proof also relies on the analytic estimates in the paper, particularly Proposition 5.1 and Appendices A–Q. No formal proof assistant is assumed.

## Reading guide

| Pages | Content |
|---|---|
| 1–3 | Theorems, historical scope and proof strategy |
| 4–11 | The Ricci formula and seven explicit metrics |
| 12–22 | General real metrics in rank one, interpolation, Gram certificates, coverage and reproduction |
| 23–92 | Boundary estimates, Appendices A–Q |
| 93–104 | Additional analytic argument for a family of mixed metrics |
| 105 | References |
| 106–144 | Complete verification program listings |

For historical context see [E. A. Lauret and C. E. Will, equation (1.1)](https://arxiv.org/abs/1905.12572) and [J. Lauret and C. E. Will, §2.2](https://arxiv.org/abs/1912.06204).

## Citation

Zhigang Li. *Left-invariant metrics of negative Ricci curvature on complex simple Lie groups*. Research manuscript, 14 December 2026.

[Versioned manuscript PDF](https://github.com/zhiyedi/AI-for-math/blob/f14f2449a4ef7162fa6ae0e08a0c86ff1757ac81/paper/Complex_Simple_Ricci.pdf) · [Citation metadata](CITATION.cff)

Please include the commit or release used when citing the computations. For a computational question, identify the script, the relevant section and the output observed.
