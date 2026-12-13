# Reproducing the finite checks

[Overview](README.md) · [中文说明](README.zh-CN.md) · [Paper](paper/Complex_Simple_Ricci.pdf) · [Source](paper/Complex_Simple_Ricci.tex)

All commands below start at the repository root, except for the clean TeX build. The reference runs used Python 3.12.14. Preserve the directory structure when extracting a release. No network, optimization solver or random seed is required to run the manuscript checks.

## 1. Manuscript verification

Use Python 3.10 or later with assertions enabled. Leave the PYTHONOPTIMIZE environment variable unset. Avoid the -O and -OO options.

~~~bash
python -B verification/verify.py
~~~

On Windows, the equivalent command is `py -3 -B verification/verify.py` if the launcher selects Python 3.10 or later.

The [driver](verification/verify.py) verifies SHA-256 digests of the five JSON inputs after normalizing line endings. It then runs each of the following 13 programs in a separate process and stops at the first failure. See [the full reference run](results/verify.txt).

| Part of the paper | Finite assertion | Files |
|---|---|---|
| §3 | Seven metrics, from the structure constants to the full Ricci form | [high.py](verification/high.py) |
| Appendix A | Quadratic forms and scalar refinement | [check_sharp8.py](verification/check_sharp8.py), [check_curveplus8.py](verification/check_curveplus8.py) |
| Appendix C | Two rectangles and 832 positive definite blocks | [check_phase_short.py](verification/check_phase_short.py) |
| Appendix J | Polynomial bounds and a bound on the difference of two parameters | [check_compact_low.py](verification/check_compact_low.py), [check_gapwide.py](verification/check_gapwide.py) |
| Appendix K | Three spectra in each of two ranges | [check_tilt8.py](verification/check_tilt8.py) |
| Appendices L–M | Bernstein coefficients | [check_projection.py](verification/check_projection.py), [check_outer.py](verification/check_outer.py) |
| Appendices N–O | Supplementary arithmetic for large values of the first parameter | [check_thin.py](verification/check_thin.py) |
| Appendix P | Four subdivisions with 162 terminal rectangles | [check_sharp.py](verification/check_sharp.py) |
| Appendix Q | Bivariate polynomial estimates | [check85.py](verification/check85.py) |
| §§7–9 | Ten weights, 71 quartics and their Gram identities | [middle.py](verification/middle.py) |

A successful process exits with status 0 and ends with

~~~text
PASS: all arithmetic checks completed.
~~~

The numbers 15,123 coefficient identities and 6,258 positive pivots refer only to the ten intermediate regions. The five data files contain integer witnesses. The checks establish the required finite identities and signs directly, independently of the procedure used to find those integers.

## 2. Additional checks

These separate implementations were written to cross-check specific parts of the proof. The two rank-one checks use the standard library. The higher-rank check additionally uses NumPy for small integer matrix operations. Its reference run used NumPy 2.3.5.

~~~bash
python -B crosschecks/polynomials.py
python -B crosschecks/coverage.py
python -B crosschecks/recompute.py
~~~

**[Quartic tests](crosschecks/polynomials.py) · [Output](results/polynomials.txt)**

The program reconstructs the real bracket, forms the corrected Ricci expression, expands the ordered contraction and collects monomials. It reads the original [exchange](verification/exchange.json) and [corner](verification/corners.json) witnesses. It recovers scaled Gram entries directly over rational numbers and takes Schur complements in reverse order. The 10 weight matrices have order 72. The 71 Gram matrices have order 78. The checks cover $71\cdot213=15{,}123$ coefficient identities and $10\cdot72+71\cdot78=6{,}258$ pivots.

**[Coverage](crosschecks/coverage.py) · [Output](results/coverage.txt)**

This checks the implication from Proposition 5.1 to membership in the union of the ten regions in Table 1. Each threshold is kept separately. For each intervening open interval the truth values of the threshold comparisons are constant. After imposing the order of the three parameters, 3,425 of 9,139 cells meet the stated necessary conditions. All 3,425 are covered. The conditions of Proposition 5.1 are assumptions in this calculation. Their derivation is in Appendices A–Q.

**[Seven metrics](crosschecks/recompute.py) · [Output](results/recompute.txt)**

This calculation builds the matrices of §3 and expands their commutators. It uses the direct unimodular Ricci formula and exact rational Schur complements, retaining mixed entries. The lower and upper integers in the output bracket the positive quantity $10^{10}\mu$, where $\mu=-\lambda_{\max}(g^{-1}\operatorname{Ric}_g)$. The lower endpoint is strict. Each metric passes the comparison $\mu>10^{-5}$ at its stated scale.

## 3. Rebuild the manuscript

Copy [Complex_Simple_Ricci.tex](paper/Complex_Simple_Ricci.tex) alone into an empty directory. Use pdfLaTeX with a recent full TeX Live installation. Run the following command three times from that directory to resolve the references and contents.

~~~bash
pdflatex -no-shell-escape -halt-on-error Complex_Simple_Ricci.tex
~~~

The source writes 14 Python files and five JSON files to the build directory. Existing files of the same name may be retained by LaTeX, so a clean directory matters. The PDF embeds these 19 files. Identical copies are provided in [verification](verification/) for readers whose PDF viewers hide attachments. A rebuild may differ in timestamps and PDF metadata.

## 4. Scope of verification

The programs check the arithmetic assertions described above. A mathematical review must also address the normal form for general real metrics, the estimates near degenerating metrics, the hypotheses of the interpolation inequalities and the passage from these inequalities to the theorem. Running the programs does not formalize these arguments.

[SHA256SUMS](SHA256SUMS) lists the SHA-256 hash of each distributed file other than the manifest itself. It describes the extracted archive. Git settings that convert line endings may change byte-level hashes after checkout.
