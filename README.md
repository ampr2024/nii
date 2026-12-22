# Verification programs for "Schwartz's conjecture for (n,∞,∞) complex hyperbolic triangle groups"

K. Gongopadhyay and A. Pratoussevitch

This repository holds the program that checks the calculations in the
paper and its supplement, together with its output and the supplement
itself.

## Files

| File | Contents |
|---|---|
| `identities.py` | Exact check of the polynomial and trigonometric identities and of the numerical comparisons used in the proofs (269 checks) |
| `identities_output.txt` | Output of `identities.py` |
| `schwartz-triangle-group-supplement.tex`, `.pdf` | The supplement: why one bisector is not enough for n ≥ 10, and the obstruction at θ_B(n) |

## Running the programs

```
python3 identities.py
```

The program prints one line per check and ends with `269 checks, all
passed.` If any check fails, it exits with status 1. It needs SymPy and was
tested with SymPy 1.14 and Python 3.13. It runs in well under a minute.

## What is checked

The program checks the identities and numerical comparisons in Sections
2.2, 2.3, 3.2 and 4 of the paper, and in Section 2.2 and Appendix A of the
supplement. The header of the program lists them, with the number and label
of the statement each belongs to. For each identity, the difference of the
two sides is expanded to zero as a rational function. Relations between the
variables, such as c² = 1 − S, y² = 1 − t² and the trace relation Θ = 0, are
used only where the text uses them. Every numerical comparison is decided in
exact rational arithmetic. The analytic steps of the proofs (continuity,
convexity, monotonicity arguments, limits) are not checked.

The proof uses no computer search and no computer-generated
certificates. Every constant appears in the paper.

## Numbering

Statement, equation and table numbers refer to the current version of the
paper, in which statements are numbered by subsection (for example
Lemma 4.1.3). The program gives each statement's LaTeX label in square
brackets, for example `[lem:ids]`, which stays the same across versions.

## Earlier versions

Earlier versions of the paper proved conditions (W2) and (W3) by numerical
estimates in tables, which were checked by the program `free_bounds.py`.
The present version replaces them by a proof that is uniform in n, so
`free_bounds.py` is no longer needed. It remains in the history of this
repository, together with the older files `cert_W2W3.py` and its
certificate.
