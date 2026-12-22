# Verification programs for "Schwartz's conjecture for (n,∞,∞) complex hyperbolic triangle groups"

K. Gongopadhyay and A. Pratoussevitch

This repository holds the two programs that check the calculations in the
paper and its supplement, together with their outputs and the supplement
itself.

## Files

| File | Contents |
|---|---|
| `identities.py` | Symbolic check of the polynomial and trigonometric identities used in the proofs (291 checks) |
| `identities_output.txt` | Output of `identities.py` |
| `free_bounds.py` | Exact check of the numerical inequalities in Section 4 and Appendices B–D, including every entry of Tables 6 and 7 (162 checks) |
| `free_bounds_output.txt` | Output of `free_bounds.py` |
| `schwartz-triangle-group-supplement.tex`, `.pdf` | The supplement: why one bisector is not enough for n ≥ 10, and the obstruction at θ_B(n) |

## Running the programs

```
python3 identities.py
python3 free_bounds.py
```

Each program prints one line per check and ends with `N checks, all
passed.` If any check fails, it exits with status 1.

- `free_bounds.py` needs only the Python standard library (`fractions`,
  `math.isqrt`). It runs in well under a second.
- `identities.py` needs SymPy. It was tested with SymPy 1.14 and Python
  3.13, and runs in about 4 seconds.

## What is checked

**`identities.py`.** It checks the identities in Sections 2.2, 2.3, 3.2,
4.1–4.5 and 4.7 of the paper, in Appendices B, C and D, and in
Section 2.2 of the supplement. The header of the program lists every
identity, with the number and label of the statement it belongs to. For
each identity, the difference of the two sides is expanded to zero as a
rational function. Relations between the variables, such as c² = 1 − S,
y² = 1 − t² and the trace relation Θ = 0, are used by polynomial
reduction, and only where the text uses them. The analytic steps of the
proofs (continuity, monotonicity arguments, limits) are not checked.

**`free_bounds.py`.** It checks every numerical comparison of Section 4
and Appendices B–D in exact rational arithmetic. The trigonometric inputs
are rational enclosures of s = sin(π/n) and c = cos(π/n) (Lemma 4.2.1(a)).
Each square root is enclosed between two rationals using integer square
roots. No floating-point number decides any comparison. The smallest
margins are listed in Section 4, "Bounds and arithmetic"; those that
involve sin(π/n) and cos(π/n) are all at least 0.0157.

The proof uses no computer search and no computer-generated
certificates. Every constant appears in the paper, and the programs
recompute and verify them.

## Checksum

The paper quotes the SHA-256 checksum of `free_bounds.py`:

```
1da2ad1f276bdeb33beaaca4c89ba8b0ad866de514a648f29c3f95c60d5b7ae3
```

## Numbering

Statement, equation and table numbers refer to the current version of the
paper, in which statements are numbered by subsection (for example
Lemma 4.1.3). The programs give each statement's LaTeX label in square
brackets, for example `[lem:ids]`, which stays the same across versions.

## Earlier versions

An earlier version of this repository also contained `cert_W2W3.py` and
a certificate file. These gave a second, computer-assisted check of the
rotation conditions for 10 ≤ n ≤ 14. They were removed when the
corresponding section of the supplement was dropped, because the paper
proves those cases by hand. They remain in the history of this
repository.
