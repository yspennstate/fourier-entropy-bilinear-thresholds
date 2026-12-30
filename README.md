# Fourier entropy and influence for signs of bilinear forms and other polynomial thresholds

[Paper (PDF)](main.pdf) · [LaTeX source](main.tex)

For a sign f on the discrete cube let H be the Fourier entropy in bits and I the total influence. The paper shows:

- every sign of a bilinear form with linear terms, sgn(x^T M y + a.x + b.y - theta), has H <= 11.83 I;
- if the interaction graph of a polynomial P can be coloured with k colours, then sgn P has
  H <= (8.937 + (2/ln 2) ceil(log2 k)) I;
- if its fractional chromatic number is at most kappa, then H <= (17.6 + 2 log2 kappa) I.

The bounds use the inequality for linear threshold functions from arXiv:2610.16069, a preprint. With the constant
6.9103 of zenodo.24881231, also a preprint, the bound for bilinear forms is 9.80. The Fourier
entropy-influence conjecture of Friedgut and Kalai remains open, also for quadratic thresholds. The results are not
checked by a mathematician or a proof assistant.

## Checks

`python check.py` (Python 3 with NumPy) tests the inequalities on random signs in dimension at most 7 and on random
bilinear thresholds in dimension at most 12. Its output is in `check_out.txt`. No proof relies on it.
