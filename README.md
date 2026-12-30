# Linear growth of the Lanczos coefficients in the Sachdev-Ye-Kitaev model at infinite temperature

Yitzchak Shmalo. Paper: [main.pdf](main.pdf).

For one Majorana fermion in the SYK model with q-body couplings (q >= 4 even) at infinite temperature and large N,
the paper proves that b_n/n tends to pi/(2R), where R is the radius of convergence of the solution of the
Schwinger-Dyson equation in imaginary time. This is the leading-order form of the operator growth hypothesis of
Parker, Cao, Avdoshkin, Scaffidi and Altman for this model. It also gives the tail of the spectral density and the
asymptotics of the products of the coefficients. The finer form b_n = alpha n + const + o(1) is not proved.

The proofs use facts about the large-N limit from the earlier paper
[syk-infinite-temperature-lanczos](https://github.com/yspennstate/syk-infinite-temperature-lanczos) and have not been
checked by a mathematician or a proof assistant.

- `main.pdf`, with source `main.tex` and figure data in `fig/`
- `code/checks.py`: the commutation identity on small trees, the radius and the Lanczos coefficients, and a
  time-domain solution for the density (standard library and NumPy)

Build the paper with `tectonic main.tex`, or with `pdflatex` run three times (needs pgfplots).
