# Ancillary files for "Weak filters preserve Gaussian local approximation of PEPS projectors at every support size" (Yi Yu, 30 November 2026)

These scripts are finite consistency checks. The proofs in `PAPER_peps.tex` do not depend on them.
Equation and remark numbers refer to the paper.

| File | What it checks | Needs |
|---|---|---|
| `constants_check.py` | Exact rational checks of the numerical constant comparisons, with certified rational enclosures of e and log 2; finite checks of the recurrence and composition estimates through n = 300; and sampled parameter checks for the neighborhood and query-budget inequalities. The universal statements are proved analytically in the paper. | Python >= 3.9, standard library |
| `flow_check.py` | Builds the tagged coefficients of recursion (3.4) on a triangle, a 4-cycle (both at the threshold eta*Delta = 1/64) and on a triangle and a 5-vertex path with a larger filter h = 0.015. It checks hermiticity and edge supports and the rooted bound (3.5), integrates U' = UB (RK4) and compares U(1)Omega with e^H Omega/norm (3.6). It also computes the weight-graded parts of a dressed edge defect and compares their norms with (4.1) and checks their supports. | numpy |
| `path3_certificate.py` | Exact two-sided bound 265225/1058844 <= D_2(P) < 62921/250000 for the filtered three-vertex path of Remark 2.5 (rational Gaussian elimination). | standard library |
| `run_all.sh` | Runs the three scripts, rewrites the `*_output.txt` files and `SHA256SUMS`. | `PYTHON` env var (default `python3`) |

Run: `PYTHON=/path/to/python sh run_all.sh` (single-threaded BLAS is set inside). On the author's machine (Python 3.12.15, numpy 2.5.5)
the whole run takes about a minute and under 400 MB of memory; `flow_check.py` dominates.

The outputs in this folder come from one run on 30 November 2026. `SHA256SUMS` lists the scripts, this README and the outputs.
