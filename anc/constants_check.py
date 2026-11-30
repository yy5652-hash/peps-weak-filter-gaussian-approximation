"""Exact checks of the numerical constants used in PAPER_peps.tex.

Standard library only (fractions).  Every inequality below is checked with
rational arithmetic, using rational enclosures of e and log 2.  The analytic
proofs in the paper do not rely on this script; it guards against slips in
the arithmetic.
"""
from fractions import Fraction as F
from math import comb, factorial

# Rational enclosures:  e in (E_LO, E_HI),  log 2 > LOG2_LO.
E_LO, E_HI = F(27182818, 10**7), F(27182819, 10**7)
LOG2_LO = F(693147, 10**6)

# Taylor-series certificates for the enclosures themselves.
e_partial = sum(F(1, factorial(j)) for j in range(15))          # < e
e_tail = F(2, factorial(15))                                      # bounds the rest
assert E_LO < e_partial and e_partial + e_tail < E_HI
# log 2 = sum_{j>=1} 1/(j 2^j); partial sums are lower bounds.
log2_partial = sum(F(1, j * 2**j) for j in range(1, 40))
assert LOG2_LO < log2_partial
print("enclosures: e in (2.7182818, 2.7182819), log 2 > 0.693147  OK")

NMAX = 300

# (3.5), Lemma 3.3(b)  Catalan majorant.  With a_n = h^n D^{n-1} alpha_n the recursion
#      (n-1) a_n = 2 D n sum_{i+j=n} a_i a_j  becomes the one below;
#      the paper proves alpha_n <= 4^{n-1} Cat_{n-1} <= 16^{n-1}.
alpha = [None, F(1)]
cat = [F(1)]
for m in range(1, NMAX):
    cat.append(sum(cat[i] * cat[m - 1 - i] for i in range(m)))
for n in range(2, NMAX + 1):
    conv = sum(alpha[i] * alpha[n - i] for i in range(1, n))
    alpha.append(F(2 * n, n - 1) * conv)
for n in range(1, NMAX + 1):
    assert alpha[n] <= 4 ** (n - 1) * cat[n - 1] <= 16 ** (n - 1)
print(f"(3.5) recursion majorant alpha_n <= 4^(n-1) Cat_(n-1) <= 16^(n-1) for n <= {NMAX}  OK")
print("    alpha_2..alpha_6 / 16^(n-1) =",
      ", ".join(f"{float(alpha[n] / 16 ** (n - 1)):.4f}" for n in range(2, 7)))

# (4.1)  sigma_n = sum_r C(n-1,r-1) (n/8)^{r-1} / r!  <=  e^n (9/8)^{n-1}.
for n in range(1, NMAX + 1):
    sigma = sum(comb(n - 1, r - 1) * F(n, 8) ** (r - 1) / factorial(r)
                for r in range(1, n + 1))
    assert sigma <= E_LO ** n * F(9, 8) ** (n - 1)
print(f"(4.1) composition sum sigma_n <= e^n (9/8)^(n-1) for n <= {NMAX}  OK")

# Root count used in (4.1):  2 + D(n-1) <= D n  for every D >= 2.
for D in range(2, 50):
    for n in range(1, 50):
        assert 2 + D * (n - 1) <= D * n
print("    2 + D(n-1) <= D n for D >= 2  OK")

# (4.2)  At D h <= 1/128 the ratio 36 e D h < 1 and 8 e/(1 - 36 e D h) <= 100.
ratio = 36 * E_HI / 128
assert ratio < F(99, 128)
budget = 8 * E_HI / (1 - ratio)
assert budget < F(2816, 29) < 100
print(f"(4.2) 36 e/128 < 99/128;  8e/(1-36e/128) = {float(budget):.4f} < 2816/29 < 100  OK")

# Threshold bookkeeping:  eta Delta <= 1/64,  h = log(1+eta)/4 <= eta/4,
# D = Delta + 1 <= 2 Delta  =>  D h <= 2 Delta * eta/4 <= 1/128.
assert F(2, 1) * F(1, 64) / 4 == F(1, 128)
print("    D h <= 2 Delta (eta/4) <= 1/128  OK")

# (5.2)  Truncation exponent.  With d <= k/8, k - 2d >= 3k/4, D <= 2 Delta and
# (1 + 25 eta)^d <= exp(25 eta k/8) <= exp(25 k/(512 Delta)):
#   exponent / (k/Delta) >= (3/8) log 2 - 25/512.
expo_fine = F(3, 8) * LOG2_LO - F(25, 512)
expo_coarse = F(3, 8) * F(2, 3) - F(25, 512)      # with log 2 >= 2/3
assert F(2, 3) < LOG2_LO
assert expo_coarse == F(103, 512) and expo_coarse > F(1, 5)
assert expo_fine > expo_coarse
print(f"(5.2) exponent coefficient >= 103/512 = {float(expo_coarse):.5f} > 1/5"
      f"  (with log 2: {float(expo_fine):.5f})  OK")

# Query budget:  q <= C sqrt(M L),  M <= 3 Delta N/2,  L = b k^2/(Delta N)
#   => d = 2q <= 2 C k sqrt(3b/2) <= k/8  iff  b <= 1/(384 C^2).
for C in (1, 2, 3, 10, 100):
    b = min(F(1, 5), F(1, 384 * C * C))
    lhs_sq = (2 * C) ** 2 * F(3, 2) * b          # (2C sqrt(3b/2))^2
    assert lhs_sq <= F(1, 64)
print("    b = min(1/5, 1/(384 C^2)) gives 2C sqrt(3b/2) <= 1/8  OK")

# Search lemma range:  L = b k^2/(Delta N) <= N/5 <= M log 2  (M >= N).
assert F(1, 5) < LOG2_LO
print("    L <= N/5 < N log 2 <= M log 2, so eps >= 2^(-M)  OK")

# Large-error branch:  eps > 1/3  =>  ||P - I/2|| <= 1/2 < 2 eps.
assert F(1, 2) < 2 * F(1, 3)
print("    eps > 1/3 => 1/2 < 2 eps  OK")

# Measurement corollary: t = 0 is trivial. For 0 < t < 2,
# p_A p_B <= 1/4 <= exp(-b t^2/(4 Delta N))
# since b <= 1/5 gives exp(-b) >= exp(-1/5) > 1/4.  Certify exp(-1/5) > 1/4
# via e^{1/5} < 4  <=>  e < 4^5.
assert E_HI < 4 ** 5
print("    exp(-1/5) > 1/4  OK")
print("all constant checks passed")
