# Cyclotomic q-supercongruences for Au's q-analogues of the Gourevich and Guillera series

Anonymous — draft, 4 December 2026 (11 pages).

K. C. Au built q-analogues of many Ramanujan-type 1/π^k series from q-Wilf–Zeilberger seeds.
This paper proves congruences for their truncations at roots of unity.

**Theorem A** (Au's q-analogue of Gourevich's 1/π³ series). For every odd n > 1,

    Σ_{k=0}^{n-1} T_k(q) ≡ (-1)^{(n-1)/2} q^{1-n}(1-q^n)^3/(1+q^n)   (mod [n]^3 Φ_n(q)^4),

a congruence modulo the seventh power of Φ_n(q). At q → 1 and n = p prime it gives Au's
congruence Σ_{k<p} t_k ≡ (−1/p) p³ (mod p⁷).

**Theorem B** (Au's q-analogue of Guillera's 8/π² series). For every odd n > 1,
the truncated sum is congruent to q^{(1-n)/2}(1-q^n)^2/(1+q^{n^2}) · [2n−1 choose n−1]_q
modulo [n]^2 Φ_n(q)^3. The Gaussian binomial is needed: without it the congruence holds only mod Φ_n(q)^4.

**Method.** Single-row identities from q-WZ pairs (Au's pair with a theta-function
regularization for A; a new pair for B), expansions in the uniformizer q^n − 1 at a primitive
n-th root of unity, and residue pairing r ↔ n − r. The steps at Φ_n(q) are computer-assisted
symbolic computations in n, done separately for each class n mod 8; Appendix A records the
certificate data, with the class n ≡ 1 (mod 8) worked out in full.

## Contents
- `paper/` — `qsuper.tex` (inputs `tabA_pieces.tex`, `tabA_segments.tex`) and the compiled `qsuper.pdf`.
- `verification/` — Python scripts (sympy, mpmath, python-flint; exact arithmetic) for every
  computer-assisted step; see `verification/README.md`.

## Related
- p-adic companion: [ramanujamath/au-ramanujan-supercongruences](https://github.com/ramanujamath/au-ramanujan-supercongruences)
- K. C. Au, *q-analogues of Wilf–Zeilberger seeds and Ramanujan 1/π^k-formulas*, arXiv:2403.04555.
