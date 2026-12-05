# Verification scripts for "Cyclotomic q-supercongruences for Au's q-analogues"

Python 3, with sympy, mpmath and python-flint (`pip install sympy mpmath python-flint`).
All checks use exact rational arithmetic unless noted.

## Theorem A (Gourevich XVII)
- `checkq.py`, `three.py`: numeric checks of Au's q-identities (XVII, VII, three-parameter XVII).
- `xvii_trunc.py`, `depth17d.py`: exact Phi-adic orders of S_n - R (Conjecture A data, n <= 27).
- `symwz.py`: symbolic proof of Au's q-WZ certificate in (q, q^n, q^k).
- `row17.py`, `row17b.py`, `rowcheck.py`: regularized pair, row identity, row valuations.
- `blocks.py`: block bookkeeping; `divrow.py`: Phi_d valuations (Lemma 6).
- `halfrow.py`, `halfrow2.py`: half-length row structure.
- `order3.py`, `phi6.py`, `phi7.py`: exact per-n residue bookkeeping (n <= 601 / 301).
- `symb.py`, `symbeng.py`, `runsym.py`, `crosscheck.py`: symbolic-in-n engine, Proposition 8 (Table 1).
- `ratio_id.py`, `kappa.py`, `verifyK.py`, `phi7sym.py`: Propositions 9-10 (Table 2).
- `local.py`, `bign.py`: 50-digit local expansions up to n = 71.

## Theorem B (Guillera VII)
- `vii_cert.py`, `vii_wz.py`: discovery and symbolic proof of the new certificate (Prop. 11).
- `vii_row.py`, `vii_val.py`, `vii_split.py`, `vii_div.py`: row identity and valuations.
- `vii_gen.py`, `vii_c.py`: ratio Psi and constants 1/2, 9/2.
- `vii_symb.py`, `vii_midblocks.py`, `vii_midcheck.py`, `vii_midfinal.py`: Proposition 14 (Table 3).
- `vii_rowterm.py`, `vii_rowterm_check.py`, `vii_Kcheck.py`, `vii_K1b.py`: Table 4.
- `vii_valall.py`: valuation lemma for n <= 201.

Other files are exploratory (microscoping, fits) and are kept for completeness.

## Layout
- `tables2.py` regenerates `../paper/tabA_pieces.tex` and `../paper/tabA_segments.tex` (Appendix A.2, n = 8t+1).
  The committed tables differ from its output only in a hand-tuned column width.
- `qtools.py` is a shared helper module.
- `exploratory/` holds the scripts not cited above (debugging, microscoping, fits).
  Some import modules from this folder; run them as `PYTHONPATH=.. python3 exploratory/NAME.py` from inside `exploratory/`.

## Quick check
```
python3 symwz.py        # Au's q-WZ certificate (Theorem A)
python3 vii_wz.py       # new q-WZ certificate (Proposition 11)
python3 crosscheck.py   # segmentation vs direct residue counts
python3 phi7sym.py      # Proposition 10 constants, all classes n mod 8
python3 vii_midfinal.py # Proposition 14: b1 = 0, b2 = -5(n^2-1)/24
```
