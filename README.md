# Erdős problem 1208: a better exponent for distinct-distance subsets in every dimension d ≥ 3

F_d(n) is the largest m such that every set of n points in R^d contains m points with all pairwise distances distinct.

**Result.** For every d ≥ 3 and ε > 0, F_d(n) ≥ c·n^{1/β_d − ε}, where β_2 = 3, β_3 = 5 and β_d = min{3 + ((d−1)/d)β_{d−1}, (6d + (d−1)β_{d−2})/(d+1)} for d ≥ 4. So the exponent is 1/5 for d = 3 and 5/33 for d = 4 (minus ε), and F_d(n) ≥ c_d·n^{2/(3d+3)} for every d ≥ 2. The earlier exponents were 1/(3d−3) (Conlon, Fox, Gasarch, Harris, Ulrich, Zbarsky) and 2/(6d−7) − ε (QuiqueAlfa). The upper bound n^{1/d} is not changed. It is a partial result.

* `PROOF.md`: statement, earlier work with links, complete proof by hand, limits.
* `code/check_exponents.py`: every exponent with exact fractions, d ≤ 600.
* `code/check_lemmas.py`: the finite steps of the proof on 84 small point sets, exact integers.
* `code/check_b.py`: a separate program for the deletion step; numerical evidence for the incidence theorem on grids (needs numpy).
* `run_all.sh`: runs everything in a few seconds and exits with a non-zero status if a check fails. `PYTHON=... sh run_all.sh` chooses the interpreter.
* `NOTES.md`: sources, searches, doubts, attempts.

The programs are tests. The proof does not depend on them. It uses two published theorems as stated: the incidence theorem of Lund, Sheffer and de Zeeuw, and the case d = 2 by Charalambides.

**Use of AI.** Claude Opus 5.6 in Claude Code wrote the proof, the programs and the text at the request of Daniel Seijo. No human mathematician has checked it.
