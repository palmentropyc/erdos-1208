# Problem 1208 - notes

State: READY (partial result), 28 December 2026.

## Sources opened

- erdosproblemaday.com/problem/1208 and the two submissions there (3kn5fd by QuiqueAlfa, verified; tnvcxb by jartox11, a finite grid case), with the reviews.
- github.com/QuiqueAlfa/erdos-miner, problems/1208 (README, PROOF): exponent 2/(6d-7) - eps for d >= 3. It uses Basit-Sheffer for d = 3 and the CFGHUZ induction for d >= 4. In our notation its case d = 3 is the bound with s = 3 (exponent 11/2 for t).
- arXiv sources read: 1211.1776 (Charalambides, whole note), 1401.6734 (Conlon et al., sections 1-3), 1411.6868 (Lund-Sheffer-de Zeeuw, theorem 2.5 and its proof, section 5), 1407.5705 (Fox et al., statements), 1406.1949 (Sheffer's survey, sections on higher dimensions and on subsets), 2608.14454 (Tidor-Yu-Zakharov, introduction, outline, reduction, proof of the main theorem from the theorem on 2-rich lines), 2611.32669 (introduction).
- github.com/openai/math, preprint on the higher-dimensional distinct-distances conjecture: introduction and section 2.
- github.com/NikolSavova/erdos-1208-distance-sidon (README, plane only), lsngchl/Erdos1208 (README, plane only), tunaovul/* (descriptions: Lean proof of the grid bound), plasma-ai/erdos page E1208 (no claim for d >= 3).

## Searches and what they returned

- ops/ghprior.sh 1208 (twice), ops/status.py, ops/mm.py ("open for partials", 2 counted), ops/zfile.py, ops/ztitle.py, ops/ghtree.py: only the items above.
- ops/prior.py with 12 queries (distinct distance subsets, distance Sidon set, rainbow distances, bisector energy, ...): DataCite gave nothing on d >= 3. Two queries with special characters gave HTTP 400. OpenAlex gave HTTP 429 every time, so OpenAlex was NOT searched.
- arXiv API, about 20 queries (distinct distances, no repeated distances, distance energy, Sidon + distances, Solymosi-Vu, Guth-Katz ...), sorted by date: nothing on F_d for d >= 3 after Conlon et al.
- GitHub code search, 13 queries: no hit with a better exponent. One of them stopped with HTTP 403 (rate limit). Later queries ran and were empty.
- Web search, 3 queries: found the August and September 2026 papers on the number of distinct distances. Nothing on F_d for d >= 3.
- The forum of the problem page was not read.

## Doubts and weak points

1. The result rests on the incidence theorem of Lund, Sheffer and de Zeeuw with T depending on n. We read their proof and checked the exponents and the places where T enters. The dependence on T also agrees with a direct argument for s = 2 (cutting of the lifted spheres, counting pairs in the cells), which we only sketched.
2. Recent progress on the number of distances (2608.14454 and the OpenAI preprint) suggests that better exponents for F_d are within reach. For d = 3 a sketch, NOT checked and not claimed: the theorem of Tidor-Yu-Zakharov for lines of bounded richness, applied to random subsets, gives at most about n^{10/3} k^{1/3} coincidences on lines of richness k. Pairs on lines with more than about t^{1/2} points can be deleted (Guth-Katz bound for rich lines when planes have few points). This would give 4/19 = 0.2105 in place of 1/5 for d = 3. The full 2/9 would need a better bound for lines of moderate richness. The recursion would then improve a little for d >= 4 in R^d, not on spheres.
3. With s >= 4 points and a treatment of cocircular points one can hope for the exponent (2d-3)/(3(d^2-d-1)), which is better than ours for d >= 5 in the second-order term only. Not done.

## Attempts that did not work

- Known unit-distance bounds in R^3 in place of the energy: weaker than s = 2.
- Haussler packing in place of the incidence theorem: controls pairs in a cell but not the union of the spheres that cross it, and gives a weaker exponent.
- Deducing a bound for F_d from D_d(n) >= c n^{2/d} as a black box: a colouring with one dense colour class can have many colours on every large subset and only small rainbow subsets, so the geometry has to be used again.

## Checks

run_all.sh takes about 2 seconds. Python 3.9 or later, numpy for check_b.py.

## Review before publication (28 December 2026)

A second instance of the same model, with no access to the discussion, rederived the proof (including the use of Theorem 2.5 of
1411.6868 with T depending on n) and tested the finite steps on 145 point sets with its own programs. It found the proof
correct. It also checked the sketch in Doubt 2 by hand and thinks that it works (4/19 for d = 3); this is now said in
PROOF.md and body.md. Credits to 2606.05841, 2607.05374, 1603.00740 and to the case d = 3 of QuiqueAlfa were added.
