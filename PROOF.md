# Erdős problem 1208: distinct-distance subsets in dimension d ≥ 3

A finite set of points is called *rainbow* here if equal distances between pairs of distinct points of the set come from the same pair (all pairwise distances are distinct). F_d(n) is the largest m such that every set of n points in R^d contains a rainbow subset of m points. Problem 1208 asks for the order of F_d(n) for fixed d.

## 1. Statement

Define β_2 = 3, β_3 = 5 and, for d ≥ 4,

β_d = min { 3 + ((d−1)/d)·β_{d−1} , (6d + (d−1)·β_{d−2})/(d+1) }.

(For d = 3 the first expression is 3 + (2/3)·3 = 5.)

**Theorem.** For every d ≥ 3 and every ε > 0 there is c = c(d,ε) > 0 such that, for all n ≥ 1,

F_d(n) ≥ c · n^{1/β_d − ε}.

The same bound holds for sets of n points on the unit sphere S^d ⊂ R^{d+1}.

**Explicit forms.**

(a) F_3(n) ≥ c n^{1/5 − ε} and F_4(n) ≥ c n^{5/33 − ε}.

(b) β_d ≤ 3(d²+2d−2)/(2(d+1)) for even d, and β_d ≤ (3d²+6d−5)/(2(d+1)) for odd d. So the exponent is at least (2d+2)/(3(d²+2d−2)) − ε for even d and (2d+2)/(3d²+6d−5) − ε for odd d.

(c) 3d/2 ≤ β_d < 3(d+1)/2 for every d ≥ 2. So for every d ≥ 2 there is c_d > 0 with F_d(n) ≥ c_d n^{2/(3d+3)} for all n ≥ 1.

| d | β_d | 1/β_d | earlier: 2/(6d−7) | earlier: 1/(3d−3) | upper bound 1/d |
|---|---|---|---|---|---|
| 3 | 5 | 0.2000 | 0.1818 | 0.1666 | 0.3333 |
| 4 | 33/5 | 0.1515 | 0.1176 | 0.1111 | 0.2500 |
| 5 | 207/25 | 0.1207 | 0.0869 | 0.0833 | 0.2000 |
| 6 | 69/7 | 0.1014 | 0.0689 | 0.0666 | 0.1666 |
| 10 | 177/11 | 0.0621 | 0.0377 | 0.0370 | 0.1000 |

(Decimals are truncated.) For large d the exponent behaves like 2/(3d); both earlier exponents behave like 1/(3d).

## 2. What was known

* Upper bound: F_d(n) = O_d(n^{1/d}) from the grid ([CFGHUZ], introduction).
* d = 2: Charalambides ([Ch]) proved that every set of N points in the plane **or on the 2-sphere** has a rainbow subset of size ≳ N^{1/3}/log N. His proof uses the deletion method of Lefmann and Thiele and the Guth–Katz bound. Later work on d = 2 is not used here: Clemen, Führer and Roche-Newton (arXiv:2606.05841) removed the logarithm, F_2(n) ≫ n^{1/3}, and Lee, Pohoata and Zhu (arXiv:2607.05374) have sets that give F_2(n) ≪ n^{1/2−δ}, so for d = 2 the grid does not give the best upper bound.
* d ≥ 3: Thiele, Ω_d(n^{1/(3d−2)}), as quoted in [CFGHUZ]. Then Conlon, Fox, Gasarch, Harris, Ulrich and Zbarsky ([CFGHUZ], Proposition 1.1 in the introduction): Ω_d(n^{1/(3d−3)}(log n)^{1/3−2/(3d−3)}). They use induction on the dimension: the points at a fixed distance from a point lie on a (d−1)-sphere. Raz (arXiv:1603.00740, Theorem 1.3) treats n points on a d-dimensional variety of bounded degree, with exponent 4/(12d−3).
* d ≥ 3: the GitHub user QuiqueAlfa ([QA], 26 December 2026) has F_d(n) ≫ n^{2/(6d−7)−ε}. For d = 3 this is 2/11. The proof there uses the point–sphere incidence bound of Basit and Sheffer in dimension 3, and the induction of [CFGHUZ] for d ≥ 4. In dimension 3 it already uses the line of centres of the spheres through a circle as the lower-dimensional set that controls the degenerate case of the incidence bound; this is our s = 3 for d = 3.
* Number of distinct distances. Let D_d(n) be the least number of distances determined by n points of R^d. Solymosi and Vu proved recursions between dimensions; with the Guth–Katz theorem they give D_d(n) = Ω*(n^{(2d+2)/(d²+2d−2)}) for even d and Ω*(n^{(2d+2)/(d²+2d−5/3)}) for odd d (quoted from Sheffer's survey [Sh], Section "Higher dimensions"). The exponents in (b) are exactly one third of these. The induction below, by s = 2 or s = 3 points and the flat of centres equidistant from them, gives recursions of the same shape as theirs. We have read their theorem only in [Sh].
* Since then the sharp exponents for D_d(n) have been announced: D_3(n) ≥ n^{2/3−o(1)} by Tidor, Yu and Zakharov ([TYZ], August 2026) and D_d(n) ≥ c_d n^{2/d} for all d ≥ 3 in a preprint of OpenAI ([OAI], September 2026). These results bound the number of distances of a whole set. For F_d one needs an upper bound for the number of coincidences |pq| = |p'q'| among all pairs. [TYZ] bounds the coincidences that belong to lines of bounded richness (their Theorem on 2-rich lines, used through a reduction with Beck's theorem), and [OAI] argues by contradiction from a set with few distances. We did not find a bound for F_d in either paper. However, for d = 3 the theorem of [TYZ] on lines of bounded richness (their Theorem 13.10) appears to give a better exponent than ours, 4/19 in place of 1/5: apply it to random subsets, and delete the pairs of points that belong to rich lines. We have a sketch of this, not a written proof, and do not claim it here. Put into the recursion below it would also improve the exponents for d ≥ 4 in R^d a little (not on spheres). The theorem of this note uses only the published incidence theorem of Section 3 and the case d = 2. In general, an upper bound n^{4−2/d+o(1)} for all coincidences together with an upper bound n^{3−4/(3d)+o(1)} for the isosceles triples, under suitable non-concentration, would give the exponent 2/(3d) by the deletion method.

## 3. Tool

**Incidence theorem** (Lund, Sheffer and de Zeeuw, [LSZ], Theorem 2.5; a version of a theorem of Fox, Pach, Sheffer, Suk and Zahl [FPSSZ] with explicit dependence on T). Let 𝒱 be a set of w varieties of bounded degree and P a set of n points, both in R^D, with P ⊂ V, where V is an irreducible variety of bounded degree and dimension d. Let s be a constant, and suppose that there are no s points of P and T varieties of 𝒱 with all s points on all T varieties (T may depend on n and w). Then for every ε₁ > 0 the number of incidences is

I(P,𝒱) ≤ C₀ ( n^{s(d−1)/(ds−1)+ε₁} · w^{d(s−1)/(ds−1)} · T^{(d−1)/(ds−1)} + T n + w ),

where C₀ ≥ 1 depends on ε₁, s, d, D and the degrees.

## 4. Proof of the theorem

For e ≥ 2 and t ≥ 2 let N_e(t) be the supremum of |P| over the finite sets P that are contained in R^e or in S^e and have no rainbow subset of t points. Similarities preserve the rainbow property. So a finite set with no rainbow t-subset has at most N_e(t) points if it lies in an e-dimensional flat, or on an e-dimensional sphere of any positive radius, of some Euclidean space.

**Claim.** For every d ≥ 2 and ε > 0 there is C with N_d(t) ≤ C t^{β_d+ε} for all t ≥ 2.

*The claim implies the theorem.* Let |P| = n and let m be the size of the largest rainbow subset of P. Then P has no rainbow subset of m+1 points, so n ≤ N_d(m+1) ≤ C(m+1)^{β_d+ε} ≤ C(2m)^{β_d+ε}, and m ≥ c n^{1/(β_d+ε)}. Since ε is arbitrary this is the theorem.

*The claim for d = 2* is the theorem of Charalambides: if N ≥ 2 points of R² or S² have no rainbow t-subset, then cN^{1/3}/log N < t, so N ≤ C t^{3+ε}.

*Induction step.* Let d ≥ 3 and assume the claim for the dimensions 2,…,d−1. Let s = 2, or let s = 3 if d ≥ 4. Put

e = d−s+1 ≥ 2, U = N_{d−1}(t), T = N_e(t)+1.

Let X be R^d or S^d, and let P ⊂ X be a set of n points with no rainbow t-subset, t ≥ 2. For a ∈ P and r > 0 let S(a,r) = {x ∈ X : |x−a| = r} and s(a,r) = |P ∩ S(a,r)|. In all sums over (a,r) only the finitely many pairs with s(a,r) > 0 count. Fix ε₁ > 0 and let C₀ be the constant of the incidence theorem for the two applications below. If n < 32C₀t³ there is nothing to prove, because β_d > 3. So let n ≥ 32C₀t³.

**Step 0. Two bounds from lower dimensions.**

(F1) *s(a,r) ≤ U.* For X = R^d, S(a,r) is a (d−1)-sphere. For X = S^d it is a (d−1)-sphere of positive radius if r < 2, the point −a if r = 2, and empty if r > 2. P ∩ S(a,r) has no rainbow t-subset. (Note U ≥ 1.)

(F2) *Let p₁,…,p_s be distinct points of P that lie on a common S(a,r) with a ∈ P. Then at most N_e(t) = T−1 points a ∈ P are equidistant from p₁,…,p_s.* The vectors p₂−p₁,…,p_s−p₁ are linearly independent: for s = 2 because p₁ ≠ p₂, for s = 3 because three distinct points of a sphere are not collinear (S(a,r) lies on the sphere of centre a and radius r of the ambient space). A point a is equidistant from the p_i if and only if ⟨a, p_i−p₁⟩ = (|p_i|²−|p₁|²)/2 for i = 2,…,s. In R^d these are s−1 independent linear equations, so a lies in a flat of dimension d−s+1 = e. On S^d the right-hand sides are 0, so a lies in a linear subspace of R^{d+1} of dimension d−s+2, which meets S^d in a unit sphere of dimension e. The set of these a ∈ P has no rainbow t-subset, so it has at most N_e(t) points.

**Step 1. Deletion.** Let E = Σ_{a,r} s(a,r)². Then E > n³/(8t³).

Two distinct pairs of points of P with the same distance share one point or are disjoint. Let X₃ and X₄ be the numbers of such (unordered) couples of pairs of the first and of the second kind. Choose a random subset R of P, each point independently with probability q = 2t/n ≤ 1, and delete from R one point of every couple whose points are all in R. The result is rainbow, so it has at most t−1 points. Its expected size is at least qn − q³X₃ − q⁴X₄ = 2t − q³X₃ − q⁴X₄. Hence q³X₃ + q⁴X₄ > t, and

X₃ > n³/(16t²) or X₄ > n⁴/(32t³).

A couple of the first kind is a point a and two points of some S(a,r), so X₃ = Σ s(a,r)(s(a,r)−1)/2 ≤ E/2. Let m_r be the number of pairs at distance r; then 2m_r = Σ_a s(a,r), and by Cauchy–Schwarz

X₄ ≤ ½ Σ_r m_r² = ⅛ Σ_r (Σ_a s(a,r))² ≤ (n/8) E.

So E > n³/(8t²) or E > n³/(4t³).

**Step 2. One scale.** Let σ₀ = n/(16t³); then σ₀ ≥ 2C₀. Since Σ s(a,r) = n(n−1) < n², the pairs (a,r) with s(a,r) < σ₀ contribute less than σ₀n² = n³/(16t³) to E. So the others contribute more than n³/(16t³). They lie in the classes 2^iσ₀ ≤ s(a,r) < 2^{i+1}σ₀ with i ≥ 0 and 2^iσ₀ ≤ n, that is 2^i ≤ 16t³. There are at most L = 1+log₂(16t³) such classes. So there is σ ≥ σ₀ such that the set 𝒮 = {(a,r): σ ≤ s(a,r) < 2σ} has W elements with

Wσ² ≥ n³/(64t³L). In particular 𝒮 is not empty, and σ ≤ U by (F1).

**Step 3. The varieties.** If X = R^d, let 𝒱 be the set of the spheres S(a,r), (a,r) ∈ 𝒮. They are W different varieties of degree 2 in R^d; take V = R^d. If X = S^d, let 𝒱 be the set of the hyperplanes H(a,r) = {x ∈ R^{d+1}: ⟨x,a⟩ = 1−r²/2}, (a,r) ∈ 𝒮; take V = S^d, which is irreducible of dimension d and degree 2, and note H(a,r) ∩ S^d = S(a,r). Two pairs (a,r) ≠ (a',r') give the same hyperplane only if a' = −a and 1−r'²/2 = −(1−r²/2), so every hyperplane comes from at most two pairs. In both cases w = |𝒱| satisfies W/2 ≤ w ≤ W, every variety of 𝒱 contains at least σ points of P, and

(1) wσ² ≥ n³/(128t³L).

*There are no s points of P on T common varieties of 𝒱.* Suppose that p₁,…,p_s lie on T different varieties of 𝒱, and choose for each of them a pair (a_i,r_i) ∈ 𝒮 that gives it. If a_i = a_j, then r_i = |p₁−a_i| = r_j and the varieties are equal. So the a_i are T different points of P, all equidistant from p₁,…,p_s, against (F2).

**Step 4. Incidences.** The incidence theorem gives

wσ ≤ I(P,𝒱) ≤ C₀(A + Tn + w), A = n^{s(d−1)/(ds−1)+ε₁} w^{d(s−1)/(ds−1)} T^{(d−1)/(ds−1)}.

Since σ ≥ 2C₀, C₀w ≤ wσ/2. So wσ ≤ 2C₀(A+Tn), and one of two cases holds.

*Case I: wσ ≤ 4C₀Tn.* Multiply by σ ≤ U and use (1): n³/(128t³L) ≤ 4C₀TnU, that is

n² ≤ 512 C₀ t³ L T U.

*Case II: wσ ≤ 4C₀A.* Put λ = (ds−1)/(d−1). Since 1−d(s−1)/(ds−1) = 1/λ, dividing by w^{d(s−1)/(ds−1)} and raising to the power λ gives

wσ^λ ≤ (4C₀)^λ n^{s+λε₁} T.

Let κ = λ−2 = (ds−2d+1)/(d−1) > 0. By (1) and σ ≥ n/(16t³), wσ^λ = wσ²·σ^κ ≥ (n³/(128t³L))·(n/(16t³))^κ. So with C depending on d, s, ε₁

(2) n^{3−s+κ−λε₁} ≤ C t^{3+3κ} L T.

**Step 5. Exponents.** By the induction hypothesis T, U and L are at most t^{β_e+o(1)}, t^{β_{d−1}+o(1)} and t^{o(1)}; here o(1) stands for an exponent that can be made smaller than any given positive number, at the cost of the constant.

*Case II, s = 2:* κ = 1/(d−1), 3−s+κ = d/(d−1), 3+3κ = 3d/(d−1), e = d−1. With ε₁ → 0, (2) gives n ≤ C t^{a_d+ε} with

a_d = 3 + ((d−1)/d) β_{d−1}.

*Case II, s = 3 (d ≥ 4):* κ = (d+1)/(d−1), 3−s+κ = (d+1)/(d−1), 3+3κ = 6d/(d−1), e = d−2. Then (2) gives n ≤ C t^{b_d+ε} with

b_d = (6d + (d−1)β_{d−2})/(d+1).

*Case I* gives n ≤ C t^{(3+β_e+β_{d−1})/2+ε}. We show that this exponent is at most a_d for s = 2 and at most b_d for s = 3. First,

(3) 3j/2 ≤ β_j < 3(j+1)/2 for every j ≥ 2.

This is true for j = 2. For j ≥ 3, by induction, β_j ≤ a_j < 3 + (j−1)·3/2 = 3(j+1)/2. For the lower bound, a_j ≥ 3 + 3(j−1)²/(2j) = 3j/2 + 3/(2j), and for j ≥ 4, b_j ≥ (6j + 3(j−1)(j−2)/2)/(j+1) = 3j/2 + 3/(j+1).

* s = 2: 3/2 + β_{d−1} ≤ a_d is equivalent to β_{d−1} ≤ 3d/2, which is (3).
* s = 3: by (3) with j = d−2, b_d − β_{d−2}/2 = (6d + (d−3)β_{d−2}/2)/(d+1) ≥ (6d + 3(d−2)(d−3)/4)/(d+1) = (3/4)(d²+3d+6)/(d+1) = (3/4)(d+2+4/(d+1)) > 3/2 + 3d/4. And 3/2 + 3d/4 > 3/2 + β_{d−1}/2 by (3) with j = d−1. So (3+β_{d−2}+β_{d−1})/2 < b_d.

The set P was arbitrary, so N_d(t) ≤ C t^{a_d+ε}, and also N_d(t) ≤ C t^{b_d+ε} if d ≥ 4. Since β_3 = a_3 and β_d = min(a_d,b_d) for d ≥ 4, the claim holds for d. ∎

## 5. Proof of the explicit forms

(a) β_3 = 5. For d = 4: a_4 = 3 + 15/4 = 27/4 and b_4 = (24+9)/5 = 33/5, which is smaller.

(b) Let γ_d be the right-hand side in (b). γ_2 = 3 = β_2 and γ_3 = 40/8 = 5 = β_3. For d ≥ 4, β_d ≤ b_d, and b_d is increasing in β_{d−2}. So it is enough that 6d + (d−1)γ_{d−2} = (d+1)γ_d. For even d, (d−1)γ_{d−2} = (3/2)((d−2)²+2(d−2)−2) = (3/2)(d²−2d−2), and (3/2)(d²−2d−2)+6d = (3/2)(d²+2d−2). For odd d, (d−1)γ_{d−2} = (3(d−2)²+6(d−2)−5)/2 = (3d²−6d−5)/2, and adding 6d gives (3d²+6d−5)/2. For every odd d ≥ 5 the recursion is slightly better than (b): β_5 = 207/25 < 25/3, and b_d is increasing in β_{d−2}.

(c) The inequalities are (3). Since β_d < 3(d+1)/2, there is ε > 0 with 1/β_d − ε ≥ 2/(3d+3), so for d ≥ 3 the bound follows from the theorem. For d = 2 it says n^{2/9}, which is weaker than Charalambides' bound.

*Comparison.* 1/β_d > 2/(6d−7) for every d ≥ 3: for d = 3, 5 < 11/2; for d ≥ 4, β_d < 3(d+1)/2 < 3d−7/2.

## 6. What is computational

Nothing in the proof. The programs test the steps:

* `code/check_exponents.py`: exact fractions, 3 ≤ d ≤ 600. It derives a_d and b_d from the raw exponents of the incidence theorem and checks Case I, (3), (b) and the comparisons.
* `code/check_lemmas.py`: exact integers, 84 small point sets in Z^d (d = 2,…,5) and on spheres |x|² = const in Z^{d+1}. It checks Step 0, the inequalities of Step 1 with the exact size of the largest rainbow subset, the multiplicity 2 in Step 3, and Step 2 on random data.
* `code/check_b.py`: a separate program for Step 1, a control that a stronger inequality is rejected, and numerical evidence for the incidence theorem on grids.

## 7. Limits

* The exponent has a loss ε, which comes from the incidence theorem. The constants are not explicit.
* The gap to the upper bound n^{1/d} is still large: the ratio of the exponents tends to 3/2 as d → ∞.
* The deletion method in the form of Step 1 cannot give more than 2/(3d): the grid with n points has O(n^{2/d}) distances, hence at least c n^{4−2/d} coincidences. By (3) our exponent is at most this value. For d = 3 the comparison is 1/5 against 2/9.
* For d = 3 the methods of [TYZ] appear to give 4/19 in place of 1/5; see Section 2. This is not proved here.
* The proof depends on two published results that we use as stated: the incidence theorem of [LSZ] and the case d = 2 of Charalambides, which rests on the Guth–Katz bound for the plane and for the sphere.
* With s ≥ 4 points the points can lie on a common circle, and (F2) fails as stated. We have not treated s ≥ 4.

## Sources opened

* [Ch] M. Charalambides, *A note on distinct distance subsets*, https://arxiv.org/abs/1211.1776
* [CFGHUZ] D. Conlon, J. Fox, W. Gasarch, D. G. Harris, D. Ulrich, S. Zbarsky, *Distinct volume subsets*, https://arxiv.org/abs/1401.6734
* [LSZ] B. Lund, A. Sheffer, F. de Zeeuw, *Bisector energy and few distinct distances*, https://arxiv.org/abs/1411.6868
* [FPSSZ] J. Fox, J. Pach, A. Sheffer, A. Suk, J. Zahl, *A semi-algebraic version of Zarankiewicz's problem*, https://arxiv.org/abs/1407.5705
* [Sh] A. Sheffer, *Distinct distances: open problems and current bounds*, https://arxiv.org/abs/1406.1949
* [QA] QuiqueAlfa, https://github.com/QuiqueAlfa/erdos-miner/tree/main/problems/1208
* [TYZ] J. Tidor, H.-H. H. Yu, D. Zakharov, *The Erdős distinct distances problem in R³*, https://arxiv.org/abs/2608.14454 (introduction, outline and proof of the main theorem)
* [OAI] OpenAI, *The higher-dimensional Erdős distinct-distances conjecture*, https://github.com/openai/math/tree/main/preprints/The-higher-dimensional-Erdos-distinct-distances-conjecture-September-23-2026 (introduction and Section 2)
