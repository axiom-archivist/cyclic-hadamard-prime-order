# A reproducible catalogue exclusion for cyclic Hadamard difference sets of prime order

Yassir Essai (axiom-archivist) · 22 December 2026 · Computational technical note, Phase 1

## Abstract

We study cyclic difference sets with parameters (v,k,λ)=(4p−1,2p−1,p−1), p prime. Using the prime multiplier, quotient moments, exact orbit subset sums, cyclotomic correlations and certified number-field short-vector enumeration, the attached table supplies an exclusion witness for every one of the 1,227 cyclic prime-order entries marked Open in the pinned La Jolla Difference Set Repository snapshot, with 10,587 ≤ v ≤ 749,691. We also include four entries already marked No (Schmidt) in that snapshot but open in the pinned historical GSI-R-0019 ledger. This is a catalogue-relative computational result, not an assertion of 1,231 previously unknown mathematical theorems. The elementary proof obligations are derived below, and the executable evidence is separated by stage. Lean formalization is not yet part of this release.

## 1. Definitions and the multiplier

Write G=Z/vZ additively. A difference set D⊂G has |D|=k and exactly λ ordered representations of every nonzero g as a−b with a,b∈D. Equivalently, with D also denoting its group-ring sum, J=Σ_{g∈G}g and D⁻ the inverted sum,

```
D D⁻ = p·1 + λ J,     k² = p + λv,     p=k−λ.
```

For these parameters p divides neither v nor k. Hall's prime-order multiplier theorem applies (p>λ and gcd(p,v)=1); no invocation of the stronger Second Multiplier Theorem is needed. In fact its application has this direct proof. Reduce the commutative group ring modulo p. Frobenius gives D^p ≡ [p]D, where [p] denotes dilation of group elements by p, not multiplication of coefficients by p. Thus

```
([p]D)D⁻ ≡ D^(p−1)(D D⁻) ≡ λ k^(p−1) J ≡ −J (mod p).
```

Each coefficient is an intersection size in [0,k]=[0,2p−1], hence either p−1 or 2p−1. Their sum is k², exactly p above the baseline (p−1)v. Exactly one coefficient is k, so [p]D=D+a for some a. Since 2k−v=−1, k is invertible modulo v. Put b=k⁻¹Σ_{x∈D}x modulo v; summing [p]D=D+a gives (p−1)b=a. Therefore E=D−b satisfies [p]E=E. Every putative solution can thus be represented by a union of full p-multiplication orbits.

This establishes the application inline; the named theorem is classical [1]. The reductions below are ordinary proofs plus finite-check arguments, not machine-checked Lean statements.

## 2. Quotient moments and exact orbits

For any divisor q of v put U=v/q and u_j=|{x∈E:x≡j mod q}|, 0≤u_j≤U. Projection of the group-ring identity gives

```
Σ_j u_j = k;    Σ_j u_j² = Q=k+(U−1)λ=p+Uλ;
Σ_j u_j u_(j−s) = Uλ    for nonzero s in Z/qZ.
```

For any nontrivial character χ of this quotient, α=Σ u_jχ(j) satisfies α ᾱ=p. If q is prime and d=ord_q(p), the nonzero residues split into f=(q−1)/d cosets of <p>. The u-values are constant on each coset, say w_i, with u_0 separate. Consequently

```
u_0 + d Σ_i w_i = k;   u_0² + d Σ_i w_i² = Q.
```

Enumerate the p-orbits on Z/vZ exactly. An orbit of length L whose projected residues are zero contributes L to u_0. An orbit projecting to a nonzero coset contributes L/d to its common w. Each orbit is either selected once or not selected. The update S ← S ∪ (S+length) computes exactly the attainable one-coordinate counts; bitset shifts implement this recurrence. Multiplication by units of Z/vZ gives bijections between nonzero projected cosets (units modulo a prime lift to units modulo v), so the attainable bitsets for nonzero cosets agree. The verifier nevertheless constructs and checks these equalities. All orbit totals must equal U. These are necessary constraints: a surviving reduced tuple need not lift to a difference set.

## 3. The quadratic 3-coset obstruction

When q≡3 mod 4 and d=(q−1)/2=m, the two nonzero cosets are the squares and nonsquares. Put u_1,u_2 for their respective common multiplicities. Quadratic Gauss periods are (−1±√(−q))/2. Thus, with A=2u_0−u_1−u_2 and B=u_1−u_2,

```
α = (A+B√(−q))/2,    A²+qB²=4p.
u_0 = (k+mA)/q,     u_1=(2u_0−A+B)/2,     u_2=(2u_0−A−B)/2.
```

The sign of B can be chosen nonnegative by a nonresidue multiplication; both nonzero class bitsets coincide. Enumerate 0≤B≤floor√(4p/q), test the residual 4p−qB² for an exact square, and use both signs of A (zero once). Since q|v, integrality of u_0 is equivalent to A≡−1 mod q. Every candidate must be integral, in [0,U], meet both moment equations, and pass its orbit bitsets. Empty candidate sets certify exclusion. The package does **not** rely on an extra q=3 divisibility prune 3|B; the final C verifier treats a strict-only outcome as unresolved and rechecks joint cases on unrestricted marginals.

### Closed-form special case v=3q

Let p,q be primes, v=3q=4p−1, p odd. Necessarily q≡1 mod 8. Let d=ord_q(p) be odd. The following necessary condition holds:
 
```
4d(d−1) ≤ q−1.
```

For the obstruction regime it suffices to consider d>3: d=1 makes the inequality trivial; d=3 implies q≡1 mod 24 and thus a prime q≥73. With d>3, U=3 and the mass equation modulo d gives u_0≡1 mod d, so u_0=1. Now view the same E modulo 3. Because p≡1 mod 3, multiplication by p on CRT coordinates acts trivially mod 3 and has orbit length d on each nonzero q coordinate. Of the three residues with q-coordinate 0, exactly one is selected. Relabel mod 3 so this is the zero coordinate (a CRT translation that leaves the fixed property unchanged, since p≡1 mod 3).

Write the three mod-3 counts as x_i=ε_i+d n_i, where ε=(1,0,0), n_i integers, Σ n_i=3(q−1)/(2d)=3f/2. Let a_i=n_i−f/2, so Σ a_i=0. The mod-3 quadratic norm with A=3x_0−k and B=x_1−x_2 gives

```
3q+1 = (2+3d a_0)²+3d²(a_1−a_2)²
      = 4 + 12d a_0 + 6d² Σ a_i².
```

The vector a is not zero, since q>1. For integer a with zero sum and nonzero vector, Σa_i²≥2 and Σa_i²≥−2a_0 (if a_0 is negative, the other two have sum −a_0, and each integer square is at least its absolute value). Hence 12d a_0+6d²Σa_i² ≥6d(d−1)Σa_i²≥12d(d−1). Subtract 4 and divide by 3 to obtain the stated bound. Therefore 4d(d−1)>q−1 excludes v=3q. This argument is a separate closed-form necessary condition, not an additional count of replayed catalogue rows. The odd-order hypothesis is explicit; there is no assumption q≡3 mod 4 in this special argument.

## 4. Higher-coset moment and cyclotomic tests

Define M1=(k−u_0)/d and M2=(Q−u_0²)/d. The identity qQ−k²=(q−1)p and Cauchy's inequality for the q−1 remaining entries give

```
(q u_0−k)² ≤ (q−1)²p,      f M2≥M1².
Δ=f M2−M1²,
(f w−M1)²≤(f−1)Δ       for each candidate w.
```

The last inequality is Cauchy on the f−1 complementary coordinates. The verifier scans an outward-rounded interval for u_0 and w, tests the exact polynomial inequalities, integrality, and bitset membership. For sorted allowable values c_min…c_max, the DFS state (remaining r, sum s, square sum t) may be pruned only when one of these necessary tests fails:

```
r c_min≤s≤r c_max; r c_min²≤t≤r c_max²;
s²≤r t; t≤(c_min+c_max)s−r c_min c_max.
```

The last follows from (w−c_min)(w−c_max)≤0. Recursively take the smallest available value (repetitions allowed) or skip it. For r=1 check the exact remaining value and square; for r=0 require both residual sums to be zero. This exhausts sorted multisets unless a cap trips, in which case no exclusion is emitted.

When f=6, retain additionally the full nonzero-offset autocorrelation. Let g generate the units modulo q, and label classes C_j=g^j<p>. Put N_ab=|{y∈C_b:y+1∈C_a}|. For offset in C_s the required sum is

```
u_0(w_s+w_(s+3)) + Σ_(a,b) N_ab w_(s+a) w_(s+b) = Uλ .
```

All class subscripts are modulo 6. Here −1 has class index 3 because d odd. Scaling the difference offset by g^s proves the formula (the two terms involving zero are separated); the verifier computes N by explicitly visiting residues. Cyclic rotation of the w variables corresponds to a multiplier relabeling, so a minimum may be placed at index zero. All distinct lexicographic permutations of the five remaining sorted entries are then tested, including duplicate values. If no permutation satisfies the six equations, the multiset cannot arise from a difference set.

## 5. Joint quadratic-coset test

Let distinct q1,q2≡3 mod 4 divide v, with orders m_i=(q_i−1)/2 and gcd(m1,m2)=1. The Chinese remainder theorem makes the orbit classes products of the two three-class partitions, so write b_ij for common counts (i,j=0,1,2 with 0 the zero residue). Bounds are 0≤b_ij≤U12=v/(q1q2); row and column margins use weights (1,m_i,m_i). The same orbit bitset construction uses increments L divided by the product of the relevant nonzero-class sizes, possible because the two orders are coprime.

Write A_i=2b_i0−b_i1−b_i2 and B_i=b_i1−b_i2. Evaluation at a primitive character nontrivial at both primes gives

```
4α = X+Y√(−q1)+Z√(−q2)+W√(−q1)√(−q2),
X=2A_0−A_1−A_2,  Y=A_1−A_2,
Z=2B_0−B_1−B_2,  W=B_1−B_2.
```

Since αᾱ=p, independent coefficients of 1 and √(−q1)√(−q2) give

```
X²+q1Y²+q2Z²+q1q2W²=16p,   XW=YZ.
```

For W=0, YZ=0: enumerate the two residual quadratic norms, including the common zero case once. For W≠0, let R=Z²+q1W²>0. Then

```
R(Y²+q2W²)=16pW²,    X=YZ/W.
```

Enumerate |W| from 1 to floor√(16p/(q1q2)), and |Z| within the remaining quadratic bound. Test exact divisibility, square Y², both relevant signs and integrality of X. This is exhaustive. Given candidate margins x_i,y_j from the quadratic norm equations, let Ay=2y_0−y_1−y_2, By=y_1−y_2. Then

```
A_0=(Ay+m1 X)/q1,  B_0=(By+m1 Z)/q1,
A_(1,2)=(2A_0−X±Y)/2, B_(1,2)=(2B_0−Z±W)/2,
b_i0=(x_i+m2 A_i)/q2, b_i(1,2)=(2b_i0−A_i±B_i)/2 .
```

All divisibilities, bounds, and both weighted margins are checked; a real solution yields at least one of these integer matrices. The C code additionally tests orbit reachability. An exclusion requires no matrix on the unrestricted admissible marginals, or no orbit-compatible matrix among them. The audit explicitly demonstrates that the original additional B%3 prune is not needed for any of the 33 joint records.

## 6. CM-field/compositum SVP tier

For q prime with f even and odd d, the degree-f fixed subfield K of Q(ζ_q) under <p> is totally imaginary (complex conjugation not in <p>). In this field p splits completely because its Frobenius is trivial in the quotient Galois group. The period basis η_j=Σ_{a∈C_j}ζ_q^a represents the quotient character value as α=Σ_j(w_j−u_0)η_j, since Σ_jη_j=−1. Computation certifies the number field and integral coordinate changes using nfinit, nfcertify, discriminant and unimodularity checks. Composita for distinct primes use product period bases; distinct prime conductors give disjoint prime cyclotomic fields. In particular the degree-12 cases have a quadratic q=3 component, and q1=31,q2=43 give degree 36.

For a CM field of degree 2r in which p splits completely, αᾱ=p implies (α) contains exactly one prime in each conjugate pair above p, with exponent one. Enumerate all 2^r ideal patterns or certified Galois orbit representatives. If every embedding satisfies |σ(α)|²=p, its trace length is 2rp. For any nonzero vector in such an ideal, the absolute field norm is a nonzero multiple of p^r; AM–GM over the embedding squared moduli gives trace length at least 2rp. Thus any required α lies within the verifier's inclusive short-vector bound 2rp+1. The enumeration uses an integral ideal basis, exact trace Gram form G, two unimodular lattice basis reductions (|det U|=1) and exact rational factorization G=U_tri^T D U_tri with D positive diagonal and U_tri unit upper triangular. The reduction basis matrices are distinct from U_tri.

Descending from the last coordinate, write the remaining quadratic radius R and s=Σ_(j>i)(U_tri)_ij y_j=a/b in lowest terms (b>0). The exact allowed integer interval is

```
|b y_i+a|² ≤ floor(R b²/D_i);
h = isqrt(floor(R b²/D_i)),
ceil((-h−a)/b) ≤ y_i ≤ floor((h−a)/b).
```

Update R by the exact diagonal term, reject negative remainder, exclude zero and use the rightmost nonzero positive sign convention. This is exhaustive within the bound. All exact short-vector sets/counts are cross-checked against qfminim, with caps treated as failure. For trace-equality vectors, exact field arithmetic checks αᾱ=p. Neither the high precision setting nor an approximate lattice reduction is a substitute for the rational enumeration; GP's exact arithmetic and implementation are part of the trusted computing base.

Recover integer quotient multiplicities using the sum constraint (u_0=(k−dΣ c_j)/q for c_j=w_j−u_0) and the first and second moments; bitset-check necessary reachability. For composita, the character coefficients and single-prime margins constrain the integral count matrix using both signs and relevant cyclic coset shifts; test integrality and all entries in [0,v/(q1q2)]. See the explicit arithmetic in the canonical cells. The degree-36 computation independently matches the canonical primary norm-vector orbits, accounting for the distinct primitive-root indexing. Absence of integer matrices for *all* unfiltered marginals excludes the row; survival alone proves nothing.

## 7. Exact catalogue provenance and scope

All three following public snapshot files were downloaded and SHA-256 checked during the 22 December Phase 1 audit. The pinned digest, not a moving branch name, defines the input.

| Source | SHA-256 |
|---|---|
| [La Jolla ds.json, commit 83606cdf94d4409c849c44ebe6d69eadcc4385d4](https://github.com/dmgordo/difference-sets/blob/83606cdf94d4409c849c44ebe6d69eadcc4385d4/ds.json) | `3c571c268a00a00e7d75568fcf00f93c0bf7e6eb3bd1791848bf9dbf1918f05c` |
| [GSI-R-0024 cyclic_open.csv](https://raw.githubusercontent.com/Generalised-Superintelligence/Cyclic-Difference-Sets/main/checks/gsi-r-0024/data/cyclic_open.csv) | `dd50880fc57e289102c33d4d05190ff1b195f5e87d4f8a7a31f55ccf53d69a91` |
| [GSI-R-0019 ledger.csv, commit 19bafa7ba044258d280862ff84c1b6a2b0dd94f3](https://github.com/Generalised-Superintelligence/Cyclic-Hadamard/blob/19bafa7ba044258d280862ff84c1b6a2b0dd94f3/checks/data/ledger.csv) | `defb8cc9a46660e57347da84b300bb913af90181b43f2a9e1fc2122d0b3c40d1` |

The exact 1,227 cyclic Open prime-order Hadamard entries of the first snapshot with v≤749,999 match `data/prime_order_gordon_open_exclusions_v5_1227.csv` by v (also 197 below 100,000 and 1,030 in [100,000,750,000); min 10,587, max 749,691). All 1,227 are undecided in the second snapshot. In (10,000,100,000), the third snapshot has 546 open prime-order rows and 1,565 open composite-order rows. Among the 546, 197 are Gordon-Open and 349 Gordon-No. The latter consist of the four Schmidt rows 35,131; 41,323; 48,387; 64,387 (included as cross-checks in Step 3B) and 345 other rows already marked No, including 10,011; 10,203; 10,731. Those 345 are reported as previously replayed in Colab; they were **not replayed in this Phase 1 sandbox** and no corresponding full log is included here.

The Gordon snapshot contains 5,177 open composite-order rows with **10,000<v≤749,999** and 5,181 open composite-order rows with v≤749,999 including four below 10,000 (3,439; 4,355; 8,591; 9,423). This distinction corrects the unqualified 5,177 count.

| Evidence tier | Scope | Provenance |
|---|---|---|
| Step 3A | 1,205 elementary Open rows; 23 controls | Newly replayed on GCC 14.2.0; log, audit, corrected C. Previous 345 Gordon-No rows are separate prior Colab claim. |
| Step 3B-exact | 25 rows (21 norm, 2 orbit, 2 composite norm), 1,106 selected representative lattices | Canonical Python 3.13.5/GP 2.15.4 cloud execution 7.66s; identical 25 record arrays to separate Colab report; 21 Gordon-Open plus four Schmidt cross-checks. |
| Step 3C | One Gordon-Open row v=169,291=31·43·127, p=42,323; 7,328 degree-36 ideal-orbit representatives | Earlier audited Colab execution 846.19s; exact norm-vector canonical set match (8=8); 0 integer hits. Archived report hash checked here; Step 3C not rerun in Phase 1. |

Counts 1,205+21+1=1,227 and 1,106+7,328=8,434 agree. The latter are selected-row lattice representatives, not all possible ideal masks and not a count including every auxiliary control/marginal run. The 26 SVP rows use rational/integer enumeration within the PARI/GP 2.15.4 setting checked against qfminim; this is **not** a second independent CAS implementation or a Lean proof. No novelty claim is made about any isolated earlier paper not represented in the catalogues. No exclusions are claimed for the remaining composite-order families, v>749,999, or the full Song–Golomb conjecture. The claims are conditional only on the classical/inline mathematics and faithful trusted computational arithmetic; an independent CAS and Lean kernel verification remain desirable.

## References

1. M. Hall Jr., “A survey of difference sets,” *Proc. Amer. Math. Soc.* 7 (1956), 975–986. [doi:10.1090/S0002-9939-1956-0082502-7](https://doi.org/10.1090/S0002-9939-1956-0082502-7).
2. L. D. Baumert, *Cyclic Difference Sets*, Lecture Notes in Mathematics 182, Springer (1971). [doi:10.1007/BFb0061260](https://doi.org/10.1007/BFb0061260).
3. E. S. Lander, *Symmetric Designs: An Algebraic Approach*, Cambridge University Press (1983), LMS Lecture Note Series 74.
4. H.-Y. Song and S. W. Golomb, “On the existence of cyclic Hadamard difference sets,” *IEEE Trans. Inform. Theory* 40(4) (1994), 1266–1268. [doi:10.1109/18.335939](https://doi.org/10.1109/18.335939).
5. L. D. Baumert and D. M. Gordon, “On the existence of cyclic difference sets with small parameters,” *High Primes and Misdemeanours: Lectures in Honour of the 60th Birthday of Hugh Cowie Williams* (2004); preprint [arXiv:math/0304502](https://arxiv.org/abs/math/0304502).
6. D. M. Gordon, [La Jolla Difference Set Repository](https://github.com/dmgordo/difference-sets), pinned commit above.
7. Generalised Superintelligence, [GSI-R-0019](https://generalised.si/research/cyclic-hadamard-difference-sets), historical ledger at pinned commit above; use the pinned ledger, not current discovery claims.
8. Generalised Superintelligence, [GSI-R-0024](https://generalised.si/research/difference-set-table), pinned table digest above.
9. PARI Group, [PARI/GP](https://pari.math.u-bordeaux.fr/), version 2.15.4; function documentation for qfminim, qfgaussred, nfcertify, nfelttrace and ideal arithmetic.
