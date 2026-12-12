# Affine profile search: cost, realization and coverage

Alexander Kolpakov

This audits [the affine Hermitian-profile operation](AFFINE_HERMITIAN_PROFILE_SEARCH.md), including its changed-prime realization test and its fixed-library coverage obstruction. The operation genuinely leaves a prescribed profile ray. It does not yet select a minimum-bearing line and profile space on every marked input.

The listing and class arguments were checked separately. The band replay was inspected but not run again. The coverage argument is a proof, not an experimental failure rate or a claim about the output distribution of the published quantum algorithm. Published manuscripts are unchanged.

## Searching a supplied space

Let $K=\mathbb Q(\zeta_{2n})$, $F=K^+$, and $R=\mathbb Z[\zeta_{2n}]$. For a nonzero word $w$ of a ring-rank-$r$ lattice $L$, put
\[
 I=(L:w)\supset R,\quad C=I^{-1},\quad
 h=h_w,\quad P=hI\bar I,\quad g=(NP)^{1/n}.
\]
The saturated line $Kw\cap L$ has squared determinant scale $g$. A realized profile is $b=h z\bar z$ for $z\in I$. It is totally positive, belongs to $P\cap F$, and has physical energy $\operatorname{av}(b)$. The ideal $P$ may be fractional: candidate integrality here means membership in this value lattice, not necessarily in $O_F$.

Given a written rational affine $s$-plane $W\subset F$, rational and integer linear algebra compute $(P\cap F)\cap W$, including its translate. For any nonzero difference $v$,
\[
 vR\subset P,\qquad
 \operatorname{av}_F|v|\ge |N_Kv|^{1/n}\ge g.
\]
Eligible profiles through energy $B$ therefore have pairwise mean-absolute separation at least $g$ and lie within distance $2B$ of any one of them. Volume packing in the actual difference space bounds their number by $(1+4B/g)^s$. This count alone does not price finding them.

For the algorithm use the rational metric $\operatorname{av}_F(v^2)$. Positivity and the trace bound give radius $\sqrt{n/2}\,B$. After $3/4$-LLL reduction of the difference lattice, its first vector has length at least $g$ and successive Gram--Schmidt lengths drop by at most $\sqrt2$. All are at least $2^{-s/2}g$. Affine Fincke--Pohst enumeration, including failed prefixes, costs
\[
 2^{O(s^2)}
 \left(1+\sqrt{n/2}\,B/g\right)^{O(s)}
 \operatorname{poly}(S).
\]
The perpendicular component of the affine translate is retained. Exact trace comparisons and positive definiteness of $\operatorname{av}_F(bxy)$ test the final candidates. HNF, rational Gram--Schmidt and inverse-Gram coordinate bounds charge their bit sizes.

For the **first** output of B(b), in dimension $D=rn$,
\[
 B=q(w)\le \Phi_D^2\operatorname{nd}_{\min}(L)^2
       \le \Phi_D^2g,\qquad
 \Phi_D=\frac{(\sqrt D+7)^2}{2\pi}.
\]
The second inequality uses the saturated line as a sublattice. At fixed $r$ and $s=O(\log n)$ the complete enumeration is quasipolynomial. Searching all $n^{O(s)}$ choices of relative lag positions preserves that bound.

The proof permits an input-dependent $W$, but constructing it must also be charged. At rank greater than one, $Kw\cap L$ itself need not contain a global minimum. At rank one the line issue disappears, while profile-space selection and realization remain.

## Why unchanged cofactor primes can be ignored

For a candidate set $u=b/h$. Assume every distinct pair $Q,\bar Q$ in the support of $uR$ passes prescribed-generator recognition for the unit-polarized ideal $Q/\bar Q$. In dyadic cyclotomic fields this is equivalent to principality: a totally positive real unit is a square of a real unit.

Construct $V$ with zero valuations outside that support. This is legitimate even when the original cofactor has large nonprincipal support, because $I\supset R$ gives $v_Q(I)\le0$ everywhere. At a changed pair choose
\[
 v_Q(I)\le a\le v_Q(u)-v_{\bar Q}(I)
\]
and assign valuations $a,v_Q(u)-a$. At a conjugation-fixed prime require $v_Q(u)$ even and its half at least $v_Q(I)$. These are necessary and sufficient local membership constraints. Dyadic evenness follows from $u\in F$ and ramification of $K/F$; membership still needs checking.

The resulting ideal has $V\subset I$ and $V\bar V=uR$. Every factor of $V/\bar V$ is a power of a tested principal pair quotient. Thus
\[
 [V]+[\bar V]=0,\qquad [V]-[\bar V]=0,\qquad 2[V]=0.
\]
Oddness of the full dyadic class group forces $V$ principal. A generator $v$ has $v\bar v/u$ a totally positive real unit. Dividing by its real-unit square root gives exact norm $u$. Prescribed-generator recognition with polarization $1/u$ recovers the generator directly; the original Gram verifies its word.

No additional global norm condition is missing. This uses oddness and unit signatures, not a class-number-one assumption. The useful distinction is that **unchanged cofactor primes need not pass the test**. A unit ratio has no pair tests at all. Failure of one pair test does not prove that the candidate has no realization.

The ingredients are established ideal arithmetic and prescribed-generator recognition; the changed-support restriction is the refinement of their use here. [Norm-ray and unit facts](NAMED_PROFILE_FIELD_REALIZATION.md) · [Lenstra--Silverberg, Theorem 1.3](https://doi.org/10.1137/17M115390X)

## The arbitrary-class fallback is still exponential

Set $D_u=(u)C\bar C$. Membership $b\in P$ makes it integral. Every solution corresponds to $A=(z)C$ with $A\bar A=D_u$, and recognition on $(AI,1/u)$ recovers a solution. Fixed primes have forced exponents or reject. At distinct pairs the number of allocations is
\[
 M_u=\prod_{\{Q,\bar Q\}}\bigl(1+v_Q(D_u)\bigr).
\]
Every odd prime ideal has norm at least $2n+1$. Both members of a pair contribute to $ND_u$, so
\[
 \log_2 M_u
 \le\frac{\log_2 ND_u}{2\log_2(2n+1)}
 \le\frac{n\log_2(B/g)}{2\log_2(2n+1)}.
\]
The factor two is essential. At the first approximate word, quantum square-root search gives
\[
                2^{\,n/2+O_r(n/\log n)}\operatorname{poly}(S),
\]
including the quasipolynomial profile-list overhead.

A returned word can be checked exactly. The claim that every cheaper allocation failed retains the bounded search error. Factoring, failed candidates and the error budget across the list belong to the total cost. Cheap listing therefore does not make arbitrary candidate realization quasipolynomial. [Allocation algorithms](../../WITTPIC_ALLOCATION.md) · [Allocation width](../../ALLOCATION_BRANCH_WIDTH.md)

## The earlier band control is repaired

The family $A_M=(4M-1)\operatorname{Id}+(2M+1)G$ has minimum $138M+60$, while roots cost $138M+66$. At the root anchor $I=C=R$, the conformal scale budget is one, and every winning relative phase has full field degree. [Earlier control](PHASE_PROFILE_SELECTION_AUDIT.md#an-arbitrarily-accurate-anchor-can-still-miss-every-proper-phase-field)

Nevertheless, the new three-lag search leaves precisely
\[
 1,\qquad 3-\phi_1-\phi_2+\phi_3,\qquad
 \phi_j=\zeta^j+\zeta^{-j},
\]
for all dyadic $n\ge64$ and integers $M\ge2$. The reviewed symbolic procedure partitions 117 energy-eligible tuples into these two survivors and 115 uniformly negative candidates. Coefficient-energy-three reconstruction realizes the second as $1-\zeta+\zeta^3$.

The replay checks that Laurent identity and the negativity certificates. It does not exercise generic affine LLL enumeration or prove that the touched-prime test passes on this candidate. Reconstruction is a separate valid procedure; the earlier full-shell proof supplies optimality. This example must no longer be used as a failure of the enlarged search. Supplied autocorrelation reconstruction and narrow-support lag completion already appear in [Profile realizability](../../PROFILE_REALIZABILITY.md#recovering-the-vector-from-ordinary-autocorrelations).

## A fixed library misses every improvement

Fix, before choosing the metric, $N_0$ rational affine spaces of relative profiles, each of dimension at most $k$. Their orientations and coefficient heights are arbitrary. Use the rational half-Fourier segment of [Dense first-wall fractions](DENSE_FIRST_WALL_FRACTIONS.md).

Every relevant word has $q_0(x)\le2n^4$. Each coefficient of the integral relative value $u=x\bar x$ has absolute value at most $2n^4$, being a signed correlation sum. Some $k$ coordinate functionals are injective on a fixed affine $k$-plane. It therefore contains at most $(4n^4+1)^k$ integer values in this box, regardless of how many words realize each value.

For a fixed represented value other than $1$, the clipped-norm argument bounds the chance of passing the hot-place energy test by $\exp(-c n/\log n)$. All its factors have the same embedding magnitudes and the same energy throughout the rational invariant segment. The union bound costs
\[
              N_0(4n^4+1)^k\exp(-c n/\log n).
\]
A preselected quasipolynomial library of logarithmic-dimensional spaces consequently misses every improvement with high probability. More generally the proof works if $\log N_0+k\log n$ is a sufficiently small constant multiple of $n/\log n$. Physical realization may be granted for free. Adaptive selection among the same preselected library does not change this bound.

A public point of the segment can replace the uncomputed first wall. The segment starts with $g_0=1$, ends with $g_1\le3/n^2$, and its eigenvalues lie in $[n^{-4},3]$. Exact determinant comparisons locate
\[
                       1/(3n)<g_t<2/(3n).
\]
The logarithmic derivative is $O(n^4)$. Moreover $\log g_t$ is concave with derivative zero initially, since the endpoint has trace $n$; hence it decreases. Thus $O(\log n)$ bisections around $1/(2n)$ suffice. Minkowski gives $\mu_t\le ng_t<2/3$, while roots retain energy one. Unary semistability and $\Phi_n^2g_t>1$ make the entire independent root frame valid under B(b)'s bounds for sufficiently large $n$.

Just beyond the first wall, roots can instead be arbitrarily close to the new minimum. That is an existence statement about the wall point. The public determinant construction supplies validity of the frame, not arbitrary accuracy.

These statements concern a preselected library and a frame satisfying the approximation contract. They do not predict B(b)'s actual output distribution. The sampled exclusion property is a high-probability theorem, not an individual-instance certificate. Most importantly, orientations computed from the particular full Gram are correlated with its Fourier weights; the fixed-value union bound cannot simply be reapplied to them.

## What remains for the unrestricted target

The operation now changes profiles, tolerates arbitrary untouched cofactor classes in its fast branch, and repairs the earlier exact control. The remaining tasks are distinct:

1. At higher rank, acquire a minimum-bearing line or price a covering family of lines.
2. Construct a minimum-bearing profile space from the full input with a proved cost and coverage bound.
3. Price realization on the nontrivial classes encountered, rather than discard them.

The fixed-library obstruction addresses the second task for that specified rule. The exponential fallback addresses general allocation cost. Neither is a lower bound against unrestricted quantum SVP, and neither resolves it.
