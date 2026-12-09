# A shared odd-Witt interpolation space with a growing affine radius

Source audit, 2026-12-08. FINAL/FROZEN after all four full final combined-copy reviews: author, root, proof auditor and as-of/results auditor PASS. Both working proofs also passed all four full saved-copy reviews. No mathematical program or experiment was run.

This note acquires a nonzero common-word annihilator at a growing radius. Appendix A gives a completely priced original-word readout when its finite-coordinate test passes; this test is not guaranteed on every input. Its unbundled binomial manuscript dependency is identified there, and the required fixed-exponent arithmetic reduction is reproduced. Neither part proves a uniform complete-ball or global SVP algorithm.

## 1. Input, bank and finite parameter

Let K=Q(zeta_(2n)) have dyadic degree n>=2, R=O_K, and let I be any nonzero fractional R-ideal. Its metric is

\[
 q(x)=\operatorname{av}_K(\alpha x\bar x),\qquad
 g=g(I)=(NI)^{2/n}\operatorname{GM}_K(\alpha),
\]

where alpha is totally positive in K^+. The rational target v in K and rational cap B>0 are written inputs. No integrality or balance assumption is placed on this metric. All logarithms below are natural.

Choose an integer D with 1<=D<2n. For every positive odd a<=D put sigma_a(zeta)=zeta^a and give X_a weight a. Let P_D be the set of odd partitions of weight at most D, including the empty partition. Write a partition as the multiplicity vector j=(j_a), and put

\[
 N=|P_D|,\quad
 A=N^{-1}\sum_{j\in P_D}\sum_a j_a,\quad
 C=N^{-1}\sum_{j\in P_D}\sum_a j_a\log a,\quad
 F=N^{-1}\sum_{j\in P_D}\sum_a\log(j_a!).                 \tag{1}
\]

Euler's odd/distinct partition bijection identifies P_D with the strict partitions of weight at most D. Let L be their mean number of parts. Thus A,L are positive rational numbers, while C,F are finite logarithmic sums of positive integers.

For a rational 0<t<1 set S_D(t)=sum_{a odd<=D} t^a and define

\[
 \mathcal C_D(t)=\frac{A}{2\mathrm e S_D(t)}
    \exp\!\left(\frac{C+L\log2+D\log t}{A}\right).          \tag{2}
\]

With fixed positive slack, B/g below (2) permits acquisition of a nonzero polynomial P in K[X_a:a odd<=D], of weighted degree at most D, such that

\[
 P((\sigma_a x)_a)=0\quad
 \text{for every }x\in I\text{ with }q(x-v)\le B.             \tag{3}
\]

One may acquire the entire first canonical filtration term; every polynomial in it has (3). The quantum acquisition is zero-error correct-or-failure, with constant success probability amplified at the charged cost in Section 5. With the exact rational choice t=D/(D+A), we prove

\[
 \mathcal C_D(t)=\Theta(D^{1/4}(\log D)^2),\qquad
 N=\exp(O(\sqrt D)).                                        \tag{4}
\]

Consequently choosing D comparable to (log log(2n))^2 gives polylogarithmic auxiliary ring rank and a growing admissible radius of order sqrt(log log n)(log log log n)^2. This is interpolation; uniformly extracting an original word from the equations remains unproved.

The inherited geometric step is the [canonical-filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration). The arbitrary-target Gaussian construction is already used in the unpublished workspace manuscript `research-audits/dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md`. [Generic odd value-module acquisition](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md) is already available; weighted odd taps also occur in the unpublished workspace manuscript `research-audits/dyadic-single-row/POWER_SUM_READOUT_OF_CONJUGATE_WORDS.md`. These are antecedents, not bundled proof dependencies: the particular module, determinant, Gaussian metric and evaluation argument are given below. No common-word readout is imported from them.

## 2. Integral odd-Witt coordinates and exact local enlargement

Define rational polynomials W_m recursively for odd m by

\[
 W_m=\frac{X_m-\sum_{d\mid m,\ d<m}dW_d^{m/d}}{m}.
                                                               \tag{5}
\]

They use only X_a with a|m, are weighted homogeneous of weight m, have leading term X_m/m when larger-index variables are ordered first, and have only odd denominators.

For every x in R, all W_m((sigma_a x)_a) belong to R. Write x=sum_j c_j zeta^j with integer c_j. The formal series

\[
 f_x(T)=\prod_j(1-\zeta^jT)^{-c_j}\in1+TR[[T]]
\]

has a unique Euler product f_x(T)=prod_{m>=1}(1-w_m T^m)^(-1), with w_m in R: remove the coefficient of T^m successively. Logarithmic differentiation gives

\[
 [T^m]\,T f_x'(T)/f_x(T)=\sum_{d\mid m}d w_d^{m/d}.
\]

For odd m the left side is sigma_m x. All divisors of odd m are odd, so (5) identifies w_m with W_m at the common conjugate tuple. This is the standard big-Witt ghost/Euler-product construction; see [Connes--Consani, *On the arithmetic of the BC-system*, Section 5, formulas (40)--(43)](https://math.jhu.edu/~kc/submitwitt.pdf#page=13). The displayed argument supplies the specialization needed here.

This integrality extends to x in R tensor Z_p at every odd p: approximate by elements of R p-adically and use continuity of the finitely many rational polynomials and closedness of R tensor Z_p. The taps must remain conjugates of one common x; independent normalized coordinates are not being asserted integral-valued.

The original coefficient module is

\[
 M_0=\bigoplus_{j\in P_D}
       \left(\prod_a\sigma_a(I)^{-j_a}\right)X^j.
\]

For each rational odd p<=D choose one semilocal generator b of I tensor Z_(p), generating I at every prime above p. Ideal CRT and normal forms acquire such a b to the finite precision used below; a global principal generator of I is not assumed. Put Z_a=X_a/sigma_a(b). The Z^j form a local basis of M_0. Their actual arguments at x in I are the conjugates of x/b, which is p-integral.

Replace this local basis by W^j(Z)=prod_a W_a(Z)^(j_a), j in P_D. Its values are integral. It spans an overmodule of M_0: the ghost identities X_m=sum_{d|m}dW_d^(m/d) express every ordinary monomial as an integer combination of W-monomials of the same weight. The change is triangular with diagonal prod_a a^(-j_a), and therefore determinant

\[
 \Delta_D=\prod_{j\in P_D}\prod_a a^{-j_a}=\exp(-NC).          \tag{6}
\]

Apply this replacement at every odd p<=D, retaining M_0 at all other primes, including 2. HNF in a finite quotient glues them to an acquired projective module M. Formula (6) accounts for its complete index. The index does not depend on which coherent semilocal generators construct its local lattices.

For precision, write the finite Witt matrix and take a common odd denominator Q. All prime factors are <=D. A coarse polynomial height bound follows directly from (5): proper odd divisors d satisfy d<=m/3, and the denominator-height recurrence is bounded by log m plus sum_{d|m,d<m}(m/d) times the earlier common-denominator heights. An O(m^3 log(2m)) induction suffices, since sum_{q odd>=3}q^(-2)<1. Numerator heights obey the same bound after charging the number of weighted monomials. Products of weight <=D and then the common denominator across all m<=D still have polynomial-in-D logarithmic height. Alternatively the actually written coefficient matrix gives a common denominator with height polynomial in its size. Hence M_0 is contained in M contained in Q^(-1)M_0, and only finite polynomial-bit precisions are required.

## 3. Gaussian metric and exact determinant

At each complex embedding make the shifted monomials prod_a(X_a-sigma_a v)^(j_a), j in P_D, orthogonal, with squared lengths

\[
 \prod_a j_a!\left(\frac{\rho}{\sigma_a\alpha}\right)^{j_a},
 \qquad \rho>0\text{ rational}.                              \tag{7}
\]

Translation lowers weighted degree and has determinant one. Thus it stays inside the same space, even for a nonintegral target. The integral module remains defined in the unshifted physical coordinates. Normalized trace computes a rational positive Gram matrix exactly. Conjugate ideals have the same ideal norm, and conjugate weights the same geometric mean, giving

\[
 \log g(M)=A\log(\rho/g)+F-2C
           =A\log(2\rho/g)-C-L\log2.                         \tag{8}
\]

The 2 in the index contribution is from squared normalized determinant: the full ordinary index is exp(nNC).

The identity F-C=(A-L)log2 is exact. Let P(z)=prod_{a odd}(1-z^a)^(-1)=prod_{j>=1}(1+z^j). Before multiplication by P(z), the generating series for the total log-factorial statistic minus the total log-part statistic is

\[
 \sum_{a\text{ odd}}\sum_{r\ge1}(\log r-\log a)z^{ar}.
\]

At k=2^v m with m odd its coefficient is v tau(m) log2, since sum_{a|m}log a=tau(m)log m/2. The series for total odd-part length minus total strict-part length is

\[
 \sum_{a\text{ odd}}\frac{z^a}{1-z^a}
       -\sum_{j\ge1}\frac{z^j}{1+z^j},
\]

whose coefficient at k is v tau(m). Multiplying by P(z), summing through D and dividing by N proves the identity. Equivalently strict length is sum_a s_2(j_a) under Glaisher's binary-multiplicity bijection.

At an actual x put h=alpha(x-v)overline(x-v). The squared local evaluation norm is

\[
 \sum_{j\in P_D}\prod_a\frac{(\sigma_a h/\rho)^{j_a}}{j_a!}
 \le t^{-D}\exp\!\left(\rho^{-1}\sum_{a\text{ odd}\le D}t^a\sigma_a h\right).
\]

Taking geometric means and using av(sigma_a h)=q(x-v)<=B bounds it by t^(-D)exp(B S_D(t)/rho). Choose the exact rational rho=B S_D(t)/A. Combining with (8) gives

\[
 \log\bigl(g(M)\operatorname{GM}\|\operatorname{ev}_x\|^2\bigr)
 \le A\log\!\left(\frac{B/g}{\mathcal C_D(t)}\right).         \tag{9}
\]

Every evaluation M->R is integral. If (9) is negative, the canonical-filtration evaluation lemma forces evaluation to vanish on the entire nonzero first term. Its geometric proof is rank-uniform: a nonzero evaluation quotient of a semistable first term has squared scale at most the ambient scale, whereas its integral ideal image has squared scale at least one, contradicting (9). The same first term works for all points in the original cap.

A nonzero constant output is possible when the ball is empty. No nonempty-ball premise is used, but a general emptiness-deciding algorithm is not claimed.

## 4. Growth of the finite cap

Write N(d) for the cumulative odd-partition count through d, and zero for d<0. Canfield's Corollary 2, printed page 15 of *From Recursions to Asymptotics: On Szekeres' Formula for the Number of Partitions*, states the distinct-part asymptotic

\[
 q(d)=\frac{e^{\kappa\sqrt d}}{4\,3^{1/4}d^{3/4}}
       (1+O(d^{-1/6+\epsilon})),\qquad \kappa=\pi/\sqrt3,
\]

for each fixed epsilon>0. [Canfield's primary statement](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v4i2r6/pdf#page=15) is the only partition asymptotic used. Euler's identity identifies these counts with odd partitions. Summing the final O(sqrt(d)log^2 d) terms with epsilon=1/12 yields

\[
 N(d)=c_0d^{-1/4}e^{\kappa\sqrt d}(1+O(d^{-1/12})),
 \qquad c_0=\frac1{2\kappa3^{1/4}}.                           \tag{10}
\]

Indeed, for j=d-s in that range the leading summand is q(d)exp(-kappa s/(2sqrt d)) times 1+O(log^4 d/sqrt d)+O(d^(-1/12)); the geometric sum is asymptotic to 2sqrt d/kappa. The earlier tail is smaller than every inverse power of d. These elementary errors are absorbed in (10).

Set eta=kappa/(2sqrt D), H=log(1/eta). Uniformly for 0<=s<=sqrt D log^2 D,

\[
 \frac{N(D-s)}{N(D)}=e^{-\eta s}
  \left(1+O(D^{-1/12}+D^{-1/2}\log^4D)\right).               \tag{11}
\]

For the remaining s<=D/2 a constant times exp(-eta s) bounds the ratio. For s>D/2 a polynomial in D times exp(-c sqrt D) bounds it. Thus all tails in the next sums are negligible even after O(D log D) divisor pairs and a log D weight.

Removing r copies of an odd part a proves

\[
 A=\sum_{a\text{ odd},r\ge1}\frac{N(D-ar)}{N(D)},\qquad
 C=\sum_{a\text{ odd},r\ge1}(\log a)\frac{N(D-ar)}{N(D)}.
\]

Apply (11) and sum r. For a<=1/eta, 1/(exp(eta a)-1)=1/(eta a)+O(1); beyond this range the exponential tail is summable. The odd harmonic and log-harmonic sums give

\[
 A=\frac{H}{2\eta}+O(\eta^{-1}),\qquad
 C=\frac{H^2}{4\eta}+O(H\eta^{-1}),\qquad
 C/A=H/2+O(1).                                               \tag{12}
\]

The error in (11) times H tends to zero, so it fits these error terms. Strict partitions of weight <=D have at most sqrt(2D) parts, whence L/A=O(1/H).

Use the exact rational t=D/(D+A). Since A=Theta(sqrt D log D), 1-t~A/D tends to zero and D(1-t)~A tends to infinity. The finite odd geometric sum therefore satisfies S_D(t)~D/(2A). Also

\[
 D\log t/A=-1+O(A/D),\qquad
 A/S_D(t)=\Theta((\log D)^2),\qquad
 \exp(C/A)=\Theta(D^{1/4}).
\]

Substitution into (2) proves (4). Constants are independent of I, alpha, v, n and B.

For D=m^2, an elementary rank bound is N<=exp(3m). With z=exp(-1/m), the cumulative count is at most z^(-m^2)prod_{a>=1}(1-z^a)^(-1). Decreasing-function integral comparison bounds the logarithm of this product by m sum_{r>=1}r^(-2)<2m. This product allows all positive parts and bounds our odd bank.

## 5. Acquisition, precision and original-bit costs

Enumerate P_D, compute rational A,L and the integer products defining C,F, and write the Witt matrix. All are polynomial in N,D and written bit sizes, without enumerating original words. All prime corrections are above known odd rational primes <=D. Coherent local ideal frames, finite quotient HNF and the Gram use the inherited exact ideal operations with the finite precisions of Section 2.

Formula (2) can be replaced algorithmically by a rational cap with fixed slack, using no transcendental-boundary comparison. Put

\[
 T=NA\in\mathbb Z_{>0},\quad
 P_0=\prod_{j\in P_D}\prod_a a^{j_a},\quad
 J_0=\prod_{j\in P_D}\prod_a j_a!,\quad
 H_0=\left(P_0^2t^{DN}/J_0\right)^{1/T}.
\]

Positive-root isolation acquires a rational h_0 with H_0/2<=h_0<=H_0. Define c_D=A h_0/(4S_D(t)). This is within fixed absolute factors of C_D(t)=A H_0/(e S_D(t)), and has polynomial written bit size. For B<=c_D g and rho=B S_D(t)/A, the determinant/evaluation product is at most (e/4)^A<1. The hypothesis is decidable exactly by raising to n: g^n=(NI)^2 Norm_(K/Q)(alpha) is positive rational. All root degrees and product heights are polynomial in N,D, so this calculation and its exact comparisons are charged in the same bound. Thus the algorithm works at the computable rational cap c_D with fixed slack, including equality B=c_D g when this is representable by the supplied data. B=0 is treated by exact membership of v.

Module and Gram heights are polynomial in n,N,D and the original input height beta, with an absolute exponent on beta. Physical degree is at most D; ideal products, shifts and Gram operations increase logarithmic heights by these explicit degrees and dimensions. Local normal forms do not introduce an uncharged ideal-class search.

The canonical filtration cost is uniform in ring rank N: `Corollary_9_9` in the [pinned upstream PartTwo](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean), together with `samplingRank` and `steps` in [Notions](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean), gives

\[
 \exp\!\bigl(O((N+1)^4\log^2(2n)+(N+1)^8)\bigr)
       \operatorname{poly}(\beta_{\rm aux}).                 \tag{13}
\]

Pinned upstream revision: `487d55985d80f85f6b749248c513ec43eae38336`. Its zero-error correct-or-failure calls and amplification are charged at this rank; the geometric evaluation lemma does not require fixed rank. Repeating until success gives zero-error expected cost; a fixed repetition budget instead retains its charged probability of reported failure. Since beta_aux is polynomial in n,N,D,beta with fixed original-bit exponent, D=O((log log(2n))^2) and D<2n make (13) quasipolynomial in n and polynomial in the original binary height. This includes all preprocessing and failed auxiliary calls.

All polynomial operations remain in the written weighted space of dimension N. There is no dense common-generator Frobenius substitution hidden in this acquisition cost.

## 6. Nontriviality, homogeneous scope and remaining extraction

The automorphisms sigma_a are distinct for odd a<=D<2n. Artin independence makes them K-linearly independent as functions on the Q-vector space K. After scalar extension to K they are independent linear coordinate forms. Substitution into a nonzero formal polynomial in these taps is injective. Thus (3) is not an identity valid on every x in K; it is a genuine equation certified for the original cap.

At v=0 the module and metric split by weight, and the original ball contains each scalar-root-of-unity orbit. Since D<2n, Fourier separation on this orbit shows that every weighted-homogeneous component of any annihilator also vanishes. This helps organize a supplied equation bank, but does not make its affine common zero set finite: weighted scalar orbits remain. For x nonzero, one can instead consider the weighted-projective invariants z_a=sigma_a(x)/x^a, with z_1=1. The acquisition theorem does not force this locus, or its z_3 projection, to be finite; Appendix A prices the corresponding test and complete branch. An arbitrary affine target also does not inherit this homogeneous orbit argument.

The earlier multiprime work separates determinant gain from complete readout. Common-generator Frobenius substitution may have super-quasipolynomial width even for a small written bank; separately priced binomial and power-sum procedures apply only to certified special loci. This note does not prove that the first canonical relation, or all relations acquired here, force such a locus. Finite lattice balls do not imply zero-dimensional algebraic common zero sets. The [field-valued PSD closure](FIELD_VALUED_PSD_FACE_CLOSURE.md) processes a written small bank, but does not itself supply more threshold-specific relations or an original integral point.

For bounded-degree identities, a finite determining set can suffice; no oracle for infinitely many points is needed. Precisely, if evaluation on a finite subset of a component is injective on the written polynomial space modulo that component's identities, vanishing on this finite set forces the component identities in that space. Explicit root grids in the prior two-atom example provide this property. A large cardinality alone does not prove such injectivity, and acquiring or certifying the needed determining set remains part of an algorithm.

There is an acquired finite determining set for the full written tap bank. Let k be the number of odd taps. From an ordinary Z-basis of I choose k columns b_1,...,b_k whose tap matrix (sigma_a b_j) has full K-rank; Artin independence and exact field elimination supply them. The actual ideal points sum_j c_j b_j with c_j in {0,...,D} determine every tap polynomial of physical degree at most D: after the invertible linear tap change, a polynomial vanishing on this tensor grid is zero by repeated univariate interpolation. The grid has (D+1)^k=exp(O(D log D)) points, polynomial word heights, and its evaluation matrix for the written N-column bank can retain N independent rows. This costs quasipolynomial time in the chosen D regime. These points are not guaranteed to lie in the short ball; finite determination by itself is not a short-word supplier.

Many low-slope vectors can all be multiples of one weighted equation, so their count alone does not force a finite weighted-projective locus. Prolonging by sigma_p inside the written bank only reaches taps of weight at most D; a direct full-tap bank for the whole cyclic orbit has n-scale rank. Particular equations may have smaller invariant orbit spans. Finiteness is only one sufficient readout condition: structured positive-dimensional power-sum loci also have known original-word readouts. A potential further step is a quantitative weighted-Hilbert-function or quotient-determinant classification of surviving components, together with priced finite or positive-dimensional template readout. No such uniform classification is established here.

The exact remaining obligation is a uniformly priced common-word extraction or additional equation-acquisition step for this input-derived thin bank, retaining at least one desired original word and charging all rejected branches. The proved progress is a growing-radius annihilator acquisition with polylogarithmic native rank, not global SVP or a complete original-ball algorithm. No homogeneous binary-content extension is inferred merely from this unary affine proof.

## Appendix A. Finite weighted-coordinate readout

This appendix was prepared with the as-of/results auditor; the finite-coordinate
projection refinement was proposed by the independent proof auditor. Its full
working proof passed all four saved-copy reviews before combination with the
main text. It is an exact test and conditional complete readout, not a uniform
point-acquisition theorem.

### A.1. Input and the origin restriction

Let n>=4 be a power of two, K=Q(zeta_(2n)), R=O_K, F=K^+, and
i=zeta_(2n)^(n/2), so K=F(i). Let 3<=D<2n and
A={a:1<=a<=D, a odd}; put l=|A|-1. The tap a acts by
sigma_a(zeta_(2n))=zeta_(2n)^a. Supply written K-polynomials
f_j((X_a)_(a in A)), with wt(X_a)=a and every monomial of weight at most D.
Their supports, coefficients, degrees and bit lengths are charged. Circuits
without a priced coefficient expansion are not an alternative input here.

Supply a fractional ideal I, totally positive alpha in F, and binary rational
B>=0. Write q(x)=Tr_(K/Q)(alpha*x*bar(x))/n. Assume that each f_j vanishes at
(sigma_a(x))_a for every x in I with q(x)<=B. This is the supplied relation
guarantee; this appendix does not acquire it. The shared odd-Witt construction
above acquires such a bank for its certified origin-centered cap.

We give an exact test for FINITENESS OF THE z_3-PROJECTION of the weighted
quotient locus. If that test passes, we recover the complete original nonzero
cap-B ball, even if the full quotient is positive-dimensional. If it fails,
the result is UNRESOLVED, not an empty-ball certificate. We also give the
stronger optional output of all K-points when the entire quotient is finite.
Every returned word is checked in the original ideal and metric. Zero is
tested separately; additional original congruences can filter the final list.

The origin-centered ball is stable under x -> zeta_(2n)^v*x. An arbitrary
affine target is not automatically stable. Thus the splitting below does not
apply to an arbitrary affine-target Witt bank without a separate vanishing
guarantee on all rotations. The scalar binomial processor, after a tag is
supplied, separately supports affine caps too.

### A.2. Weight splitting and the correct quotient

Group the written monomials by their exact weights:

    f_j = sum_(d=0)^D f_(j,d),
    f_j((sigma_a(zeta^v*x))_a)
        = sum_(d=0)^D zeta^(vd) f_(j,d)((sigma_a(x))_a).       (A1)

The weights 0,...,D are distinct modulo 2n. Fourier orthogonality on the
2n rotations proves that every f_(j,d) vanishes at every sought x.
Operationally we only group coefficients; no numerical Fourier computation
is needed. A nonzero constant component excludes the target. A component
consisting of one nonzero monomial excludes every nonzero target.

For x!=0 put z_1=1 and z_a=sigma_a(x)/x^a for a>1. Then

    f_(j,d)((sigma_a(x))_a)
        = x^d f_(j,d)(1,z_3,z_5,...).                        (A2)

Collect these equations after X_1=1, discarding zero polynomials, as
g_1,...,g_m. The weighted quotient chart is

    V = {z in (C^*)^l : g_1(z)=...=g_m(z)=0}.               (A3)

Every nonzero target yields a K-point of V. The full affine tap locus has a
weighted scalar orbit; its finiteness is not the condition needed here.
Neither a nonzero relation nor the Witt determinant bound forces V finite.
If one g_j is a nonzero constant, V is empty.

### A.3. One primitive field variable and exact finiteness tests

Fix h=zeta_(2n)+zeta_(2n)^(-1), of degree f=n/2, its defining polynomial P_h,
and a rational isolating interval (u_0,v_0) for the chosen real embedding.
Exact rational linear algebra writes each coefficient of g_j as a(h)+i*b(h),
with a,b in Q[T] of degree less than f. Set z_a=r_a+i*s_a and introduce only
ONE additional real variable T. The set S in R^k, k=2l+1, is defined by

    P_h(T)=0, u_0<T<v_0,
    Re(g_j((r_a+i*s_a)_a))=Im(g_j((r_a+i*s_a)_a))=0,
    r_a^2+s_a^2>0 for every a>1.                            (A4)

Coefficients a(h),b(h) have been replaced by a(T),b(T); clear rational
denominators in each equation. The interval selects one T, so S is
homeomorphic to V at the specified embedding. Nonreal z are not discarded.
Let s be the number of defining polynomials and d_0 their maximum degree,
enlarged to at least 2. We may take s=O(m+l+1) and d_0=O(n+D). Dense
realification uses at most (n+D+1)^{O(l+1)} coefficients. Conversion and
denominator clearing have height polynomial in the original written height,
with a multiplier of this structural size, not n real variables per tap.

Write p(U)=(r_3,s_3) for the two projection coordinates of U in R^k.
The following CLOSED sentence is equivalent to finiteness of p(S):

    forall U in R^k, exists epsilon in R, forall V' in R^k:
       epsilon>0 AND
       ((U in S AND V' in S AND ||p(U)-p(V')||^2<epsilon^2)
                                  IMPLIES p(U)=p(V')).       (A5)

It says precisely that every point of p(S) is isolated. A semialgebraic
projection is semialgebraic and has finitely many connected components;
hence discreteness is equivalent to finiteness here. Empty S passes.
To test finiteness of S itself, replace both occurrences of p by the identity
in (A5). Both sentences have three quantifier blocks of sizes k,1,k and no
free variables. All equalities of vectors are coordinatewise conjunctions.

Basu's Theorem 2.16 gives a bound (s*d_0)^{O(k^2)} for this fixed-block
elimination and bounds integer intermediate heights by the input height
times d_0^{O(k^2)}. Theorem 3.6 and its following component-sampling statement
provide a point per connected component with the same safe structural bound.
These are exact algorithms, not numerical root finding.
[Basu, Algorithms in Real Algebraic Geometry: A Survey, Theorems 2.16 and 3.6](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).

If (A5) fails, output INFINITE_PROJECTION / UNRESOLVED. This is not a negative
answer about the original ball. If it passes, sample every connected component
of S. A continuous map from a connected component to the finite set p(S) is
constant, so the projected samples list ALL of p(S), with possible duplicates.
This works when S itself is positive-dimensional. No compactness assumption
or guessed root-size box is required. If the optional whole-locus finiteness
test also passes, each component is a singleton and sampling lists all of S.

### A.4. Joint-sample field membership

A sample is represented by one real algebraic theta, its Thom encoding or
isolating data, and rational functions of theta for T and all r_a,s_a.
Select the irreducible factor containing the encoded root and work in the
real field E=Q(theta). Rational polynomial factorization and exact root
identification have degrees and heights bounded by Section A.3.

The sample coordinate T is an element of E satisfying P_h(T)=0 and the
chosen isolating interval. It embeds the intended F in E. In a rational
power basis of E compute 1,T,...,T^(f-1). Exact rational linear algebra tests

    r_3,s_3 in span_Q{1,T,...,T^(f-1)}.                     (A6)

This is exactly z_3 in K: for z in K=F(i), its real and imaginary parts lie
in F, and conversely. If (A6) fails, this projected value is not K-rational
and is discarded. Other sample coordinates need NOT lie in K. When z_3 is
constant on a component, a non-K sample elsewhere on that component cannot
hide the K-valued projected coordinate. Recover passing z_3 in the original
K basis and remove duplicates by exact equality.

If the whole locus is finite and all its K-points are desired, apply the
same test to EVERY r_a,s_a, reconstruct the tuples and verify (A3). This is
an optional stronger output, not a condition for the finite-projection
processor. It uses the one JOINT sample field for each point or component;
we never adjoin unrelated coordinate fields or combine different samples.
The polynomial basis-conversion and elimination costs stay within the
structural bound, with an absolute polynomial exponent on original height.

### A.5. Complete scalar readout of each projected value

For every retained z_3!=0 solve

    x^3 = b*sigma_3(x),  b=1/z_3.                          (A7)

The operator A_3=3 Id-sigma_3 is invertible on every rational permutation
module of the Galois group. Its inverse is
(1/3) sum_(j>=0)(sigma_3/3)^j and has infinity norm at most 1/2. This applies
both to prime-ideal valuation orbits and to archimedean logarithms.

The following dependency is an UNPUBLISHED workspace manuscript, not a
bundled published proof:

    research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md
    SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda

Its opening and "Recover the ideal and the positive Hermitian value" section
prove complete expected quantum polynomial-bit readout for invertible
group-ring binomials, including capped affine inputs and all failed trials.
Here is its fixed-exponent specialization, making the arithmetic requirements
explicit rather than substituting a finite-field polynomial of huge degree.

Choose M>=1 with M*I contained in R and a power of two U>=1 bounding every
|sigma(x)| in the supplied cap. A safe upper bound for
sqrt(nB/min_sigma sigma(alpha)) suffices. Both log M and log U have polynomial
written length. For x!=0 every nonnegative valuation of Mx is at most
V=ceil(n log_2(MU)). Factor the ideal of b and the primes dividing M using
verified quantum integer factorization and the explicit cyclotomic order.
On each prime orbit solve A_3*v=v(b). Reject nonintegral exponents or a
valuation of Mx outside [0,V] BEFORE raising ideals to those exponents.
All other prime orbits have valuation zero by invertibility. This gives the
only possible ideal J=(x), with polynomial written size.

Similarly recover the vector log|sigma(x)| from log|sigma(b)|. A genuine
capped solution lies between -n log M-(n-1)log U and log U. Use a fixed
1/2 guard outside this interval, rejecting trials certified farther out
before exponentiation; no exact log-boundary comparison is required.
Compute enough guard bits that
inverse cyclotomic Fourier reconstruction of M^2*x*bar(x) has coefficient
error less than 1/4, then round to a candidate h=x*bar(x) in M^(-2)R.
The required precision is polynomial in n, log M, log U and the input bits:
on the retained log interval the derivative of exp(2v) is bounded by a
constant times U^2, and the inverse transform averages n terms. Reject
unless h is real and totally positive and J*bar(J)=(h), exactly.

The prescribed-generator algorithm then decides whether J=(x_0) with
x_0*bar(x_0)=h and produces x_0 if it exists. This is the deterministic
polynomial-time operation of [Lenstra--Silverberg, Testing Isomorphism of
Lattices over CM-Orders, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2).
Its ideal/norm compatibility hypothesis is checked before use. Every other
possible x differs from x_0 by a root of unity. Enumerate the 2n elements
of mu_(2n) and check (A7) by exact fixed-degree field arithmetic.

Finally verify the ENTIRE supplied relation bank at the physical tuple
(sigma_a(x))_a, original ideal membership, q(x)<=B, nonzeroness, and any
requested congruence. No other coordinates of the arbitrary component sample
are imposed on x: only its z_3 value was used. If optional full K-tuples are
processed instead, one may also impose sigma_a(x)=z_a*x^a for every tap.
All sought original words survive. There are at most 2n candidates per z_3:
the ratio of two solutions of (A7) has zero valuation and zero archimedean
log vector by invertibility, and hence is a root of unity.

Verified complete prime factorizations and repetition of failed quantum
factoring trials give a zero-error expected-time readout. A bounded-time
truncation instead has a charged probability of failure. An unverified
partial factorization is never treated as a complete list. Every false tag,
out-of-range log or valuation, failed generator test, and rejected word
obeys the same written-bit bounds.

### A.6. Cost and precise unresolved cases

Let beta be the original total written bit length, including the supplied
bank, ideal, metric, cap and field representation. A safe total bound is

    (s*(n+D+1))^{O((l+1)^2)} * poly(beta),                  (A8)

in zero-error expected quantum bit time. It charges coefficient expansion,
quantifier elimination, all component samples, joint-field membership, all
scalar binomial branches and original tests. The polynomial exponent on beta
is absolute. Sample degrees, heights, list sizes and all unsuccessful trials
fit the same structural factor. Numerical B enters scalar readout only
through its binary length and the polynomial-size denominator/house bounds.

For D=O((log log(3n))^2), l=O(D), and a quasipolynomial written bank, (A8) is
quasipolynomial in n and polynomial in original written height. No circuit
size is substituted for an unacquired expanded coefficient bank. The shared
weighted bank separately has priced native rank exp(O(sqrt(D))); its
acquisition and quantum error contract are not proved by this appendix.

The finite-projection branch can succeed while V has positive dimension:
for example z_3=1 with a free nonzero z_5 already has one readable tag.
If p(V) is empty, there are no nonzero targets. If p(V) is finite and
nonempty, the original filters return the complete nonzero ball, possibly
empty. If p(V) is infinite, the operation returns UNRESOLVED. It does not
exclude a separate priced parametrization or another readout.

The unpublished binomial prior already gives the even-sum first-shell
control: low weighted-degree equations can contain a positive-dimensional
two-atom image. Thus one cannot assume uniform finiteness of the weighted
quotient from whole-ball annihilation. This appendix does not claim that
the weaker finite-projection test always passes either. A global composition
still needs coverage by this test, another priced positive-dimensional
template, or a separately proved exclusion/normalization. An arbitrary
affine bank also needs the rotation hypothesis before weight splitting.

Final-source review record: all four full combined-copy reviews through (13)
and (A8), main Sections 1--6 and Appendix A: PASS; factual status frozen. All four reviewers passed both
working proofs. Canfield, Connes--Consani, Basu, Lenstra--Silverberg and the
rank-explicit upstream definitions were opened/read; the disclosed binomial
manuscript identity was independently checked. No mathematical execution or
Git changes were performed in preparing this source.
