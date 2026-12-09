# A second Frobenius carry in the fixed interpolation box

Analytical source, 8 December 2026. No mathematical program, experiment,
verifier, build, import or replay is run. Author, root, proof auditor and
as-of/results full final saved-copy reviews through (12), Sections 1-7: PASS.
Source frozen after all four final reviews, including this provenance revision.
No mathematical body, previously frozen prior or publication checkout is changed.

Provenance: this result depends on the two unpublished workspace manuscripts
identified in Sections 1 and 6. Their reviewed copies are identified by exact
workspace-relative paths and SHA256 hashes. Those manuscripts are not bundled
in this publication; their dependency proofs are not reproduced here in full.

The existing phase interpolation algorithm uses first Frobenius differences
at 3. A second difference gives extra local index while retaining the SAME
monomial box, coefficient metric, evaluation pole ideal and residue decoder.
The resulting complete phase range is

    1 < T < sqrt(2) * 3^(1099/5832).                         (1)

Here T is fixed and rational. For a written fractional ideal U in a dyadic
cyclotomic field K of degree n, all theta with theta*bar(theta)=1 and
H_U(theta)=sum_P |v_P(theta)-v_P(U)| log Norm(P) <= n log T are listed in
zero-error expected quantum time 2^{O_T(log^2(2n))} poly(original bits),
with an absolute original-bit exponent. This improves the acquired phase
list. Section 7 separately proves a homogeneous extension: the complete
nonzero ball of any rank-two marked module through (12/5)s_1 is acquired
in bounded-error quantum quasipolynomial time, with s_1 its least squared
normalized determinant. Neither statement settles unrestricted SVP.

## 1. Inherited interpolation data

The inherited source is Alexander Kolpakov, *Two Frobenius primes for listing
phases at an arbitrary ideal center*, an unpublished workspace manuscript:
`research-audits/dyadic-single-row/FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md`.
The copy used in the four full reviews has SHA256
`b0a24b65ab54b026a5d5ca20261a2ed4d3b9107decaac3cf30a6f59f6011b844`.
We use its fixed-chain construction and complete residue readout.
We retain its valuation rounding, recursive line refresh, canonical
filtration and terminal prescribed-generator calls.

At a recursive line zE, E=Q(zeta_(2d)), write theta=z b. In degree d>=8 let
tau(zeta)=-zeta, sigma(zeta)=zeta^3, and use the acquired rounded ideal C_0.
Set A=C_0/tau(C_0), a=b/tau(b), D=den((a)/A), and
h=a*bar(a)=tau(z*bar(z))/(z*bar(z)). The inherited bounds are Norm(A)=1,
Norm(D)<=T^d, and Norm(h)=1. The ideals A,D and a are units at primes
over 2 and 3. Two acquired dyadic trials r in A cover every true a, with
a-r in 2 A D^{-1}. The conjugate variables are X_u=sigma^u(a).

At each prime over 3, sigma is residue Frobenius and tau fixes the prime.
Thus sigma(a)=a^3 modulo 3 locally. Since 3 is unramified, divisibility
at every prime above 3 is precisely local divisibility by 3.

Fix a chain length s>=3, and a box 0<=j_u<=k for 0<=u<s. Put N=(k+1)^s.
If d/2<s, use the inherited fixed-degree terminal search instead.
Away from 3 the coefficient module is the shifted tensor module

    M_0 = direct_sum_j product_u (2 sigma^u(A))^{-j_u}
                            product_u (X_u-sigma^u(r))^{j_u}.

For f=sum_j f_j X^j use squared norm
av_E(N sum_j f_j bar(f_j) product_u (sigma^u h)^{j_u}). At the actual
chain, Cauchy--Schwarz makes evaluation a contraction. The intended
evaluation ideal is

    J_D=product_u (sigma^u D)^{-k}.                       (2)

The following construction changes only the local coefficient module at 3.

## 2. First and second integral differences

Write

    F_u=(X_u^3-X_(u+1))/3,
    G_u=(F_u^3-F_(u+1))/3
       =(X_u^9-3X_u^6X_(u+1)+3X_u^3X_(u+1)^2
          -10X_(u+1)^3+9X_(u+2))/81.                    (3)

F_u is used for u<=s-2 and G_u for u<=s-3. At an actual chain F_u is
integral at every prime over 3. Its sigma-conjugate is F_(u+1).
Applying the same residue Frobenius congruence to F_u proves that G_u
is integral there too. This uses the same common a throughout.

The leading term of F_u is X_u^3/3; that of G_u is X_u^9/3^4, for the
lexicographic order X_0>X_1>...>X_(s-1). The coordinate degree bounds
for G_u at sites u,u+1,u+2 are respectively 9,3,1.

For each box index j define the first-carry allocation

    h_u=min(floor(j_u/3), k-j_(u+1))  (u<=s-2),
    h_(s-1)=0.

Now set

    g_u=min(floor(h_u/3), k-j_(u+2)-h_(u+1)) (u<=s-3),
    g_(s-2)=g_(s-1)=0.                                  (4)

Both arguments in (4) are nonnegative: h_(u+1)<=k-j_(u+2).
Use the N local basis elements

    B_j=product_(u<s) X_u^(j_u-3h_u)
        product_(u<s-1) F_u^(h_u-3g_u)
        product_(u<s-2) G_u^g_u.

All displayed exponents are nonnegative. At site u the maximum degree is

    j_u+h_(u-1)+g_(u-2) <= k,                            (5)

with missing subscripts zero. For u>=2 this is exactly the second capacity
constraint in (4); at the first two sites it is the first-carry inequality.
Thus every B_j stays inside the original box.

Its leading term is 3^{-e_j} X^j, where e_j=sum_u h_u+sum_u g_u.
Replacing three first differences by a second difference retains leading
degree nine and increases the denominator exponent by one. Every other
monomial is lexicographically lower. Moreover 3^{e_j} B_j has integral
coefficients and leading coefficient one. Induction in lexicographic order
shows that the span of the B_j contains the ordinary monomial module.
No inclusion of the OLD first-carry module in the new one is asserted.
Both contain the monomial module; their determinant comparison suffices.

Locally at 3, M_0 is precisely that monomial module, since its ideals are
units and its translation data are integral there. The new local module lies in
3^{-O(sk)} M_0. Ordinary HNF in this finite 3-power quotient glues it to
M_0 away from 3, acquiring an exact global module M_2. All indices are
retained. Evaluations are integral at 3 by (3), and elsewhere remain in
(2) by the unchanged box and M_0. Hence every evaluation lies in J_D.

## 3. Exact mean carry gain and the determinant

Let E_k=sum_j e_j. The triangular local change has index 3^{d E_k}.
The squared normalized determinant, namely the Gram determinant to the
power 1/(dN), is therefore exactly

    Delta(M_2)=N 2^{-sk} 3^{-2E_k/N}.                    (6)

Translations have determinant one; the conjugate ideal norms and metric
weights have geometric mean one. This is the same normalization as in
the first-carry source. Each first edge contributes mean
(4/27)k+O(1).

Here is the exact mean of the new contribution. For independent uniform
x,y,z in [0,1], rescaling j_u,j_(u+1),j_(u+2) by k in (4) gives

    g/k -> min(x/9, (1-y)/3, (1-z-y/3)_+).

Put a=min(x/9,(1-y)/3), L=1-y/3. Since 0<=a<=1/9<L,
integration in z gives aL-a^2/2. For 0<=y<=2/3, a=x/9,
so its x-means are 1/18 and 1/243 respectively. Consequently

    integral_(0 to 2/3) [L/18-1/486] dy = 23/729.

For 2/3<=y<=1, put v=1-y. The two x-means are
v/3-v^2/2 and v^2/9-2v^3/9. The remaining integral is

    integral_(0 to 1/3) [2v/9-5v^2/18-v^3/18] dv = 17/1944.

Thus the total is

    23/729+17/1944 = 235/5832.                           (7)

The functions are bounded and piecewise Lipschitz. The uniform grid
Riemann-sum error is O(1/k); the nested floors also change g by O(1).
After restoring scale k, each second edge has mean
(235/5832)k+O(1). These statements include endpoint grid weights.
The same two- and three-coordinate marginals apply to every edge, without
requiring independence between overlapping edges. Hence

    E_k/N = [(s-1)4/27+(s-2)235/5832] k + O(s).          (8)

For a fixed s the error is uniform as k grows. The corresponding exponents,
as the chosen FIXED chain lengths increase, tend to

    4/27+235/5832 = 1099/5832.

More precisely, for every fixed rational T in (1), choose fixed s>=3 and
then fixed k so that

    N 2^{-sk} 3^{-2E_k/N} < T^{-2sk}.                   (9)

Existence follows from (8). The constants can be selected by finite
enumeration of s,k and the explicitly given integer sums, clearing
denominators and powers in (9) to compare integers. This describes the
algorithm; no such enumeration or numerical verifier is run here.

## 4. Acquired equations and complete readout

Compute the first canonical filtration term of M_2. Its squared normalized
determinant is at most (6). If evaluation on this semistable term is
nonzero, its image is a full-rank subideal of J_D. Since Norm(D)<=T^d,
the image has squared normalized determinant at least T^{-2sk}.
Evaluation is a contraction, and semistability bounds this image's
determinant above by that of the term, exactly as in the inherited proof.
This contradicts (9). Thus the entire acquired term vanishes at every
admissible chain covered by the current center and dyadic residue.
Take any nonzero polynomial f in it. The coefficient-module field rank N
depends only on T.

The SAME residue decoder now applies. The inherited least-prime search
finds p!=3, p>k and p congruent to 3 modulo 2d, with numerical size
polynomial in d at fixed T. Its size is also chosen above the inherited
rank-two interpolation threshold p>T^4. At any prime P above p,
sigma is Frobenius, its order is d/2, and tau fixes P. Thus a,A,D
are units there. Normalize f by a coefficient of least P-valuation and
reduce to a nonzero polynomial over the residue field. Substitution

    X_u=X^(p^u)

is injective on the monomials in the box because every j_u<p. The
result is nonzero of degree at most k sum_(u<s) p^u, polynomial in d
for our fixed s,k. Verified finite-field factorization lists its roots
without enumerating the exponentially large residue field.

For each root, combine its P-residue with the dyadic residue by CRT.
The inherited rank-two polynomial module then acquires either a rejection
or the unique field quotient a for this residue. Check a*bar(a)=h and
a*tau(a)=1, and solve b=a*tau(b) by exact linear algebra. This gives
the recursive line over E^tau. All trial residues, malformed roots and
failed equality or line tests are charged. The common-word constraints
are retained; independent approximate outputs in the s lanes are not used.

## 5. Full-list and written-cost accounting

Each node has at most n/d rounded centers, two dyadic residue choices and
polynomially many roots from the fixed-chain substitution. The degree
halves at every successful line descent, giving O(log n) levels and
2^{O_T(log^2(2n))} total nodes. For bounded d<2s, use the same terminal
method as the source: enumerate the bounded-norm numerator and denominator
ideals around the rounded center, use the prescribed absolute-square
generator algorithm and all root-of-unity phases, then test the ORIGINAL
norm-one and height constraints. Since d and T are fixed here, this is
polynomial in the written input length. Deduplicate the final list.

The new limit is less than 2: 1099/5832<1/4 and sqrt(2)*3^(1/4)<2.
Consequently the source's B_0=(2t)^n denominator bound still applies,
where t is an integer clearing U. Refresh every recursive line from its
original-coordinate saturation, rejecting covolumes above B_0^d.
This keeps original input heights polynomial on every false as well as
true branch. Local coefficient denominators are 3^{O(sk)}; their exponents,
the number of monomials and the chain length depend only on T. Exact HNF,
metric formation, local normalization, filtration outputs and CRT therefore
retain the inherited fixed exponent on the original input bit length.

Together with the source's verified quantum factoring and canonical
filtration calls, this proves the complete-list cost stated after (1).
The second-carry construction changes no recursion, promise, root filter
or approximate-output rule. Its gain is the strict evaluation-determinant
inequality for an explicitly acquired coefficient module.

## 6. Prior credit and scope

Frobenius divisibility and its iteration are classical. The fixed-chain
interpolation, first canonical-term vanishing, separate reading prime and
complete recursive phase list are the cited source's constructions.
The refinement here is the explicit capacity allocation (4), integral
triangular module in the same box, and its mean gain (7).

A targeted search of the root Markdown notes and audit Markdown notes found
no prior second-carry interpolation with this capacity rule or constant.
This is not a claim to novelty of arithmetic derivatives themselves.
The unrelated inert finite-field moment notes use Frobenius to reconstruct
consecutive moments, not this local coefficient enlargement.

The later source is Alexander Kolpakov, *Frobenius interpolation for shortest
words in unary and binary modules*, an unpublished workspace manuscript:
`research-audits/dyadic-single-row/FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md`.
The copy used in the four full reviews has SHA256
`e8082a8b0801f727b6e9e25a6c6991b4b04acf0114569d58b5819a31f1c3b076`.
This dependency already combines stronger physical-ball consequences than the early source's
displayed C<2 corollary. The homogeneous extension below is proved separately
and uses the existing unary 5/2 theorem; it is not inferred from the affine
determinant alone. No strict separation from other acquired portfolios is
asserted merely from the larger numerical binary cap.

## 7. Homogeneous extension and the binary cap 12/5

Put R=O_K and n=[K:Q]. Let P be any projective rank-two R-module with
positive invariant metric. All physical norms here are squared.
Write g(P)=covol(P)^{2/(2n)}, as in the physical/projective prior. Use the
tensor of the algebraic-dual degree-k binary forms on
P,sigma(P),...,sigma^(s-1)(P), with the complex Bombieri metric.
At primes over 3 choose a local basis of P and its successive sigma-twists.
For the j-th pair use coordinates X_j,Y_j. Define

    Q1_u=(X_u^3Y_(u+1)-Y_u^3X_(u+1))/3,
    Q2_u=Y_u^9Y_(u+1)^3Y_(u+2) G_u(X/Y).

Thus Q2 has multidegree (9,3,1) and numerator

    X_u^9Y_(u+1)^3Y_(u+2)
    -3X_u^6Y_u^3X_(u+1)Y_(u+1)^2Y_(u+2)
    +3X_u^3Y_u^6X_(u+1)^2Y_(u+1)Y_(u+2)
    -10Y_u^9X_(u+1)^3Y_(u+2)
    +9Y_u^9Y_(u+1)^3X_(u+2),

divided by 81. Its leading monomial is
X_u^9Y_(u+1)^3Y_(u+2)/81. To check integral evaluation, first normalize
the word by a local generator of its content ideal, using that generator's
successive sigma-twists. The resulting coordinates are primitive and are
successive conjugates. At a prime over 3, if Y_u is a unit, all these Y's
are units and the ratios X/Y satisfy the affine Frobenius argument of
Section 2. If Y_u is not a unit, all its conjugates are divisible by 3,
since sigma fixes this prime and 3 is unramified. The five numerator terms
have respectively 4,6,8,10,12 Y-factors. They are all divisible by 3^4.
This proves integral primitive evaluation in both charts.

For the same allocations h_u,g_u from (4), replace the indexed homogeneous
monomial product X_u^{j_u}Y_u^{k-j_u} by

    product_(u<s) X_u^(j_u-3h_u)
                   Y_u^(k-j_u-h_(u-1)-g_(u-2))
    * product_(u<s-1) Q1_u^(h_u-3g_u)
    * product_(u<s-2) Q2_u^g_u.                         (10)

All residual exponents are nonnegative by (5). Every site has total degree
k. The leading monomial is the indexed one divided by 3^{e_j}; every other
monomial is lower in the lexicographic order on X-exponents. Integral
numerators, triangular containment and HNF gluing therefore give the SAME
index 3^{n E_k}. Again no containment of the old first-carry module is used.

For a word w with content ideal a=P^vee(w), homogeneity restores the exact
evaluation ideal product_u(sigma^u a)^k. This includes nonprimitive content
and nonfree P. No global basis or principal generator of P is required.
The local normalization and all actual module indices are retained.

Put J_k=(product_(i=0)^k binom(k,i))^{1/(k+1)}. In unitary coordinates,
the Bombieri monomial norm is 1/binom(k,i). Thus the squared determinant
scale of one form factor is g(P)^{-k}/J_k. Applying the same canonical
evaluation lemma with the full content ideal shows that every saturated
line S of scale g(S)<=c g(P) is annihilated if

    (c^k/J_k)^s 3^{-2E_k/N}<1.                         (11)

The binomial entropy integral gives J_k^{1/k}->sqrt(e). Combining this
with (8), a fixed sufficiently large k exists whenever

    c < sqrt(e) G_s,
    G_s=3^{2[(s-1)4/27+(s-2)235/5832]/s}.

Take s=64. Then G_s=3^{34501/93312}>3/2. One exact comparison is
2^46=70368744177664>68630377364883=3^29, together with
29*93312-46*58811=742>0. These give
log_3(2)>29/46>58811/93312=1-34501/93312.
Since e>8/3 and (12/5)^2=144/25<6,

    (12/5)^2 < 6 < e G_s^2.                            (12)

Choose a fixed k satisfying (11) for c=12/5, using the exact integer
sum E_k and integer powers after clearing denominators. This selection
is finite and constructive by the strict limit, without a numerical
experiment in this audit.

For completeness, the original complex-line readout remains unchanged.
Take a reading prime ell>max(k,c^2) with Frobenius sigma. Reduce a nonzero
joint form in coherent local coordinates and substitute
(X_j,Y_j)=(X^(ell^j),Y^(ell^j)). Distinct base-ell monomial exponents
make the resulting homogeneous polynomial nonzero. Its degree is at most
k sum_(j<s) ell^j. Factor it and include the point at infinity. For each
projective residue v at a prime P_ell above ell, acquire the actual
preimage P_v in P. Its index is ell^{n/2}, so g(P_v)=sqrt(ell)g(P).
The full matching saturated line survives and has scale below g(P_v).
Exterior volume makes it the unique destabilizing line when present.
Canonical filtration acquires it; intersect with the ORIGINAL P and test
the original line cutoff. All false residues and failed filtrations are
charged. Small field degrees use the existing fixed-dimensional branch.

Now let L have ring rank two and let s_1 be its least squared normalized
determinant over nonzero ordinary sublattices, computed by the canonical
filtration. If q(w)<=B<=(12/5)s_1 and w!=0, its saturated K-line S obeys

    s_1 <= g(S) <= q(w) <= B <= (12/5)g(L).

The new line list therefore contains S. On every listed line use the
EXISTING unary complete-ball algorithm through (5/2)g(S), with its
restricted original metric. The required cap B is smaller than this,
since B<=(12/5)s_1<=(12/5)g(S). Retain exactly the words in L through B
and deduplicate. Thus every word and tie through (12/5)s_1 is acquired.

All s,k and form ranks are constants. Finite-field polynomial degrees
are polynomial in n, including the test at infinity. Exact local bases,
form Grams, HNF preimages and original intersections retain polynomial
bit height; the inherited reduced-basis refresh charges failed branches
as well. The existing unary calls and any needed amplification give total
bounded-error quantum cost 2^{O(log^2(2n))} poly(original bits), with an
absolute original-bit exponent. This replaces the prior's displayed
uniform binary cap 9/4 by 12/5. It does not bound mu(L)/s_1 on all inputs.

Review record: author, root, proof auditor and as-of/results full working-copy
and full final saved-copy reviews through (12), Sections 1-7: PASS.
No remaining corrections; final source frozen, including the provenance revision.
All mathematics here is analytic and source-based; no mathematical execution
or replay was performed.
