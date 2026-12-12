# Sparse orbit subsets: exact divisors and finite-dimensional readout

This is a constructive composition of exact subset arithmetic, compact
kernel tests and a checked hypergraph cover. It gives an affordable
terminal exact solver when the acquired edges force sparse orbit
coordinates. It does not prove that such edges or a suitable covector
frame exist on every input. No arithmetic experiment is run.

Use the [all-block orbit theorem](EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md):
E/F has dyadic degree h, F contains Q(i), the source L has E-rank r,
and ell_j=Tr_(E/F)(beta*zeta^j x), 0<=j<h. Put
A=ell_0(L), m=[F^+:Q] and a=beta H_E^(-T)bar(beta)^T.

## Every subset has its exact value ideal

For any nonempty subset S of {0,...,h-1}, let

    p_S(x)=product_(j in S) ell_j(x),  s=|S|.

Then on the ACTUAL fractional, possibly nonfree source,

    <p_S(L)>_(O_F)=A^s.                           (1)

The inclusion into A^s is immediate. At every prime, the simultaneous
attainer from the complete-orbit theorem gives minimum valuation to
ALL h trace coordinates at once. It therefore attains the minimum
for every subset. Local approximation and source CRT give (1)
globally. This holds for all permitted h, not only h below conductor(F).
Thus one acquired image ideal A prices every subset's exact divisor;
no new interpolation, prime factorization or primitive-ray guess is
needed per edge. Ideal powers may remain factored, with output bits
charged if they are expanded.

## Compact tests and an exact subgroup formula

For the local F-metric h_F=Tr(h_E)/h, the covector Gram is

    eta_jk=h*Tr_(E/F)(a*zeta^(j-k)).

The Fock squared norm of p_S is permanent(eta[S,S])/s!. Its global
strict test is

    B^(s*m)*Norm_(F^+/Q)(permanent(eta[S,S])/s!)
                      /Norm_(F/Q)(A)^s < 1.       (2)

Each such verified test certifies p_S=0 on every through-cap word.
For s polylogarithmic, a permanent costs O(s*2^s) field operations;
the whole h-by-h Gram can be acquired once. Same-variable contractions
and other verified bounds may supply additional edges, with their
degree, bit and precision costs separately charged. No exact sharp
formula for an arbitrary subset is being assumed.

There IS a sharp formula for a cyclic subgroup or its coset. Let
h=d*s and S={b,b+d,...,b+(s-1)d} modulo h. At a local F-place, number
the h extensions as sigma_j(zeta)=zeta_0*xi^j. Put

    A_c=sum_(j congruent c mod s) sigma_j(a),  0<=c<s.

Then the exact local sharp squared coefficient is

    (h*max_c A_c)^s.                              (3)

To prove this, whiten all original embedding blocks. The s Fourier
rows see grouped linear functionals L_c, with squared dual lengths
h*A_c on mutually orthogonal groups. Parseval gives
sum_(j in S)|ell_j|^2<=s*h*max_c A_c*h_F. AM--GM gives (3).
Concentrating on one maximizing group in its joint Hermitian-dual
direction makes every Fourier output modulus equal and attains the
bound. The coset shift contributes unit phases and does not change it.

Every A_c and every selected maximum is represented in the original
E^+. Their product over F^+ places remains there, so the same exact
sign algorithm decides this subgroup gate with polynomial written-bit
cost and no margin premise. This does not assign (3) to other subsets.

## Hypergraph coverage is an exact support certificate

Make a hypergraph on the h orbit coordinates, with an edge S for
each certified p_S=0. The nonzero coordinate support of every
through-cap word is an INDEPENDENT set of this hypergraph.

For 0<=t<h, verify that every (t+1)-subset contains at least one passed
edge. This is exactly the assertion that the hypergraph independence
number is at most t. Check it by enumerating at most h^(t+1) subsets
and exact edge containment. It does not require every degree-(t+1)
edge to pass separately. All edges used have size at most t+1.

The support bound gives a cover by at most binomial(h,t) inverse
images of coordinate t-spaces. Pad smaller supports with extra
positions. Since the full h trace covectors are independent, each
inverse image has F-rank

    (r-1)*h+t.                                   (4)

Acquire each full intersection with the original lattice by rational
kernels and integer saturation. J cyclically permutes supports, so
equivalent children can be quotiented after checking their integral
isometries. Supports can have stabilizers: there is no unconditional
division of binomial(h,t) by h.

For a fixed beta, all subsets up to size t+1 can be tested by (2) in
h^O(t)*2^O(t) field work, polynomial in written bit sizes. This prices
a finite edge portfolio and its cover test, without promising that
the portfolio covers every (t+1)-set.

At the largest block F=Q(i), the separate
[exact small-edge gate](EXACT_SMALL_ORBIT_EDGE_GATE.md) decides the
SHARP test for every such subset in s^O(s) bit-polynomial work,
including equality and without a margin. Thus the entire finite
sharp-edge portfolio is also priced there; it is not limited to (2).

## A terminal small-dimensional solver at the largest block

Choose F=Q(i), h=n/2. Acquire r E-linearly independent covectors
beta_1,...,beta_r and certify support <=t for EACH orbit-coordinate
hypergraph. Independence is an exact E-linear rank test. Their map

    x -> (Tr_(E/F)(beta_b*zeta^j x))_(b,j)

is an F-isomorphism E^r -> F^(rh): the E-covector frame and each
trace block are invertible. The product of support covers therefore
has at most binomial(h,t)^r children, each of F-rank at most r*t and
ordinary dimension at most d=2*r*t. If t=0 this excludes every
nonzero through-cap word immediately. No growing-rank recursive
solver is assumed.

For each nonzero child use exact delta=3/4 LLL, retaining its original
Gram and integer inclusion. If B_i are squared Gram--Schmidt lengths,
size reduction and Lovasz give B_i>=2^(-(i-1))*B_1. A shortest vector
has squared length at most the first reduced basis length B_1.
Backward enumeration inside that radius offers at most

    2*sqrt(B_1/B_i)+1 <= 2^O(i)

integer choices at level i, regardless of the rational center. The
product is 2^O(d^2). Exact arithmetic and LLL bit costs are polynomial
in child/input height and d. For a cap question use radius min(B,B_1),
excluding zero.

This elementary bound is also stated in
[Peikert's Lecture 6, page 2](https://web.eecs.umich.edu/~cpeikert/lic15/lec06.pdf).
The source was opened for this derivation; no faster solver or oracle
is required.

All children are acquired directly from the original source and
written covectors by exact rational kernels and integer HNF/Smith
arithmetic. There is no iterative field-chart height growth. For
fixed r, t=polylog(n), and covectors of quasipolynomial structural
size with polynomial original-height dependence, complete edge
tests, cover checks, child acquisition and exact solving cost

    n^O(r*t+1) * 2^O((r*t)^2) * poly(original bits,
                                    written coefficient bits).

The written covectors must themselves have that size bound; an
unspecified source of huge coefficients is not free. Incomplete edge
tests do not count as passed edges.

## A concrete sufficient conditioning test

At F=Q(i), let gamma generate A and keep h=n/2. All orbit coordinates
y_j=ell_j(x)/gamma are Gaussian integers. Parseval gives

    sum_j |y_j|^2 <= K_beta,
    K_beta=B*h^2*max_sigma sigma(a)/|gamma|^2      (5)

for through-cap x. Therefore K_beta<t+1 directly certifies support
at most t: each nonzero Gaussian coordinate contributes at least one.
Equivalently, AM--GM gives strict certificates for every subset of
size t+1, without enumerating its permanent. The condition is decided
by exact original-field comparisons. For the full orbit, its sharp
score is (K_beta/h)^h, so a passed full-orbit ray gives only K_beta<h,
not a polylogarithmic support bound.

This is a sufficient, explicitly quantified conditioning test. It is
not necessary for a hypergraph cover: few coordinates can be large,
and subset-specific geometric bounds can rule out their simultaneous
presence even when (5) is large. It is also not a theorem that a
good multiplicative coordinate embedding can always be acquired;
the existing Fourier/embedding routes must retain their own hypotheses.

## The precise remaining acquisition obligation

The preceding conclusion is a proved certificate processor. A uniform
SVP algorithm must still ACQUIRE an E-independent frame whose passed
edge hypergraphs have independence number at most polylog(n), or
supply another fully priced outcome when they do not. No such uniform
selector or probability lower bound is proved here.

The [frame audit](ORBIT_FRAME_RANK_AND_SELECTION_AUDIT.md) explains
why full span of individual passing covectors is insufficient, and
gives a small example where mixed pair products repair that gap.
This statement retains sparse tensor subsets instead of requiring
an expanded ambient tensor basis.

The peer derived (1)--(5) and the terminal solver composition; the
parent independently derived the subset arithmetic, subgroup formula
and terminal dimensions. Parent and independent auditor completed
full-text reviews; see the
[combined audit](SPARSE_ORBIT_READOUT_INDEPENDENT_AUDIT.md).
No candidate, historical producer, checker, verifier or frozen artifact
was run or changed.
