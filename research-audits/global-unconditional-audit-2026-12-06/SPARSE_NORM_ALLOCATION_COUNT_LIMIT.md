# A constant norm can have many ideal allocations

No mathematical program, source call, experiment, verifier or build was
executed. This counts ALL allocations; it gives no lower bound against
compressed testing, selecting one success, or exact SVP. The positive
variant below has an explicitly known word. The author/proof auditor,
root, Socratic peer and as-of auditor completed full saved-text review
and returned PASS, including the positive projective variant and the
distinct maximal extensions.

## 1. One polynomial-size split prime

Let n grow through powers of two, K=Q(zeta_(2n)), R=O_K. The existing
[canonical graph construction](CANONICAL_ORDER_LINE_SHORTNESS_LIMIT.md#1-parameters-and-a-polynomial-size-prime-supply)
records the effective Xylouris/Linnik bound for the least prime
p congruent to1 modulo2n:

    2n+1<=p<=C(2n)^5.18.

Thus log_2 p=Theta(log n). This uses ONE prime, not a prime-density
hypothesis. Its n degree-one R-primes form n/2 conjugate pairs. Put

    m=floor[n/(4096 log_2 p)]

and select any m pairs. For sufficiently large n, m=Theta(n/log n)
and 1<=m<n/2. Let P be the product of their2m primes. Then bar P=P
and N(P)=p^(2m). No probabilistic shortness property is needed. The
prime search, residue sites, CRT and ideal presentations have polynomial
written size and polynomial numerical-n acquisition cost, as already
priced in that source.

## 2. The original free graph and its actual canonical order

CRT at prime squares gives b in R equal to1 at one prime in each pair
and -1 at its conjugate. Thus b^2=1 and b bar b=-1 modulo P^2. Define

    L={(x,y) in P^(-1) x P^(-1):y-bx in P},
    H((x,y),(x',y'))=x bar x'+y bar y'.

The map (x,a)->(x,bx+a) identifies L with P^(-1) directsum P.
Its Steinitz determinant is R, hence L is free without principalizing P.
The congruence gives integrality, and covolume one gives unimodularity.
For the diagonal algebra E=K x K with componentwise dagger, the actual
multiplier and invertible module are

    O={(a,c) in R^2:c-a in P^2},  I=L,  beta=(1,1).

At a selected prime with P=(pi), O has basis (1,1),(0,pi^2), and I
has O-generator (pi^(-1),b pi^(-1)). With theta=(-1,1), the saved graph
calculation gives

    Dfr=Diff(O/R)=theta P^2O,
    disc_R(O)=P^4,  D=N_R disc_R(O)=p^(8m).              (1)

Consequently

    log_2 D<=n/512,
    D^324<=2^((81/128)n)<2^n.                           (2)

[Section 5 of the cited note](CANONICAL_ORDER_LINE_SHORTNESS_LIMIT.md#5-the-endpoint-plane-is-the-actual-first-canonical-piece)
proves that the actual first canonical invariant-square piece is the
endpoint plane in this range. Here its
squared slope N(P)^(2/n)<=2^(1/1024) satisfies the saved separation.
That proof uses only the congruences and index, not the probabilistic
shortness property. Thus O really is acquired by the canonical branch.

## 3. One constant value, at least2^m allocations

The value gamma=(3,3) is dagger-fixed, strictly positive, has trace6
and norm u=9. The integral order is contained in its trace-dual, so
gamma lies in Dfr^(-1). It belongs to the complete positive value menu;
its scalar norm has no nonconstant Fourier lag.

For every selected base prime q define

    D_q=Dfr+q^4O.                                      (3)

At q, pi^4O is contained in theta pi^2O because
pi^4/(theta pi^2)=theta pi^2 belongs to O. Thus (D_q)_q=Dfr_q.
Elsewhere q^4 is a unit and (D_q)_r=O_r. Therefore D_q is integral
invertible, locally O or the principal invertible different, and

    Dfr=product_(q|P) D_q,  D_q^dagger=D_(bar q).         (4)

Select one prime from each pair and multiply its D_q; call the product
H_0. Put rho=1+sqrt(-2) in K and J=rho H_0. Since rho bar rho=3,

    J integral invertible,  JJ^dagger=3Dfr=(gamma)Dfr.   (5)

The2^m choices are distinct, by their localizations Dfr_q versus O_q.
They give exp(Omega(n/log n)) valid allocations for ONE constant norm,
which is not a quasipolynomial count. Formula(3) constructs the ideals
explicitly without enumerating unspecified conductor residues.

## 4. The canonical free graph is an easy negative query

The [quadratic norm-tensor NO test](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
applies: L is free, its determinant
orientation succeeds, p>3 is an odd actual-discriminant prime, and(2)
is stronger than the exclusion gate. Hence there is NO profile-six word.
The earlier coupled graph denominator test gives the same conclusion.
For every J in(5), selfduality gives (IJ)(IJ)^dagger=3O. Each prescribed
generator test is legitimate but rejects a generator z with zz^dagger=3:
it would belong to IJ subset I and give the forbidden original profile6.
These many tests are unnecessary; the acquired NO test rejects directly.

## 5. A positive projective variant with a planted word

Fix one allocation J_0=rho H_0 from(5), and change the actual ideal and
metric to

    I_+=J_0^(-1),  beta_+=3,
    H_+(x,y)=Tr_(E/K)(3xy^dagger).

Then

    beta_+ I_+ I_+^dagger
      =3(J_0J_0^dagger)^(-1)=Dfr^(-1).                  (6)

This gives an integral unimodular projective binary R-lattice. Its
actual multiplier is still O, since I_+ is invertible over O. As J_0
is integral, 1 belongs to I_+ and has profile6, value gamma=(3,3),
and cofactor J_0. The same2^m allocations therefore occur on a positive
query with the same constant norm and small discriminant.

In fact multiplication by rho identifies this metric with the beta=1
metric on H_0^(-1). Since1 belongs to H_0^(-1), the word rho^(-1)
belongs to I_+ and has profile2. No minimum claim is made for word1.
The inverse ideal, chosen successful cofactor and both displayed words
are explicit; this is not a hidden search problem.

The projective R-module is nonfree: otherwise its determinant
orientation would succeed and the tiny-D NO theorem would contradict
its displayed profile-six word. The previous canonical-first-piece
assertion belongs only to the original free graph, not automatically
to this changed lattice. The new lattice is generally odd at2; no
even norm-six benchmark assertion is imported.

Only J_0 is asserted successful in this positive variant; other
allocations may succeed or fail. Their count alone gives no hardness.

## 6. Exact scope and source credit

The prime supply, graph, actual multiplier/different and canonical
separation are existing results of the
[canonical-order shortness note](CANONICAL_ORDER_LINE_SHORTNESS_LIMIT.md).
The [norm-tensor note](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md) gives
the NO test and complete positive-value menu.
The localized-different construction and positive inverse-ideal twist
above make the allocation count explicit.

The conclusion rules out only the shortcut "few Fourier lags imply few
ideal allocations", even conditional on a positive general projective
query. It leaves open compressed joint tests, selecting a useful
allocation, using other structure and quasipolynomial optimization.
No nonsplit counterexample or positive canonical-minimum example is
claimed. The [maximal-order readout](MAXIMAL_ORDER_PROFILE_READOUT.md)
removes a separate conductor residue/gluing loop, but these allocations
remain distinct after maximal extension: their extensions have
different nonzero valuations at the chosen base primes. That readout
therefore retains a subexponential raw-list bound, while either example
here has a much cheaper direct repair.

The subsequent [relative-allocation selector](RELATIVE_ALLOCATION_CLASS_READOUT.md)
processes this example's shared conductor orientations in one scalar
ideal class, and the [ramified companion](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md)
gives complete polynomial readout for the central value gamma=3 over
any acquired compatible quadratic order. Thus the raw allocations
counted here remain distinct, but no longer need to be visited one by
one for this value. The count is not an obstruction to these selectors
or to a future treatment of noncentral values.

Final publication saved-text review record: author/proof auditor, root,
Socratic peer and as-of auditor all returned PASS. The full construction,
source credit, publication links and final scope were reviewed.
No mathematical execution was performed.
