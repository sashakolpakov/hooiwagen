# Prime weight guarantees a low-degree ideal contraction

**Status:** FINAL/FROZEN. Author/root, proof auditor, Socratic peer and
results auditor completed full saved-copy reviews: PASS through(11).
No mathematical program, experiment, import, verifier or build was executed.

This composes the prime descent in
[dyadic prime-ideal decoding](../../DYADIC_PRIME_IDEAL_CVP.md) with the
[elementary conductor-contraction supplier](FRACTIONAL_SPLIT_PRODUCT_TAG_REDUCTION.md). It gives an explicit sufficient
condition for that EXISTING supplier, and compares a proposed conductor-trellis
listing method with it. It is not an arbitrary-minimum solver.

## 1. Arbitrary integral ideal and parameters

Let K_n=Q(zeta_(2n)), R_n=O_(K_n), and n>=4 be dyadic. Let a be any nonzero
integral R_n-ideal. Conjugation stability is unnecessary for the estimate.
Write

    a=p_2^e product_(P odd) P^e_P,
    c_0=(N_(R_n) a)^(2/n),
    M=product_(P odd) p(P)^e_P.                         (1)

Prime ideals P are counted separately, including those above the same rational
prime. The unique prime p_2 above two has norm two. For dyadic 2<=m<=n, put

    a_m=a intersection R_m,
    c_m=(N_(R_m) a_m)^(2/m).                           (2)

Let d(p) denote the clipped prime-descent degree from the prior:

    d(p)=min(n,2^(v_2(p-1)-1))     if p=1 mod4,
    d(p)=min(n,2^v_2(p+1))         if p=3 mod4.          (3)

Every prime over p extends inertly from R_(d(p)) through subsequent dyadic
levels. At every level m<=d(p), its residue degree is at most two. These are
the elementary order-modulo-2m facts proved in the [prime-ideal prior](../../DYADIC_PRIME_IDEAL_CVP.md).
Define M_>(m) by retaining in M only primes above p with d(p)>m.

The claim is

    c_m <= 2^(2/m) c_0 M_>(m)^(4/m)
        <= 2^(2/m) c_0 M^(4/m).                       (4)

At m=n one has the stronger exact identity c_n=c_0.

## 2. Proof of the contraction estimate

Ideal contraction retains all prime-power local conditions. Distinct rational
primes stay distinct, so their norm contributions can be treated separately.
At an odd p the extension R_n/R_m is unramified. The exponent on Q over p
in a_m is therefore

    max_(P over Q) e_P,                               (5)

where absent factors have exponent zero. This follows from v_P(x)=v_Q(x)
for x in K_m at unramified odd primes.

If d(p)<=m, every Q has a unique P above it and that extension is inert of
degree n/m. Thus (5) equals e_P, and

    log N(a_m,p)=(m/n) log N(a_p).                     (6)

If d(p)>m, every Q has residue degree at most two. Summing maxima over
disjoint fibres gives

    log N(a_m,p)
       =sum_Q f(Q/p) max_(P over Q)e_P log p
       <=2 sum_(P over p)e_P log p.                   (7)

At two the ramification index is s=n/m. The contracted exponent is ceil(e/s),
since v_(p_2,n)(x)=s v_(p_2,m)(x). Its contribution to log c_m minus its
contribution to log c_0 is

    (2/m)(ceil(e/s)-e/s) log2 < (2/m)log2.             (8)

Use (6) for low-cutoff odd primes, (7) for high-cutoff ones and (8) for two.
The high-cutoff contributions to log c_0 are nonnegative, so omitting their
subtraction gives

    log c_m <= log c_0+(2/m)log2+(4/m)log M_>(m),       (9)

which proves (4). No principality, module descent or distribution of primes
is assumed.

## 3. A recognized contraction of degree O(log M)

Let b=ceil(log_2 M), with b=0 when M=1. Choose m to be the smaller of n and
the least dyadic integer at least max(2,4b). If m<n, M^(4/m)<=2 and
2^(2/m)<=2. If m=n, c_m=c_0. In either case

    m=O(min(n,1+log M)),       c_m<=4 c_0.             (10)

Supply a rational C_0>=c_0, C_0>=1, recognized by (N a)^2<=C_0^n. The
published contraction algorithm can use C=4C_0 at this m. Its exact
contraction norm test is guaranteed to pass. It may test smaller m first;
this is merely a proved sufficient stopping degree.

Factoring a and computing M use the already priced quantum integer factoring
and ideal-decomposition routines, at fixed-polynomial original-bit cost.
log M<=log N a, so M has polynomial written length. The contraction supplier
itself continues to need no factoring; factoring here recognizes this extra
sufficient criterion.

For split constant-profile-six readout, take a=f, the ACTUAL conductor.
Then c_0=D^(1/n) for D=N(f)^2. The published supplier gives complete
original-shell readout in

    exp(O(C_0 log(2n)
          +C_0 min(n,1+log M) log(2C_0)))
          poly(original and budget bits).             (11)

The original module need not descend. All tags go through the supplied-tag
decoder, preserving original membership and profile checks. This is QP when
C_0 and log M are polylogarithmic in n, and polynomial when C_0 is bounded
and M is polynomial in n. All free acquired quadratic-interface assumptions
of that decoder remain in force.

The same estimate applies to the
[nonsplit squared-tag supplier](NONSPLIT_SQUARED_NORM_TAG_READOUT.md) with a=d_O, the
ACTUAL discriminant ideal. Then c_0=D^(2/n), the SQUARE of its relative
discriminant root. Complete word readout additionally requires the separate
nonsplit supplied-tag decoder; (4)-(10) are independent of that decoder.

## 4. Comparison with the proposed trellis extension

A full-ball conductor-trellis listing was proposed under c_0=polylog(n) and
M=exp(polylog(n)), with arbitrary dyadic exponent handled by coarsening its
denominator. Equation (10) shows that this regime already passes the
contraction supplier at polylogarithmic degree and norm budget. It must not
be presented as additional coverage beyond that supplier.

The trellis may have better quantitative dependence on these parameters and
could give a different output-sensitive method. Its all-lifts transitions, exact
suffix minima and unique-path enumeration require their own separate proof;
they are not used here.
Exact CVP or enumeration of optimal ties alone does not prove full-ball listing.

Neither method supplies an optimizer for an arbitrary weighted CM image
lattice. Exact minimum recovery from the actual projected image is valid
independently of these gates; finding that image minimum is a different task.

## Review record

Author/root, proof auditor, Socratic peer and results auditor:
full final repository-copy reviews PASS through(11), including prior
links, both supplier normalizations, bit costs and trellis scope.
The mathematical source is frozen; no mathematical execution occurred.
