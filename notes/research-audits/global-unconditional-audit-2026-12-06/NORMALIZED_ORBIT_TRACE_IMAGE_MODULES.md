# Exact arithmetic in normalized Gaussian orbit measurements

This note gives the complete local invariant factors of consecutive normalized trace images. It applies to arbitrary fractional ideals, including nonprincipal unitary ideals. It is an arithmetic statement for a supplied covector, not a uniform geometric selector. The auditor and peer independently derived the odd-place invariant-factor formula and checked the dyadic formula. No candidate arithmetic or experiment was executed.

The acquisition interface is the existing [actual-image HNF and joint tensor processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md). The normalized trace pairing and completed local algebras are those used in the [all-block orbit-product theorem](EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md). The earlier [three-measurement mod-3 argument](THREE_MEASUREMENT_POWER_CLASS_RECURRENCE.md) is a special case of the odd surjectivity criterion below. The older [proper-field pair audit](../dyadic-single-row/TRACE_PAIR_ACQUISITION_AUDIT.md) already distinguishes complete marginals from retained joint compatibility; no general marginal obstruction is claimed as new here.

## Normalization and the exact dual test

Write `A=Z[i]`, `E=Q(zeta_(4h))`, `O=A[zeta]`, with `h` a power of two and `zeta^h=i`. Put `tau=Tr_(E/Q(i))/h`. Let `I` be an explicitly supplied nonzero fractional O-ideal and let `beta` be a supplied nonzero element of E. Acquire the Gaussian image ideal

    gamma A = tau(beta I),       J = gamma^(-1) beta I.       (1)

Thus `tau(J)=A`. The normalized pairing `tau(uv)` makes O self-dual over A: in the basis `1,zeta,...,zeta^(h-1)`, the dual basis is `1,zeta^(-1),...,zeta^(-(h-1))`. Equivalently the relative different is `(h)`. Since J is O-stable, `tau(J)=A` implies `tau(J O) subset A`, hence **J is an integral O-ideal**. This conclusion includes every prime; no generator of I is required.

For a set S of distinct exponents modulo h, use the corresponding unit factors for wrapped exponents, and acquire

    Lambda_S = { (tau(zeta^j z))_(j in S) : z in J } subset A^S.

Every individual coordinate image is A. The full tuple has A-rank `|S|`, by nondegeneracy over the fraction field. Its A-bilinear dual is exactly

    Lambda_S^# = { c in Q(i)^S : sum_(j in S) c_j zeta^j in J^(-1) }.    (2)

Indeed the defining scalar pairing is `tau(z sum c_j zeta^j)`. Formula (2) is the precise test for additional linear integrality information. In particular `Lambda_S=A^S` if and only if the intersection of `J^(-1)` with that coefficient subspace is the obvious A-span of its monomials.

For a unitary source `I bar(I)=O`, the normalized coefficient `beta/gamma` belongs to `I^(-1)=bar(I)`. This connects (2) to the original dual ideal without replacing its metric by a coefficient metric. The image calculation itself does not require unitarity or any metric hypothesis.

## Dyadic consecutive windows: complete depth one

Take `S={0,...,s-1}`, `1<=s<=h`. At the unique dyadic prime put `rho=1+i`, `pi=1-zeta`; thus `(rho)O=(pi)^h`. Write `J_(pi)=(pi)^r`. Trace normalization gives

    tau((pi)^k) = (rho)^floor(k/h) A_(rho).

One can check the residual range directly: the integral element
`g0=1+i^(-1) sum_(a=1)^(h-1) zeta^a` has valuation `h-1` and `tau(g0)=1`; scaling by powers of rho proves the formula. Equation (1) therefore implies `0<=r<h`.

Modulo rho, `O/rho O` is `F2[pi]/(pi^h)`. Its tau pairing is nondegenerate, and the annihilator of `(pi)^r` is `(pi)^(h-r)`. A relation among the s consecutive outputs is a polynomial of degree below s in `zeta=1+pi`; this change of variable preserves degree. The relation space has dimension `max(0,s-h+r)`. Consequently

    rank_(F2)(Lambda_s mod rho) = min(s,h-r).               (3)

Furthermore `rho O subset J` locally and the full O measurement projection onto any s distinct power coordinates is onto `A^s`. Hence

    rho A_(rho)^s subset Lambda_(s,rho) subset A_(rho)^s.

All its nonzero Smith exponents are exactly one. The complete list is

    0 repeated min(s,h-r),   1 repeated max(0,s-h+r).       (4)

There is no hidden higher dyadic precision in this linear image after the individual normalization (1).

This gives explicit mixed corrections. Put `d=h-r`. If `d<s`, then

    [ sum_(j=0)^d (-1)^(d-j) binom(d,j) y_j ] / rho         (5)

is Gaussian-integer-valued on the actual source. Its numerator is `tau((zeta-1)^d z)`, and `(zeta-1)^d J subset rho O` locally. At other primes the denominator is a unit, so (5) is globally integral. The coefficient vector modulo rho has support `2^popcount(d)`. Its shifts through the window generate the whole first-layer relation space. Together with (4), this determines the full local bilinear dual. If `s<=d`, the local image is the full product instead.

### A compressed bounded multiplier removing the dyadic content

For `r>0`, put `d=h-r<h` and define

    R_d(X)=product_(b:bit_b(d)=1)(1+X^(2^b))
          =sum_(j a binary subset of d) X^j,
    kappa=R_d(zeta)/rho.                                 (5a)

This is the binary-factor construction already present in
[TOWER_PANEL_TRANSFER.md](../../TOWER_PANEL_TRANSFER.md) and, with signed
factors, [DYADIC_PROJECTIVE_CONTENT.md](../../DYADIC_PROJECTIVE_CONTENT.md).
Its use here is to normalize the acquired trace-image ideal. Each factor has
dyadic valuation `2^b` and no odd prime valuation. Therefore
`kappa O=(pi)^(-r)`: multiplication replaces J by an integral trace-primitive
ideal with dyadic valuation zero and exactly the same odd valuations.

The polynomial R_d is the reduction of `(X-1)^d` modulo rho. Consequently
`(sum_(j subset d) y_j)/rho` is globally integral on the source and differs
from (5) by an A-linear combination of the original outputs. For every
complex embedding,

    |sigma(kappa)| <= 2^popcount(d)/sqrt(2) <= h/sqrt(2).

Only O(log h) selected field factors need be multiplied; explicit expanded
output, if requested, has at most h support positions and is charged. This
bound also limits squared dual-metric growth by `h^2/2` for any invariant
positive metric. It is a bounded normalization, not necessarily shortening.
When r=0 no correction is needed. The parent proposed this strengthening;
the auditor checked the ideal, divisibility and embedding bounds.

## Odd primes: exact all-precision Smith factors

Let pfrak be an odd Gaussian prime with residue size q. Over the COMPLETED base DVR, decompose the unramified algebra as `product_a B_a`, and write the localized J as `product_a pfrak^(k_a) B_a`. Here `f_a` is the residue degree of B_a, all `k_a>=0`, and trace primitivity gives `min_a k_a=0`. Sort the h-element multiset in which `k_a` occurs `f_a` times. The complete Smith exponents of the consecutive s-output image are exactly

    k_(1), ..., k_(s).                                    (6)

Make a finite unramified splitting extension of the base DVR. This preserves the uniformizer and Smith exponents. In split coordinates the image matrix has columns

    pfrak^(k_a) * (1,zeta_a,...,zeta_a^(s-1)) / h.

There is one column for each distinct residue root, with weights repeated as stated. The factor `1/h` is a unit. Every j-column minor using the first j rows is a Vandermonde determinant and is a unit before column weighting. Every j-minor has valuation at least the sum of the j cheapest weights; the first-j-row minor on those j columns attains it. Determinantal ideals prove (6), and faithful unramified descent proves the original assertion. No coefficient-height or cancellation hypothesis is needed.

Let `d0=sum_(a:k_a=0) f_a`. Residual rank is `min(s,d0)`, and **s<=d0 implies the full local product at every precision**. For an arbitrary exponent subset, formula (2) remains exact; residual relations are supported polynomials vanishing on all minimum-valuation components. Their distinct irreducible factors have total degree d0. Arbitrary sparse exponent subsets need not obey the consecutive-window Vandermonde bound.

All odd residue degrees in the dyadic cyclotomic extension equal

    f = ord_(4h)(q) = 2^max(log2(4h)-v2(q-1),0).

Here q is 1 modulo 4. Thus `s<=f` is a source-independent sufficient condition for full odd local image. If an odd prime contributes an index to a consecutive s-window, with `s>1`, necessarily `f<s`, and therefore

    q >= 1+4h/f >= 1+4h/(s-1).                            (7)

The sharper actual criterion is `s>d0`. The size bound does not instruct the algorithm to enumerate those primes. Deep odd Smith exponents are possible once the window crosses d0; (6) describes them directly from written ideal valuations, without a precision loop.

The same invariant-factor statements hold for consecutive arithmetic windows with an odd step and any starting exponent. Odd root powers remain distinct, and at the dyadic prime `zeta^a-1` has valuation one for odd a. Wrapping exponents modulo h changes output coordinates only by Gaussian units.

## A positive sparse-index repair: trace to the matching subfield

The parent proposed the following constructive improvement to consecutive selection. For ANY dyadic divisor f of h, put

    t=h/f,   K=Q(zeta^f),   w=zeta^f,
    J_K = (1/f) Tr_(E/K)(J).

This is an integral O_K-ideal: normalized relative trace extracts the constant coefficient in the integral basis `1,zeta,...,zeta^(f-1)`. It is Gaussian trace-primitive by trace transitivity. The strided tuple

    (tau_E(zeta^(fj) z))_(0<=j<t)

is EXACTLY the full normalized K-coordinate image of J_K. Its acquisition requires only original ideal generators, relative traces and the full image HNF. Neither a principal generator nor prime factorization is needed.

The exact local ideal formula is

    v_(P_K)(J_K) = floor(r/f)                    at the dyadic prime,
    v_Q(J_K)     = min_(P over Q) v_P(J)         at every odd Q.    (8)

The first formula is the normalized totally ramified trace formula used above. For the second, the completed algebra is a product of unramified extensions; each trace is onto its base DVR, the trace of an ideal power preserves that power, and f is an odd-place unit. The sum of component trace ideals has valuation their minimum. These arguments also establish exact attainability by local approximation from the global ideal.

Now fix an odd Gaussian residue size q and choose f to be the residue degree `ord_(4h)(q)`. Then K splits completely at q, and each K-prime corresponds to one E-component. Thus the t-output strided image has Smith exponents **k_a once each**, whereas a full consecutive h-output image repeats each one f times. The sparse selection retains the entire component-valuation profile at that prime.

For example, if `h>=2`, at Gaussian `(3)` the residue size is 9 and `f=h/2`. The pair of exponents `{0,h/2}` acquires the full image of the quartic field `Q(zeta_8)`. If the two E-component valuations are `0,k` with `k>0`, that pair has local Smith exponents `0,k`. EVERY consecutive window of size at most h/2 instead has full local image. The arithmetic information is therefore recovered by changing just the indices, with no increase in tensor degree.

More generally the number of E-components at an odd q is

    t = min(h, 2^(v2(q-1)-2)) <= (q-1)/4.

Thus small odd residue primes admit a bounded-size strided block independent of the conductor. One can acquire the trace images for the dyadic subfield tower directly, without finding their contributing primes first. A prescribed small block has polynomial image-acquisition cost. This is an explicit improvement in measurement selection; it does not assert that its quotient metric yields a passing equation or that its original fibers are inexpensive.

### One fixed stride retains every small-residue component profile

There is a simultaneous version of this selection rule. It is a corollary
of trace formula (8), composed with the earlier binary dyadic multiplier
(5a), rather than a new interpolation theorem. The parent proposed the
cutoff; the peer and auditor independently checked the following proof.

First replace J by `J0=kappa J`, using (5a), or use `kappa=1` if its dyadic
valuation is zero. Thus J0 is integral and Gaussian trace-primitive, has
dyadic valuation zero, and has exactly J's odd component valuations. Fix
ANY dyadic divisor t of h and set

    f=h/t,  K=Q(zeta^f),
    J0_K=(1/f) Tr_(E/K)(J0),  H=J0_K O_E.                (8b)

Formula (8) gives `J0 subset H`, with equality at the dyadic prime.
At an odd Gaussian prime of residue norm q, the numbers of completed
components of E and K are respectively

    u=min(h,2^(v2(q-1)-2)),       min(t,u).

Here q is the Gaussian residue norm: an inert rational prime p gives
`q=p^2`. If `u<=t`, each K-prime has exactly one E-prime above it. The
minimum in (8) then contains only one component, so `H_P=(J0)_P` at
every E-prime above that Gaussian prime. The t-output Smith list repeats
each component exponent t/u times, so no exponent is lost. If `t<h`, any
prime supporting the finite module `H/J0` must therefore satisfy

    u>t,  v2(q-1)>=log2(t)+3,
    q=1 mod 8t,  hence q>=8t+1.                         (8c)

The inference uses that t and u are powers of two. For `t=h`, H equals J0
globally. In particular, for every t, the single t-output stride
`0,f,...,(t-1)f` retains the COMPLETE component valuations at every odd
Gaussian residue norm `q<=8t` simultaneously; the dyadic prime was already
made exact by (5a).

No contributing prime needs to be found or factored. Apply the t supplied
normalized traces to original ideal generators and acquire their actual
image HNF. The full normalized K-coordinate image identifies J0_K, hence H.
The multiplier lattice is exactly
`J0_K^(-1)=J0^(-1) intersect K`, as in (8a) below, with its original metric
retained. Thus t polylogarithmic in h permits acquisition and exact
shortest-covector search in this full multiplier lattice at the previously
priced `2^O(t^2)` times polynomial written-bit cost. The initial kappa has
the explicit polynomial embedding bound in (5a).

This supplies one factorization-free choice of indices preserving all
small-residue arithmetic at once. It does not bound the remaining large-prime
defect, prove that the best resulting covector is geometrically useful, or
price the original integer fibers. The earlier prime-matched stride and
inverse-ideal operations are the acquisition ingredients; (8c) is their
uniform cutoff consequence.

## Acquisition, height and nonprincipal sources

All of Lambda_S can already be acquired globally by applying supplied measurements to an original integer basis and retaining the full image HNF. Formula (2) supplies its exact dual, and (4)/(6) describe all local arithmetic it retains. Cost is a fixed polynomial in h, the written number of measurements, and input/output bit lengths. The local factorizations above are structural descriptions, not mandatory algorithmic steps.

If a rational field chart or covector is not supplied, it must first be acquired and verified with its own charged height. The theorem does not choose a geometrically useful beta. A nonprincipal I needs only its original ideal basis and multiplication structure; no ideal-principality oracle enters (1), (2) or (8). Individual Gaussian normalization does not discard the source's nontrivial ideal-component valuations.

### The full small-subfield multiplier lattice

The same trace duality gives the exact identity

    J_K^(-1) = J^(-1) intersect K.                        (8a)

For eta in K, Gaussian trace integrality of `eta J` is equivalent to that
of `eta J_K`; O_E- and O_K-stability then turn these into their inverse
ideal conditions. Thus `(beta/gamma) J_K^(-1)` is the COMPLETE lattice of
original-integral Gaussian trace covectors in the multiplicative K-line
`(beta/gamma) K`, including every odd and dyadic joint correction.

Its exact original dual metric is acquired by rational linear algebra from
the supplied G and measurement rows. In ordinary dimension `2t`, LLL followed
by exact enumeration through its first basis length costs `2^O(t^2)` times a
fixed polynomial in written bits, by the existing small-field enumeration
bound in [TOWER_PANEL_TRANSFER.md](../../TOWER_PANEL_TRANSFER.md). Hence a
polylogarithmic t permits an exact shortest-covector improvement within this
entire multiplicative subfield line. This is an acquired and priced operation;
the existence of a useful such line for an arbitrary source remains unproved.

## Joint information invisible to every proper marginal

Fix a supplied odd Gaussian prime pfrak that splits completely in E. Choose a residue root a of `X^h-i`, and lift it to A so `zeta-a` has valuation exactly one in its corresponding component. Such a lift exists: precisely one class of lifts modulo pfrak squared agrees with the unramified root to that precision. Put `I=O`, `beta=zeta-a`, with `h>1`. Since `tau(beta*zeta^(h-1))=i`, the Gaussian normalization has gamma a unit.

At pfrak the ideal J has valuation one in one component and zero in all others. The full h-output image has one nontrivial Smith factor. Its unique residual equation is

    sum_(j=0)^(h-1) a^(-j) y_j = 0 mod pfrak.              (9)

Indeed `y_0=z_0` and `y_j=i z_(h-j)` for the power coefficients of z, and the omitted component is the condition `z(a)=0`. Every coefficient in (9) is nonzero. Consequently **every proper coordinate projection is the full local product**, although the complete tuple has a genuine mixed division by pfrak. This assertion is local at the specified prime; other primes of beta's norm are retained, not asserted absent.

The source here is unitary O. The same local pattern can be prescribed for `beta I` by ideal-module CRT in `I^(-1)` for any supplied fractional ideal, including a nonprincipal unitary I. This requires no global generator of I; the supplied split prime/root and CRT/output heights are charged. It makes no geometric capture claim.

The missing relation is linear once the full joint image is retained. It can be represented as a sum of one-measurement terms, but its division is a JOINT resaturation over their union. Replacing the marginals by an independent product would lose it. Numerical tensor degree is not what supplies this information.

## What high degree adds on a fixed image

If `Lambda_S=A^S`, every written polynomial bank Phi, of any degree and including conjugates, has exactly the same full value module on the original source as on the Gaussian product. For holomorphic banks the assertion holds locally at any prime where the image is full: the original image is dense in its local completion, polynomial evaluation is continuous after clearing fixed denominators, and a bounded-degree value module is a finitely generated lattice and hence closed. At an inert or dyadic Gaussian prime this also handles conjugates. At a split Gaussian prime, a nonholomorphic bank additionally uses the conjugate-prime completion; fullness at BOTH conjugate primes gives the corresponding conclusion, by source CRT. Fullness at only one split prime must not be used to discard conjugate information. Under these stated conditions there is no additional source-specific congruence hidden at a later degree on that UNCHANGED image.

High degree can still be useful. The Gaussian product itself has factorial and mixed integer-valued corrections; [interval/SOS certificates](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) give explicit high-degree strict equations. For a proper actual image, its HNF feeds the [complete joint polynomial supplier](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md), including all new divisions, with `binom(2s+D,2s)` evaluations. Higher degree can exploit the exact image and metric. Enlarging or conditioning the measurement space changes the information available; a fixed-subset full-product assertion does not constrain those operations.

The remaining constructive task is precise: acquire a small image whose arithmetic AND quotient metric support a useful, affordably readable equation. Extra congruences alone need not yield a sharp margin; full-product images still admit high-degree equations; original integer-fiber energy must remain present as in [the projected-fiber analysis](PROJECTED_FIBER_COST_AND_CONDITIONING.md). The strided subfield construction (8) supplies a concrete next selection rule, not that missing global geometric/readout theorem.

## Review status

The parent additionally completed full-text review of (5a), (8a), and the
simultaneous-prime cutoff (8b)-(8c). The peer and auditor independently
checked that cutoff, including the distinction between a rational prime
and its Gaussian residue norm. No geometric or readout guarantee was
inferred from preservation of those local component valuations.

The parent completed full-text review of the main normalization, dual, local Smith, strided trace and full-split example arguments. The peer subsequently completed full-text review of the entire saved note, including the compressed dyadic correction, exact multiplier-ideal identity, small-subfield shortest-covector operation and the conjugate-prime qualification for nonholomorphic banks. Both reviews found the stated scope essential. No numerical or experimental execution accompanied these derivations or reviews.
