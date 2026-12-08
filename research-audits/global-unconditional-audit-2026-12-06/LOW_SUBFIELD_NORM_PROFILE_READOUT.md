# Complete readout for norms in a small dyadic coefficient field

For fixed profile k, the entire integral relative-norm slice in a
standard dyadic coefficient field of degree O(log log n) has complete
quasipolynomial original-word readout. Only the norm lies in that
smaller field; the original ideal and metric remain unchanged.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of this repository copy with PASS. No mathematical program,
experiment, import, producer,
verifier, build or replay was executed.

Use the actual O,I,beta,E/K and integer profile k>=2 of the acquired
[conductor-free value-allocation processor](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md).
Let K=Q(zeta_(2n)), n>=4 dyadic, and let K_m=Q(zeta_(2m)) be a
STANDARD dyadic subfield, m|n,
also allowing K_1=Q. Put B=k^2/4. The desired regular values satisfy

    Tr_(E/K)(gamma)=k,
    u=Norm_(E/K)(gamma) in O_(K_m),
    0<tau(u)<=B at every embedding.                 (1)

Only the NORM is promised to lie in K_m. Neither E, the actual order,
I, beta, nor the original word is assumed to descend. Nonintegral
relative norms are outside this slice. A returned profile-k word is
not claimed shortest without a matching lower bound.

## 1. A bound in the smaller absolute norm

For a supplied u satisfying (1), put

    M_0=Norm_(K_m/Q)(u),  1<=M_0<=B^m.              (2)

It is a positive rational integer. At any odd rational prime p, the
entire dyadic tower is unramified. Consequently for every K-prime P
above p,

    v_P(u)<=v_p(M_0).

Indeed the valuation is inherited from its K_m-prime, whose valuation
times its positive residue degree contributes to v_p(M_0). The number
g_p(K) of K-primes above p is at most p+1<=2p. The conductor-free local
difference interval therefore gives the safe odd-prime quotient count

    product_(odd p|M_0)(v_p(M_0)+1)^{g_p(K)}
       <=2^{2 sum_(odd p|M_0) p v_p(M_0)}
       <=2^{2M_0}.                                (3)

This may greatly improve the bound using Norm_K(u)=M_0^(n/m).
The unique dyadic prime in each field has residue degree one. Its
valuation in K is exactly

    v_pi_K(u)=(n/m)v_2(M_0),                       (4)

also for m=1. Thus the dyadic quotient factor is at most
1+n log_2(M_0). M_0=1 gives no value prime and the factor is one.
Combining (3)--(4), all class/squareclass processing and the complete
original unary profile-k shells gives

    2^{O(M_0+k)} poly(n, written input, log(2+k)),   (5)

with a FIXED polynomial exponent. Conductor exponents remain only in
the written input and polynomial arithmetic. Complete original words
are tested for membership, value and the selected local DIFFERENCES.
No original-lattice
projection, enlargement or field descent is used.

## 2. Acquire the entire small-field norm slice

The bounded positive integral norms in K_m can themselves be acquired.
For m>=4 use the integral real basis

    u=c+sum_{j=1}^{m/2-1} a_j(eta^j+eta^(-j)),
    c,a_j in Z, eta=zeta_(2m).

Since 0<u<=B at every embedding,

    0<=c<=floor(B),
    c^2+2 sum a_j^2=av(u^2)<=B c,
    sum a_j^2<=c(B-c)/2<=k^4/128.                  (6)

For m=1 or2 the real integral elements are just integers. Enumerate
the coefficients within (6), then check every embedding exactly.
The count is bounded by

    (m(1+k))^{O(1+k^4)}.                           (7)

This is the existing
[positive-value coefficient menu](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
in the SMALLER field; no original input parameter enters its exponent. For every u
solve X^2-kX+u over the ACTUAL quadratic E. A field has at most two
roots; the split algebra may have four raw component pairs, reduced
to at most two by actual relative trace and norm. Check dagger
reality, strict positivity and actual codifferent membership. The
roots are maximal-order integral because the polynomial is monic.
Every value in (1) appears. Apply (5) and the full original readout
to each retained value. Split endpoints u=0 can be handled separately
by the existing unary profile-k routine.

The complete cost is therefore

    (m(1+k))^{O(1+k^4)}
       2^{O((k^2/4)^m+k)}
       poly(n, original written bits, log(2+k)).    (8)

Factoring/presentation retains its charged bounded-error quantum
polynomial cost; the subsequent verified arithmetic is deterministic.
Every failed norm candidate, value, quotient pattern and original-line
test is included. For FIXED k and m=O(log log(2n)), (8) is QP in n
with a fixed original-bit exponent. This is a complete nonconstant
algebraic-norm slice, extending the rational-norm case m=1.

## 3. Tower schedule and limitations

The standard fields K_m are nested. A largest allowed dyadic m
already contains all smaller choices, so it is enough to use that
one menu. Alternatively running every tower level up to it charges
only O(log n) copies, dominated by (8). For a supplied u, its smallest
standard coefficient field is acquired by testing its power-basis
support exponents; only exact linear algebra is involved.

The bound does not assert QP at m=polylog(n), nor force every integral
profile norm into a small coefficient field. The
[local sparse-lift counterexample](DYADIC_SPARSE_NORM_RIGIDITY.md#5-sparse-almost-mod-four-does-not-force-square-modulo-four) demonstrates
why such subfield structure must be priced rather than ignored.
This branch uses it positively without assuming that arbitrary
original ideals, metrics or minimum words descend.

The additional composition is to bound the existing conductor-free
quotient menu by the SMALLER absolute norm M_0, and acquire its complete
bounded-conjugate norm bank. The class, squareclass, phase-line and
prescribed-generator algorithms remain the cited processors.

All four reviewers completed full saved-text reviews of this repository
copy with PASS. No mathematical execution was used.
