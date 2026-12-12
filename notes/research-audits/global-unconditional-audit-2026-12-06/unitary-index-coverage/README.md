# Small-index scalar charts cover a vanishing fraction of unitary classes

The numerical index in the generic unitary theta DP cannot always be made
quasipolynomial merely by choosing a better norm-one scalar chart. This is a
direct consequence of existing ideal-count and class-number estimates, not a
new class-number theorem or a lower bound on arithmetic aggregation.

Let R=Z[zeta_(2n)], let j be complex conjugation, and let H_n=(1−j)Cl(R) denote
the subgroup of **ordinary ideal classes** represented by unitary ideals.
For a canonical unitary ideal I define

    A = I intersect R,       N = [R:A] = Norm(A).

At each conjugate prime pair I has exponents (a,−a). Intersecting with R takes
their positive parts, so I=A/bar(A). At conjugation-fixed primes the exponent
is zero. This also proves that A is integral and I∩R is exactly the positive
valuation part; no chosen basis affects N.

For any scalar u with u*bar(u)=1, the isometric ideal I'=uI remains in the same
ordinary ideal class. Its positive part A'=I'∩R again satisfies
I'=A'/bar(A'). Hence every ordinary unitary class that admits **any** such
chart of index at most X is in the image of the set of integral ideals A'
with Norm(A') at most X. Each A' supplies just one class [A'/bar(A')].

The scope is all norm-one scalar charts, equivalently marked R-linear
isometries of this rank-one canonical problem. An arbitrary unmarked
orthogonal isometry need not preserve the given R action or ordinary class;
it is not counted by this argument. Identifying polarized classes with
ordinary classes is unnecessary for the upper bound.

## Uniform finite bound

The already audited uniform Euler-product estimate zeta_K(2)<4 gives

    #{classes admitting some chart with N<=X}
        <= #{integral A: Norm(A)<=X}
        <= X² zeta_K(2) < 4X².                     (1)

For completeness, one elementary constant check suffices. The prime over two
contributes 4/3. For odd residue degree one, p=1 modulo 2n; bounding
−log(1−p^−2) by (9/8)p^−2 bounds their total log contribution by 9/(16n).
For residue degree f>=2, p^f>=2n+1 implies
(n/f)p^(−2f) <= p^−2/4. Summing over odd primes bounds this contribution by
9/64, using sum_(m>=3) m^−2<1/2. For n>=2 the sum is at most 27/64<1, so
zeta_K(2)<(4/3)e<4. This is the same counting mechanism as the
[existing slope enumeration bound](../../../SLOPE_IDEAL_DESCENT.md).

The oddness theorem for dyadic class groups makes extension from the real
field injective: norm after extension is squaring. Every conjugation-fixed
class has square equal to an extended norm and is itself extended because
squaring is bijective in the odd group. Therefore

    |H_n| = h(K)/h(K^+) = h_minus(n).

This exact strengthening is already stated in
[SLOPE_IDEAL_DESCENT.md](../../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor).
The class-number asymptotic in
[IDEAL_CLASS_MINIMUM.md](../../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)
is

    h_minus(n) = n^(n/4) (2*pi)^(−n/2) exp(o(n)).

Thus (1) alone makes the covered fraction at X=n^((1/8−epsilon)n) at most
exp(−2*epsilon*n*log(n)+O(n)), which tends to zero.

## Stronger asymptotic already available in the source

The slope note also proves, for 1<X<=n^(n/2),

    #{integral A: Norm(A)<=X} <= X exp(O(n)).       (2)

It takes s=1+1/log(n), bounds zeta_K(s) by exp(O(n)), and absorbs
X^(s−1)<=exp(n/2). Applying precisely the same class map to (2) improves
the threshold: for every fixed epsilon>0, all but

    exp(−epsilon*n*log(n)+O(n))

of the ordinary unitary classes require

    N > n^((1/4−epsilon)n)

in **every** norm-one scalar chart. The coefficient is 1/4 here, rather than
the 1/8 obtained from the simpler explicit zeta(2) bound. The stronger
statement introduces no new ideal or class estimate; it applies the existing
estimate to the DP's actual intersection index.

These classes admit polynomial-bit written representatives by the existing
Minkowski/HNF construction. The count does not supply an efficient method for
selecting a particular typical class or computing its best scalar chart.

## Exact finite thresholds from the frozen class numbers

[check.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-index-coverage/check.py) reuses the exact class numbers already computed and
independently checked in [descent-class-count](../descent-class-count/README.md).
It computes X=floor(sqrt((h_minus−1)/(4c))) for c=2 and 100. This is the largest
integer with 4cX²<h_minus, so fewer than 1/c of the ordinary unitary classes
can have any scalar chart with N<=X.

| Degree n | Threshold X excluded for more than half the classes | Convenient threshold excluded for more than 99% |
|---|---:|---:|
| 64 | 211 | 2^4 |
| 128 | 1,142,890,680 | 2^27 |
| 256 | at least 2^89 | 2^86 |
| 512 | at least 2^240 | 2^237 |
| 1024 | at least 2^605 | 2^602 |
| 2048 | at least 2^1463 | 2^1460 |
| 4096 | at least 2^3433 | 2^3431 |

For example, at degree 128 the largest 99%-threshold is 161,629,150. Every
displayed claim uses exact integer inequalities, not floating-point logarithms.
The full exact thresholds and rational coverage bounds are in
[results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-index-coverage/results.json). The protocol and source hashes were frozen
before a 0.055-second arithmetic replay. It performed **zero** new class-number
computations and enumerated **zero** ideals.

The result excludes uniform repair of the literal numerical-index DP by scalar
chart minimization alone. It leaves open compressed computation over large
quotients, other changes of the problem representation, and algorithms that
never acquire those quotients explicitly.
