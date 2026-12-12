# Height preflights for reciprocal compression and positive carries

These are applications of the existing fractional-packing bound in
[CLASS_COFACTOR_HEIGHT](../../CLASS_COFACTOR_HEIGHT.md#how-many-independent-changes-fit-under-the-cofactor-cap).
They concern physical prime-charge dictionaries, not general tensor
certificates or target-sensitive class inversion. No execution is claimed.

The existing reciprocal mechanism in
[MODULAR_FROBENIUS_FIBERS](../../MODULAR_FROBENIUS_FIBERS.md) uses
1+X^g=(1-X^(2g))/(1-X^g) on the appropriate character summands, retaining
the omitted constant-character corrections. It also allows positive
Frobenius carries in a coefficient characteristic ell. The results below
show that two particular small-parameter successes already imply a small
raw physical dictionary at bounded profile energy. Their arithmetic
content is the earlier height inequality; these are interface corollaries,
not a new general height theorem.

## Initial scalar/Galois difference

Work in a dyadic field E of degree n. For each of r physical factors give
an oriented nonfixed prime pair and put

    C_i=P_i/bar(P_i),  g_i=[C_i],  w_i=log N(P_i),
    W=sum_i w_i,  c=log(7/2)/8.

For this first lemma repeated pairs, repeated labels, zero labels and
orientation reversals are allowed. Each C_i has primitive valuations
+1,-1 on one prime pair. The declared multiset must respect the original
valuation budgets. For an allocation ideal D dividing a positive integral
profile ideal (alpha), with av(alpha)<=K, these imply

    W<=log sqrt(N(D))<=n log K/2.                           (1)

A wider allocation interval and a product of repeated binary factors
have different multiplicities. The lemma does not identify those two
histograms; it concerns the actual declared factor multiset.

Fix an integer d>=2 and a Galois automorphism tau. Let b be the histogram
of g_i and b' the histogram of d*tau(g_i), in the ACTUAL ordinary ideal
class group. Set

    A=sum_h min(b(h),b'(h)),
    k=||b'-b||_1=2r-2A.                                   (2)

Match A source indices to A target indices at the common labels, using
each index at most once in each role. For a match i to j, the ideal
tau(C_i)^d/C_j is principal, unitary and nontrivial. If its underlying
prime pairs differ, some valuation has magnitude d; if they agree, its
nonzero valuations have magnitude d-1 or d+1. This includes i=j and zero
class labels. Its norm-one generator has logarithmic denominator norm
at most d*w_i+w_j, so the existing height bound gives cn<=d*w_i+w_j.
Summing all matches therefore proves

    cn A <= (d+1) W,
    k >= 2r - 2(d+1)W/(cn)
      >= 2r - (d+1)log K/c.                               (3)

No uniqueness of labels, independence of relations, or invertibility of
multiplication by d is needed. Galois transport preserves prime norms.
The same proof applies after any choices of orientations. Equality only
in a smaller class quotient is insufficient: it need not imply that the
matched ideal is principal.

For d=2,tau=1 this is precisely the initial doubling-difference mass.
Once the finite class presentation is acquired, (2) is computed by
sorting O(r) reduced class labels. If k,d are polylogarithmic in n and K
is polylogarithmic, (3) forces r polylogarithmic. Direct enumeration of
the 2^r binary choices is then already quasipolynomial, including exact
target-class verification.

## Scope of the initial-difference lemma

The result does not cover auxiliary composite-ideal factors, for which
tau(C_i)^d/C_j can be the unit ideal. Pure Galois transport d=1 is also
excluded for this reason. It does not by itself bound subsequent modular
carries, signed division, or mixed tensor representations. The next
section treats a specific positive-carry forest separately.

## Arbitrarily unbalanced positive Frobenius carry forests

Now require the r original factors to lie on DISTINCT nonfixed prime
pairs. Fix an integer ell>=2 with gcd(ell,|H|)=1, where H is their actual
ordinary class subgroup. A positive carry replaces ell factors of the
same label g by one factor of label ell*g. In characteristic ell this
is the usual Frobenius identity when ell is prime; the following
combinatorial implication needs only the stated replacement rule.

Suppose any sequence of these carries reduces the r factors to k
residual factors. There is no balance or height bound on its carry
trees. Then

    (r-k) c n / 2 <= (ell+3) W,
    r <= k + (ell+3) log K / c.                           (4)

Here k can exclude discarded zero-label residual factors, as explained
below. The statement is conditional on a valid carry forest, but the
implication and parameter collapse are unconditional and require no
successful target allocation.

To prove it, consider one nontrivial full ell-ary tree with r_t leaves,
root label g, and maximum leaf depth h. A leaf at depth a has class
ell^(-a)*g because multiplication by ell is invertible on H. Let L be
the number of occupied depths and D=r_t-L. Join the leaves at each depth
by a path. This supplies D equal-class relations, each a difference of
two distinct physical prime coordinates, with coordinate load at most 2.

A full ell-ary tree of height h has at least 1+(ell-1)h leaves, so
h<=r_t-1. Since a nontrivial tree has minimum occupied depth at least 1,
there are at most h-L<=D-1 missing depths between its first and last
occupied levels. Thus at least max(0,L-D-1) consecutive-depth pairs are
both occupied. Choose one representative leaf at each occupied depth
and add the relation

    ell*g_deeper - g_shallower=0

for each such adjacent pair. Each representative has additional load at
most ell+1. The complete collection has at least

    D+max(0,L-D-1)=max(D,L-1)>=(r_t-1)/2

relations and total coordinate load at most ell+3. Each is a nontrivial
formal prime ideal because the physical leaf pairs are distinct. Applying
the prior weighted height inequality and summing over the forest proves
(4). Singleton trees need no relation and satisfy the same bound.

If a tree has zero root label, all its leaves have zero class by the
coprimality assumption. Each corresponding primitive prime-pair ideal
is then a nontrivial principal unitary ideal and costs at least cn in
its own weight. Charge these leaves individually rather than retaining
that root. This is stronger than the required contribution to (4), so
discarding zero roots leaves the displayed bound unchanged.

The distinct-prime-pair premise is essential for this extension. Copies
of the same physical ideal can give equal-depth relations that are the
unit ideal and cannot be charged by the height bound. Likewise, if ell
is not coprime to |H|, equal root powers need not force equal classes at
one depth. Neither defect is silently removed by grouping labels.

Consequently, at polylogarithmic K and polylogarithmic ell, a polylogarithmic
positive-carry residual forces a polylogarithmic original squarefree
dictionary, even when the carry trees are very unbalanced. This is a
stronger physical scope check than a disjoint-chain example. It does not
cover signed carries with division, cancellation involving auxiliary
composite factors, or arbitrary sparse tensor contractions.

## Formal signed Frobenius carries

There is a stronger conclusion for the exact lattice of formal signed
Frobenius carries. Continue to require DISTINCT physical prime pairs and
gcd(ell,|H|)=1. Multiplication by ell permutes H in finite cycles. On each
cycle write S for the cyclic shift of coefficient arrays. A signed carry
certificate has the form

    a=b+(ell I-S)t,  t an integral array,                  (5)

where b is the initial multiplicity array and a the residual array.
Arrays may have support at class labels absent from the input. Thus
negative exponents and new labels generated by these carries are allowed;
(5), rather than arbitrary equality of group-algebra functions, is the
precise scope. Put k=||a||_1, summed over all cycles.

If ell is odd, then

    r <= k + 4W/(cn) <= k + 2 log K/c.                    (6)

If ell=2, then

    r <= k + 7W/(cn) <= k + 7 log K/(2c).                 (7)

These constants are sufficient, not asserted optimal. No bound on the
cycle lengths or on the numerical size or support of t is assumed.

First suppose b has entries in {0,1}. For odd ell>=3 let
delta=ell*t-S*t. Reverse triangle inequality gives
||delta||_1>=(ell-1)||t||_1. Every negative delta_i charges either its
own negative t_i, or (when t_i>=0) its strictly positive predecessor.
This is an injection into the nonzero coordinates of t: each negative
coordinate is charged only at itself, and each positive coordinate only
at its successor. Therefore the number of negative delta sites is at
most ||t||_1. Integrality and binary b give the exact identity

    ||b+delta||_1
      =||b||_1+||delta||_1
         -2 #{i:b_i=1 and delta_i<0}
      >=||b||_1+(ell-3)||t||_1.                            (8)

In particular these formal signed carries cannot lower the mass of a
distinct-label binary array at any odd ell.

For ell=2 on a cycle of length L, the quotient by (2I-S)Z^L identifies
with Z/(2^L-1), sending the site basis to the corresponding powers of 2.
A binary array represents its ordinary cyclic binary expansion; the
all-zero and all-one arrays both represent zero and both have variation
zero. Let R denote the number of cyclic runs of ones, with R=0 on these
two constant arrays. Then ||b-Sb||_1=2R. Adding or subtracting one power
of 2 changes R by at most one: binary propagation deletes a consecutive
suffix of a one-run (or a zero-run for subtraction) and changes its next
bit. The wrap-around cases include the constant arrays and satisfy the
same bound. Starting from zero and adding the signed powers encoded by
a proves

    ||b-Sb||_1 <= 2||a||_1.                               (9)

The length-one cycle is immediate, since its variation is zero. This
argument is a proof about cyclic digit expansions, not an algorithm that
materializes an exponentially long binary integer.

Finally handle repeated ACTUAL CLASS LABELS of distinct physical primes.
Keep one source index at each occupied label, obtaining binary b_0, and
put D=||b-b_0||_1=r-||b_0||_1. Paths within the equal-label buckets give
D nontrivial principal relations with coordinate load at most 2. The
existing fractional-packing inequality yields

    D cn <= 2W.                                          (10)

Set a_0=a-(b-b_0). Then a_0-b_0=(ell I-S)t and
||a_0||_1<=k+D. For odd ell, (8) yields r-D<=k+D, proving
(6). For ell=2, (9) and triangle inequality give

    ||b-Sb||_1 <= 2(k+D)+2D=2k+4D.

The initial-difference height bound (3), with d=2,tau=1, gives
||b-Sb||_1>=2r-6W/(cn). Combining it with (10) proves (7).

The odd-base statement treats only the formal exponent-carry lattice.
The binary statement likewise does not assert that inverse factors exist
on the constant-character summand. Actual modular readout must retain
the appropriate idempotent corrections as in the cited source. Relations
other than (5), changes to the factor dictionary not represented by (5),
or equalities only after a class quotient are not covered. With those
limits, small signed-carry mass at polylogarithmic K also forces a
quasipolynomial raw binary search.

## Binary digit groups from high-multiplicity prime intervals

Internal same-prime digit relations must not be charged by height. They
can nevertheless be separated exactly from the cross-prime work in the
preceding proof. Give p DISTINCT oriented prime pairs with allowed
exponents 0<=a_i<=e_i, e_i>=1. Put

    W=sum_i e_i*w_i <= n log K/2,
    s_i=ceil(log_2(e_i+1)),  R=sum_i s_i,
    W_dig=sum_i (2^s_i-1)*w_i <= 2W.                       (11)

The binary digit dictionary has virtual ideals C_i^(2^a), 0<=a<s_i,
and virtual weights 2^a*w_i. It represents the PADDED box 0<=a_i<2^s_i.
When e_i is not 2^s_i-1, that cube's histogram is different from the
original interval histogram. The original clipping constraints must
still be checked. If all e_i=2^s_i-1, the boxes agree and W_dig=W.

Suppose formal signed binary Frobenius carries on this PADDED dictionary
have residual mass k. Then

    p <= k + 7 W_dig/(cn)
      <= k + 14W/(cn) <= k + 7 log K/c.                   (12)

This bounds the number of prime intervals, not the number R of binary
digits. A single prime may have a long digit train with the tautological
identities C_i^(2^(a+1))=(C_i^(2^a))^2.

Indeed all R virtual ideals are pairwise distinct as actual ideals:
different primes have disjoint supports, and different digits on one
prime have different nonzero valuations. If D factors are removed to
retain one per class label, equal-class paths are nontrivial principal
ideals and their endpoint-weight costs give

    D cn <= 2W_dig.                                      (13)

In the matching proof for initial variation v=||b-Sb||_1, there are
A=R-v/2 matches. A matched ideal is the unit ideal only for digit a to
digit a+1 of the SAME prime. At most R-p matches are tautological. Every
other match is nontrivial, and their total weighted cost is at most
3W_dig. Hence

    A-(R-p) <= 3W_dig/(cn),
    v >= 2p-6W_dig/(cn).                                 (14)

Wrap-around coincidences of class labels are not tautological ideal
equalities and remain charged. No assumption that the digit trains are
shorter than their class orbits is needed. The cyclic-run argument after
duplicate removal gives v<=2k+4D; (13)--(14) prove (12). For odd ell
coprime to |H|, the same removal and (8) give

    R <= k + 4W_dig/(cn)                                 (15)

for formal ell-carries on the binary digit dictionary.

Every oriented odd prime has norm at least 2n+1. The original budget
therefore gives e_i<=n log K/(2 log(2n+1)). If K and k are polylogarithmic
in n, (12) implies

    product_i(e_i+1)
       <=(1+n log K/(2 log(2n+1)))^p = QP(n).              (16)

This permits optimal compression of same-prime digit groups, but a small
formal carry output for the full padded dictionary still puts the
original interval box in the raw-enumeration regime. It does not transfer
the optimized k of an arbitrary original-interval encoding to the padded
cube. Other encodings and identities need their own analysis.

## What remains after these preflights

These bounds explain why generic radix or carry examples cannot
automatically certify new difficult bounded-profile class coverage.
They do not exclude cheap factored references with enormous joint
periods, or a sparse arithmetic circuit whose proof uses different
representations. Existing
[Galois component decoders](../../ALLOCATION_BRANCH_WIDTH.md),
[split-fiber decoding](../../SPLIT_FIBER_CLASS_DECODING.md), and
[abelian separator recovery](../../ABELIAN_SEPARATOR_RECOVERY.md)
retain their stated sufficient regimes.

The complete homogeneous list still does not acquire the target inverse
on all inputs. A new global argument must bound the work of some such
remaining representation using the actual dyadic arithmetic. The
preflights above do not supply that implication or a general lower bound.

The parent independently reviewed the initial matching, positive forest,
formal signed-carry argument and virtual-digit extension. The proof
auditor separately checked the initial matching, signed-carry constants,
duplicate accounting, and the padded interval scope. All conclusions
above are mathematical audits; no carry optimizer or physical decoder
was executed for this note.
