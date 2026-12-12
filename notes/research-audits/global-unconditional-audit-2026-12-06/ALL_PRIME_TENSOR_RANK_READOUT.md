# All-prime readout from bounded scalar tensor-train ranks

**Status.** Analytic continuation, 2026-12-07. Root, the proof auditor, and
the independent results auditor completed full saved-text reviews,
including the exact modular stratum and scheduled-search corollary;
all passed.
No mathematical executable, import, probe, experiment, verifier, or frozen
replay was run. Only this new note was written.

The final integral tensor, rather than a particular decomposition of it,
provides an all-prime specialization guarantee. If its unfolding ranks are
at most \(b\) in characteristic zero, the same ranks are at most \(b\)
modulo every prime. This includes sums of \(b\) separable products even
when their individual terms have denominators, poles at the chosen prime,
or large cancellations.

At a dimension-polynomial prime, blind enumeration of finite-field
tensor-train cores acquires a complete residue list at cost
\(p^{O(b^2\log N)}\) times polynomial auxiliary work. The original-frame
modular power decoder turns that list into verified original lattice words.
There is no assertion that a minimum has these ranks on every input.

## Fixed ordering and the integral output tensor

Use the notation and successful source preparation of
[ORIGINAL_FRAME_MODULAR_POWER_READOUT](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md).
The cyclotomic field has dyadic degree \(n\ge4\), the original module
has rank \(r\), ordinary dimension \(D=nr\), and the integral short-frame
readings \(y=A(x)\in R^r\) have coefficients bounded by a known
\(U\le121D^3\) whenever the original word satisfies \(q(x)\le B\).
The inverse frame and the original lattice and metric are retained.

Fix \(h\ge0\), supplied in binary, and write \(e=2^h\) symbolically.
For a named nonzero pivot \(j\), consider the integral field tuple

\[
                  Z_i=y_j^{e-1}y_i,\qquad 1\le i\le r.       \tag{1}
\]

Order its \(N=nr\) scalar integer coefficients by placing the power-basis
coefficients of \(Z_1\) first, then those of \(Z_2\), and so on. Put
\(\ell=\lceil\log_2 N\rceil\), \(M=2^\ell<2N\), and append zero
coordinates through position \(M-1\). Identify positions with binary
strings \((a_1,\ldots,a_\ell)\), in their fixed usual binary order.
The resulting scalar tensor is denoted \(T(Z)\).

For \(1\le k<\ell\), unfold it into a
\(2^k\)-by-\(2^{\ell-k}\) matrix, using the first \(k\) bits as rows.
The rank hypothesis is on **these zero-padded unfoldings**, in this
specified order. Padding or reordering is not silently assumed to preserve
a bound established in another representation.

## Integral minors preserve all the ranks

Suppose every unfolding of \(T(Z)\) has rank at most \(b\) over
\(\mathbb Q\), or equivalently over an algebraic closure of
\(\mathbb Q\). All its \((b+1)\)-square minors are zero integers.
Their reductions vanish in every characteristic. Consequently

\[
 \operatorname{rank}_{\mathbb F_p}\operatorname{Unfold}_k(T(Z)\bmod p)
                  \le b\quad\text{for every prime }p.        \tag{2}
\]

This uses no reduction of characteristic-zero tensor cores and no
good-prime condition on their unknown denominators. The entries of the
final tensor must be integral; that is automatic in (1).

A useful included family is

\[
 T(Z)_{a_1,\ldots,a_\ell}
       =\sum_{\nu=1}^{b}\alpha_\nu
                       \prod_{k=1}^{\ell}v_{\nu,k,a_k}.       \tag{3}
\]

The factors and scalars may be algebraic characteristic-zero numbers,
provided the final tensor is integral. Across every cut, each summand is
one outer product, so the unfolding rank is at most \(b\). Equation (2)
covers arbitrary cancellation between summands, including in padded zero
coordinates. This concerns separable products across the specified modes,
not arbitrary sums of Laurent monomials with small scalar exponent rank.

## Blind finite-field core acquisition

For each cut set
\(d_k=\min(b,2^k,2^{\ell-k})\), with \(d_0=d_\ell=1\), where
the requested integer bound \(b\ge1\) is charged. Every tensor over
\(\mathbb F_p\) with the ranks in (2) has cores

\[
 C_k(a_k)\in\mathbb F_p^{d_{k-1}\times d_k},\qquad
 T_{a_1,\ldots,a_\ell}=C_1(a_1)\cdots C_\ell(a_\ell).       \tag{4}
\]

For the standard factorization proof, factor the first unfolding over
\(\mathbb F_p\) as a full-column-rank matrix times a residual matrix.
Reshape the residual for the next bit and factor again. Multiplication by
the previous full-column-rank prefix map preserves the next unfolding
rank, so induction gives cores of the actual ranks. Pad their bond spaces
with zeros to the displayed \(d_k\). The zero tensor is included as well.
All cores can be chosen over the base field, rather than an extension.

The total number of scalar core entries is

\[
                K=\sum_{k=1}^{\ell}2d_{k-1}d_k
                        \le2\ell b^2.                       \tag{5}
\]

Enumerate all \(p^K\) assignments to these entries. This does not require
locating the cores of a sought tensor first. Evaluate all \(M\) entries
of (4), discard nonzero padding, and retain the first \(N\) coordinates.
Direct row-by-matrix evaluation costs \(O(M\ell b^2)\) field operations
per assignment. Duplicates may be processed repeatedly; their cost already
fits the bound and requires no deduplication oracle.

The construction lists every tensor satisfying (2). It may include
reductions with no integral characteristic-zero witness in a proposed
family. Original physical verification permits that enlargement.

## Composition with the modular power decoder

Acquire the prime \(p\equiv3\pmod8\), \(p>(nU)^2\), from the modular
power note. Its numerical value is polynomial in \(nU\), hence in \(D\)
for the prepared frame. Group each generated scalar residue tuple back
into \(Z_1,\ldots,Z_r\in R/pR\). Try **all** \(r\) pivots, charging
failed unit tests and root searches as well as successful ones.

For a pivot \(j\), the reviewed decoder lists at most \(4n^2\) possible
original-cap words from (1). It uses the two explicit finite fields at
\(p\), enumerates the bounded two-primary root choices, centers the
original reading coefficients, applies \(A^{-1}\), and checks original
integrality, nonzeroness, membership, and \(q(x)\le B\). Its per-tuple
cost is a fixed polynomial in
\(n,r,\log p,1+\log(h+1),\beta\), where \(\beta\) includes the written
original input and acquired frame. There is no numerical dependence on
\(e=2^h\), nor any construction of its characteristic-zero coefficients.

Every nonzero original capped word for which some pivot tensor in (1)
has the stated characteristic-zero ranks is recovered. More strongly,
the same conclusion holds whenever that tensor has the ranks in (2) at
this particular acquired prime, regardless of its characteristic-zero
ranks. This stronger modular condition is sufficient, not guaranteed.
Conversely each accepted word has its actual pivot tag equal to the
generated residue tuple, so its modular ranks satisfy the tested bound.
The completed list therefore describes the capped modular-rank stratum
exactly, allowing repetitions.

Conditional on successful source preparation, all subsequent steps are
deterministic. Their total cost is

\[
 \operatorname{poly}(nU)
 +r\,p^{O(b^2\log N)}
   \operatorname{poly}\bigl(N,n,r,b,\log p,
                         1+\log(h+1),\beta\bigr).            \tag{6}
\]

The exponent on the original written bits is fixed. The separately charged
quantum frame preparation retains its own cost and failure convention.
Equation (6) is quasipolynomial in dimension for polylogarithmic \(b\)
and dimension-polynomial \(p\). A supplied finite menu of exponents or
orderings costs the sum of its searches; no bound on a useful such menu
is asserted. In particular the theorem does not search all binary \(h\)
at no cost.

The frame and final checks retain arbitrary invariant rational metrics
and nonfree original modules. If the covered family contains a global
minimum, the least verified output energy is globally minimal. Otherwise
accepted words are upper bounds, and an empty list excludes only the
covered family through the cap. The method does not certify global
exclusion from an unproved rank promise.

## An input-derived quasipolynomial schedule

For a fixed integer \(a\ge1\), put

\[
 s=\lceil\log_2(2D)\rceil,\qquad b=s^a,\qquad H=2^{s^a}.
\]

Run the preceding search for every \(0\le h<H\), every permutation of
the \(\ell\) binary tensor positions, and every pivot. This uses no
externally supplied exponent or bit-order menu. There are \(\ell!\)
orders, not \(N!\) arbitrary coordinate permutations. Zero-pad in the
fixed scalar ordering first, then permute the bit positions. In each
search undo that permutation before testing padding and applying the
original-frame decoder.

Acquire the frame and the prime only once. The complete scheduled work is

\[
 H\,\ell!\,r\,p^{O(b^2\ell)}
       \operatorname{poly}(N,n,r,b,\log p,\log H,\beta)
       =\exp\bigl((\log(2D))^{O(a)}\bigr)\operatorname{poly}(\beta),
                                                               \tag{7}
\]

besides the previously charged source and prime acquisition. The exponent
on \(\beta\) is fixed. Each \(h\) has only \(O(s^a)\) bits; its power
\(e=2^h\) can be doubly exponential in a polylogarithm of \(D\), but is
never expanded. The schedule recovers **every** capped word whose modular
pivot tensor has ranks at most \(s^a\) for at least one scheduled choice.
Every retained word satisfies one such tested modular condition.

This supplies a fully input-derived tensor bank for the stated bounded
class. It does not prove that an arbitrary original minimum belongs to
that class, or that the schedule exhausts all distinct dyadic-power maps.

One precise sufficient uniform coverage statement, at fixed module rank
\(r\), is the following. There are constants \(a_r,c_r\) such that for
every original input, the specified frame preparation has probability at
least \(\exp(-\log^{c_r}(2D))\) of producing correct data for which some
global minimum, some pivot, some \(h<2^{s^{a_r}}\), and some bit-position
permutation give all modular unfolding ranks at most \(s^{a_r}\).
This probability concerns the input-derived preparation, not an
existentially supplied favorable frame. Independent repetitions of the
complete preparation and scheduled search would then give bounded-error
exact SVP in quasipolynomial dimension time with fixed polynomial bit
cost: take the least verified energy across all runs. Every run is sound,
and a run with the stated coverage recovers a true minimum. The assertion
is unproved. For growing module rank its dependence on \(r\) would also
have to be made explicit and affordable.

## Prior work and what the composition adds

[MODULAR_TENSOR_DIRECTIONS](../../MODULAR_TENSOR_DIRECTIONS.md) already
prices native low-unfolding-rank searches and specifies their minimum-rank
coverage condition. The section “Block evaluations at one split prime” in
[ALGEBRAIC_CHART_SEARCH](../../ALGEBRAIC_CHART_SEARCH.md) explicitly gives
the tensor-train parameterization with \(O(b^2\log N)\) shared field
parameters and degree \(O(\log N)\), followed by exact physical checks.
Neither tensor-train factorization nor core enumeration is new here.

The additional composition is the integral-minor all-prime argument,
the dimension-small auxiliary prime, and the original-frame bounded-fiber
decoder for arbitrarily large implicitly written dyadic powers. Unlike
direct reduction of a supplied characteristic-zero core decomposition,
this handles cancellation and bad core denominators without discovering
the correct decomposition or choosing a good prime for it.

[TORIC_CHART_ALL_PRIME_READOUT](TORIC_CHART_ALL_PRIME_READOUT.md) uses a
different structural parameter: ordinary scalar monomial exponent rank.
The present result handles sums of separable products via final unfolding
ranks. Neither parameter automatically controls the other. An arbitrary
coordinate-dependent mask, especially one with poles at the chosen prime,
does not automatically preserve (2); nor does a low rank of the original
word imply a low rank of its powered coefficient tensor.

These are complete processors for their stated families. No proof here
shows that every original input has a minimum with polylogarithmic final
scalar tensor-train ranks, at an affordably selected exponent and ordering.
That uniform acquisition and coverage obligation remains separate.
