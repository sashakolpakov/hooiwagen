# HS support frames, integral Schur images and recursive original readout

Author, root, proof auditor and results auditor completed full saved
final repository-copy reviews through (10), including the supplied-chain
and numerical-scale paragraphs: all PASS. The mathematical body is
frozen for the reviewed publication batch. Prior frozen mathematical
bodies remain unchanged.
No mathematical program, experiment, verifier, build, import or replay.

This composes the acquired [full support frame](ORDINARY_HS_TENSOR_READOUT.md)
with an integral rescaling of an ACTUAL projected module. A complete
recursive projected-ball list, together with the frame's linear Fourier
readings, recovers every original word. One arbitrary projected short word
does not suffice. The resulting fixed-rank, fixed-cap reduction still
requires bounded-time short-HS proposal suppliers on all recursively
constructed integral inputs. It is not such a supplier or a global SVP
algorithm.

## 1. Input and the acquired frame

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)]. Let (L,H) be a
positive integral projective R-lattice of ring rank r, with H linear in
its first variable, H(L,L) subset R and q(x)=av_K H(x,x). Use its
original ordinary integer basis and marked Gram/action presentation.
Fix an integer cap B>=1. Supply a nonzero symmetric integral tensor F
with HS_G(F)<=C, where C>=1 is an integer.

The reviewed full-support-frame theorem acquires t K-independent vectors
a_1,...,a_t in ORIGINAL L such that

    W=K im_Q(F)=sum_i K a_i,   1<=t<=min(r,C^2),
    q(a_i)<=C^6.                                             (1)

It uses exact dual-support SIVP and the integral map FG, at cost
2^{O(C^2)} times a fixed polynomial in the written bits. It does not
assert that the a_i form an integral basis of L intersect W.

Source: [ordinary HS tensor readout, Section 4a](ORDINARY_HS_TENSOR_READOUT.md).
This frame acquisition and the Fourier bank below are prior
components, not new assertions of this continuation.

## 2. An integral lower-rank projected input

Put Q=(H(a_i,a_j))_(i,j), d=det(Q), and let P be the H-orthogonal
projector onto W^perp. Then Q has entries in R and is positive definite
at every embedding; d is a totally positive nonzero element of R.
For x in the ambient K-space put u_x=(H(x,a_i))_i as a row. The Schur
identity is

    H(Px,Py)=H(x,y)-u_x Q^(-1) bar(u_y)^T.

For x,y in L, multiplying by d gives

    d H(Px,Py)=d H(x,y)-u_x adj(Q) bar(u_y)^T in R.          (2)

Define the ACTUAL image L'=P L, with metric H'=d H restricted to
W^perp. It is a finitely generated torsion-free R-module and hence
projective, of ring rank r-t. Equation (2) proves integrality, and
positivity follows from d>0 at every embedding. The projector is K-linear,
so L' retains the induced cyclotomic scalar action as an isometry.
An ordinary basis of the rational image and integer HNF acquire L', its
integral Gram and marking. No saturation, maximal overideal, or integral
splitting of the original L is substituted for this actual image.

This operation needs no determinant-line trivialization, freeness or
selfduality of L. If t=r there is no lower-rank input and the frame's
complete whole-space reading already finishes the ball.

## 3. A computable corrected cap, uniformly bounded at fixed C,r

Write h_i=H(a_i,a_i) in the dyadic power basis and let ell_i be the sum
of absolute values of its integer coefficients. These quantities are
acquired exactly. Set D=product_i ell_i, a positive integer. Hadamard
at every embedding gives

    0<sigma(d)<=product_i sigma(h_i)<=D.

Consequently every original x with q(x)<=B satisfies

    q'(Px)=av_K(d H(Px,Px))<=D q(x)<=D B.                 (3)

Use the written integer cap B'=D B. The Cohen positive-profile estimate
applies to h_i because q(a_i)<=C^6. For a function Lambda(A) of the
numerical cap alone, one can take

    ell_i<=Lambda(C^6),
    Lambda(A)=exp(O(A^4 log^8(2A))),
    D<=Lambda(C^6)^t.                                     (4)

The algorithm uses the computed ell_i and D, not an unspecified absolute
constant. Formula (4) says that its actual B' is bounded independently
of n for fixed B,C,r. This is not a useful polylogarithmic bound for
arbitrary growing numerical caps.

Source: [Cohen positive-profile estimate](COHEN_SPARSE_POSITIVE_PROFILES.md).

## 4. Complete lifting by original integral readings

Suppose the COMPLETE list of y in L' with q'(y)<=B' is available,
including zero. For each such y, enumerate all t Fourier reading banks

    U_i in R,   A_K(U_i)<=C^3 sqrt(B).

Here A_K is mean embedding absolute value. A genuine original x through B
has U_i=H(x,a_i) in R with this bound by Cauchy--Schwarz and (1).
Since y lies in W^perp, there is exactly one u in W with
H(u,a_i)=U_i for every i. Solve the nonsingular Gram system and set

    x=y+u.                                                 (5)

Test x in ORIGINAL L, q(x)<=B and any requested original primitive
residue or other written congruence. Every original through-B word
appears: its y=Px is in the recursive list by (3), and all its readings
are in the banks. Conversely every retained output is an original word
by these exact filters. Include x=0 when listing the full ball.

No enumeration of the gluing quotient of L intersect W and its
orthogonal complement is used. The original membership test retains
all that gluing. The extra readings carry precisely the information
that a projected point alone lacks. Each recursive y is processed
against the whole reading bank; an arbitrary single projected point
cannot replace the complete projected list.

For a supplied projected list of size M, this stage costs

    (M+1) 2^{O((1+t B C^6)log^2(2n))}
        poly(written input, tensor, cap and candidate bits),             (6)

including rejected tuples and original tests. Exact duplicate removal
has no greater asymptotic cost. The earlier W-ball result is the y=0
part; the other y supply the missing original fibers.

Prior credit: [symmetry-shell measurements](../../SYMMETRY_SHELL_MEASUREMENTS.md)
and [Fourier recovery](../../FOURIER_SQUARE_RECOVERY.md) give the integral linear
readings and Fourier supplier. [Schur-fiber decoding](../../SCHUR_FIBER_RADIUS.md)
already distinguishes actual Schur images and original affine fibers.
The present composition clears the Schur metric with an acquired bounded
frame determinant and completes each fiber through extra readings.

### A supplied finite chain is an unconditional complete-ball certificate

Supply a finite chain of nonzero valid tensors, acquired support frames,
actual projected modules and integral metric corrections, ending at ring
rank zero. Verify every tensor, frame and exact image, and a written cap
bound transporting every original projected word as in (3). The corrections
may also use the independently certified
[sparse positive correction bounds](SPARSE_SCHUR_PROFILE_CORRECTIONS.md). Complete upward
reading enumeration then lists the original ball unconditionally; no
positive-instance promise or proposal hypothesis enters verification or
readout of this supplied chain. An empty nonzero output certifies that
the original cap contains no nonzero word. Such finite chains always exist
with potentially large caps, by using original basis-vector squares at
successive inputs. For fixed r, if the OBSERVED B_j,C_j along the chain
are polylogarithmic in n and all data have the stated written heights,
the cost in (8) is QP. Uniform acquisition of a chain meeting these
budgets is the additional research obligation.

## 5. Exact positive-only supplier contract needed for recursion

The following is a CONDITIONAL reduction. At every integral marked
input of rank k<=r and integer cap A arising here, assume a proposal
procedure with a written bounded total running time on EVERY call.
Whenever that input has a nonzero word through A, it returns a valid
nonzero symmetric integral tensor of HS norm at most c(k,A), where
c(k,A) is bounded by a function of k,A alone. Verification and all
rejected proposals are charged. On an empty call it may return a valid
tensor or return none; it need not certify emptiness. The running-time
bound is QP in n at fixed k,A, times a polynomial in local written bits
with a fixed exponent. This hypothesis is not supplied by the preceding
lemmas. Section 7 derives it conditionally from the narrower primitive
promise by a separate threshold/layer portfolio.

Starting from a given cap, take any valid returned F. Apply (1)--(4),
recurse ONCE on the actual lower-rank lattice at cap B', and lift its
complete list by (5). If no tensor is returned, output only zero; by
the conditional positive contract this is sound on deterministic calls.
At rank zero return zero. Rank drops by t>=1, so there are at most r
nontrivial recursive calls, not one call per projected point or fiber.
The recursive list is reused for all upward lifts.

Completeness follows by induction on ring rank. The chosen F need not
capture any original target in its range, minimize HS, have a specified
diagonal residue, or be positive/pure. The full projected list handles
targets outside its range; the zero projection handles targets inside.

A randomized positive-only supplier with inverse-QP success on each
positive call yields the same bounded-error statement: amplify each
of at most r adaptive calls to failure at most epsilon/r using fresh
randomness. Sound original-output filtering is exact. No negative-call
success or emptiness certificate is needed, but bounded cost on those
calls remains essential.

## 6. Parameter and original-bit accounting

Along a successful branch write B_0=B, ranks r_j, caps C_j=c(r_j,B_j),
rank drops t_j, and computed D_j. Then

    r_(j+1)=r_j-t_j,
    B_(j+1)=D_j B_j,
    D_j<=Lambda(C_j^6)^(t_j),
    sum_j t_j<=r.                                         (7)

For fixed initial B,r and fixed supplier cap function c, all B_j,C_j
are bounded independently of n. The recursive list size is at most
the product of the upward reading-bank sizes. Thus the non-supplier
readout work is bounded by

    2^{O((r+sum_j C_j^2+sum_j t_j B_j C_j^6)log^2(2n))}
      P(n,r,C_max,log(2+B_max))^{O(r)} (1+S)^c,            (8)

where S is the original written size, P is a fixed polynomial and c
is an absolute bit-cost exponent. The separate P-factor makes explicit
the repeated dimension/cap overhead in the next paragraph; at fixed
rank and caps it does not change the QP conclusion. Add the bounded
supplier costs at the at most r local inputs.
For fixed B,r this is QP in n under the stated supplier hypothesis.

No recursive exponential in the ORIGINAL bit exponent is hidden here.
In a local ordinary input of dimension N and positive integral Gram G,
a valid tensor at cap C satisfies

    |F_ij|<=C sqrt((G^(-1))_ii (G^(-1))_jj).

Minor bounds therefore make its re-encoded coefficient bit lengths
linear in the current Gram bit bound, with a polynomial factor in N
and log C. The same applies to bounded dual SIVP vectors and to the
frame images. Inverse Grams, fixed-degree field products, projectors,
HNF image bases and lifted solutions have bit bounds linear in the
current coefficient-bit bound with polynomial dimension/cap factors.
Iterating at most r times multiplies those parameter factors; it does
not repeatedly raise the original bit bound to new powers. Each local
polynomial-time arithmetic or assumed supplier cost thus retains its
fixed original-bit exponent. These parameter factors may grow rapidly
with r and the numerical caps and are not omitted in a variable-rank
or variable-cap claim.

This continuation does not establish QP behavior for arbitrary binary B,
growing r, or polylogarithmic caps under the large Cohen recurrence.
There is also a direct scale restriction: every nonzero integral tensor
with HS<=C already implies mu(L)<=C^2 by the prior support-anchor theorem.
Thus genuine inputs with mu(L)=Omega(n) cannot supply polylogarithmic C
in the original metric. Uniform low-C acquisition alone cannot make
this numeric-cap readout a global theorem. Possible further routes
include energy-normalizing transformations or stronger tensor structure
with readout polynomial in binary cap length, as in the separate
[pure nuclear-capture](PRIMITIVE_NUCLEAR_NORM_CAPTURE.md) and
[supplied full mixed-tag](MIXED_GALOIS_FULL_TAG_READOUT.md) interfaces.
It proves no short-HS proposal theorem. It isolates a useful readout
consequence: at fixed caps and rank, a uniform bounded all-call proposal
supplier can use arbitrary valid tensors, because determinant-corrected
Schur recursion and complete original readings repair a failed range
coverage test. This does not complete the unrestricted minimum goal.

## 7. The existing strong primitive promise suffices for the proposal contract

Put pi=1-zeta_(2n) and i=zeta_(2n)^(n/2). This is another CONDITIONAL
implication, not a tensor supplier. Suppose
a bounded-all-call proposal procedure is available on an integral marked
module M, integer threshold b and nonzero class a in M/pi M. On positives
with

    mu(pi M)>b,  mu(M)>2b/3,
    some x in a+pi M has q(x)<=b,                           (9)

it supplies, with inverse-QP success, a nonzero symmetric integral tensor
of HS norm at most c(k,b), where k is ring rank. No original-word readout
is assumed. Verification can discard any residue restriction on the
tensor, since the recursion accepts every valid short tensor. On all
unpromised calls its cost is still bounded and its output may be arbitrary.
Use a written monotone majorant C(k,A)>=c(k,b) for 1<=b<=A, or charge
computing this maximum over the numerical interval when necessary.

For a general integral marked L known only to have mu(L)<=A, try the
increasing integer grid 1,2,floor(3b/2), truncated at A and omitting
duplicates, all layers L_j=pi^j L for 0<=j<n/2, and all 2^r-1 nonzero
primitive classes at each layer. This invokes at most

    O(n 2^r log(2A))                                       (10)

underlying proposal calls before amplification. This is the same
threshold/half-layer mechanism as the existing nuclear and half-layer
outer reductions, used only to find a tensor.

Indeed let b_* be the first grid threshold at least mu(L). The special
entries 1,2 and then the 3/2 growth rule give b_*<3mu(L)/2. Since
pi^(n/2)L=(1-i)L has minimum 2mu(L), choose the largest j<n/2 with
mu(L_j)<=b_*. Then mu(pi L_j)>b_* and
mu(L_j)>=mu(L)>2b_*/3. One nonzero primitive class contains a through-b_*
word. Thus at least one tried call satisfies (9).

If T_j is the original integer injection of this layer (or the prior
balanced scalar presentation), transport a returned tensor by
F_original=T_j F_layer T_j^T. Its coefficient matrix remains integral,
it is nonzero, and its HS norm in the original metric equals its HS
norm in the restricted layer metric. Check those conditions at cap
C(r,A) and accept any passing tensor. An earlier valid nonsquare tensor
is harmless even when its threshold is below mu(L): no inference about
the original minimum is made from tensor acceptance. Its readout uses
the original target cap A.

Repeat every underlying call with fresh randomness enough to amplify its
promised success probability; bounded costs and all rejected/unpromised
calls in (10) are included. The layer injections have
polynomial written heights. Consequently the proposal hypothesis used
in Sections 5--6 follows from this strong primitive-positive weak-HS
supplier with the displayed overhead. No such supplier has been proved.
In particular this wrapper removes a contract mismatch but does not
control the successive Schur cap increases in (7).

Sources: [half-layer reduction, Sections 2--4](PRIMITIVE_HALF_LAYER_MINIMUM_REDUCTION.md)
and [nuclear capture](PRIMITIVE_NUCLEAR_NORM_CAPTURE.md) for the narrower
3/2 threshold grid. The present use differs from their word tests only
in accepting any verified tensor and deferring all original readout.
