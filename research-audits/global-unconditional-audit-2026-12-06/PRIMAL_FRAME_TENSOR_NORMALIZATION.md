# Normalizing tensor readout by a full acquired primal frame

**Status.** Analytic continuation, 2026-12-07. The earlier coefficient-bound
version passed full saved-text reviews by the root, proof auditor, and
Socratic peer. The stronger full-frame index argument below passed
independent mathematical checks by all three before this rewrite.
The root, proof auditor, and Socratic peer completed full saved-text
review of the rewritten theorem without corrections.
No mathematical executable, import, probe, experiment, verifier,
or frozen replay was run. Only this new note was written.

The short dual frame gives bounded integral readings, but its arbitrary
choice can affect the tensor ranks of those readings. An acquired primal
field frame removes this dependence. Bounds on the primal and dual
orbit-lattice indices acquire a prime \(p=D^{O(r)}\) at which every
nonzero capped relative coordinate is a unit in both residue fields.
The construction then inverts supplied dyadic-power tags and returns
original lattice words. The prime and postprocessing costs remain
quasipolynomial for polylogarithmic module rank.

This is a genuine input-derived normalization. It covers the entire
initial cap in the full original rank, and always includes its known
primal incumbent in the rank-one tensor stratum. No gap cut or bound on
the numerical size of the primal-to-dual transition entries is needed.
It does not prove that a minimum has small tensor ranks in the resulting
primal-relative coordinates.

## 1. Antecedents and precise scope

[The short-generator construction](SHORT_MODULE_GENERATOR_ACQUISITION.md)
already uses greedy field-independent approximate-minima outputs and
Hadamard/Minkowski bounds to control a full dual orbit-lattice index.
The same argument on the primal supplies the second index used here.
Neither orbit frames nor their index bound are new.

[Relevant agreement closure](../../RELEVANT_AGREEMENT_CLOSURE.md)
also acquires a cap-preserving primal field span by a gap cut.
That remains available for other operations; the index proof below
works on the full original rank without this reduction.

[Fixed-rank reflection cuts](../../FIXED_RANK_REFLECTION_CUTS.md)
already uses acquired adapted primal field bases and proves bounds on the
absolute projective heights of minimum coordinates.
[Torus collision descent](../../TORUS_COLLISION_DESCENT.md) processes
guided conditions in such coordinates. Relative field coordinates and
their use in candidate searches are therefore not new here.

[Dense projective pricing](../../DENSE_PROJECTIVE_PRICING.md),
[projective residue descent](../../PROJECTIVE_RESIDUE_DESCENT.md),
and the [original-frame power adapter](ORIGINAL_FRAME_POWER_READOUT.md)
provide integral field-linear readings in arbitrary invariant metrics,
including nonfree modules.

The additional composition bounds absolute norms of the transition
determinant and all capped Cramer numerators by the product of two
orbit indices. This chooses a dimension-bounded prime without an
entrywise coefficient bound on that matrix. It then applies
the [modular power decoder](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md)
to primal-relative coordinates, while retaining the original bounded
integer readings for the final lift. The
[all-prime tensor-rank processor](ALL_PRIME_TENSOR_RANK_READOUT.md)
supplies the subsequent finite-field core enumeration. No new
approximate-minima call on a tensor power or relative-coordinate lattice
is required.

All tensor ranks below concern ordinary scalar coefficient arrays in a
specified binary ordering. A field coordinate is not one scalar tensor
entry. The normalization is independent of the auxiliary dual frame,
once the acquired primal frame is fixed; it is not independent of that
primal frame.

## 2. Full primal and dual orbit frames with small indices

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with
dyadic \(n\ge4\). Let \(L=\mathbb Z^D\), \(D=rn\), carry a positive
rational Gram \(G\) and an integral isometry \(J\) with \(J^n=-I\).
Write \(q(x)=x^{\mathsf T}Gx\) and
\(\mu=\min_{0\ne x\in L}q(x)\).

Use the published ordered independent-vector operation on the primal
and the dual, with its separately charged source cost and failure
convention. The bounds used here are those already checked in
[the source-scope audit](PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md).
On successful preparation the sorted primal and dual outputs satisfy
the ordered length bounds with approximation factor \(a=11D\).
For either lattice, the rational span of all vectors of length at most
a fixed radius is stable under the scalar isometry. Its rational
dimension is a multiple of \(n\), so successive minima are constant
on each block of \(n\) indices.

Greedily select \(K\)-independent primal words \(a_1,\ldots,a_r\)
and integral dual covectors \(v_1,\ldots,v_r\). At step \(j\), one of
the first \((j-1)n+1\) sorted outputs is outside the preceding
field span. Consequently

\[
 \|a_j\|\le a\lambda_{(j-1)n+1}(L),\qquad
 \|v_j\|_{G^{-1}}\le a\lambda_{(j-1)n+1}(L^*).
                                                               \tag{1}
\]

The first selected primal word is the shortest sorted output. Set
\(B=q(a_1)\), so \(\mu\le B\le a^2\mu\).
Define the integral ordinary matrices

\[
 P_{\mathbb Q}=[\,J^ka_j\,]_{j=1,\ldots,r;\ k=0,\ldots,n-1},
 \qquad
 A_{\mathbb Q}=[\,v_i^{\mathsf T}J^{-k}\,]_{i,k}.
\]

The columns of \(P_{\mathbb Q}\) are the full primal orbits; the rows
of \(A_{\mathbb Q}\) are the full dual orbits, in the original lattice
coordinates. Both matrices are nonsingular. They need not be unimodular.
Their absolute determinants are the indices of their orbit sublattices
in \(L\) and the original integral covector lattice, respectively.

Hadamard and Minkowski's second theorem give, for either metric lattice
\(M=L\) or \(L^*\),

\[
 \frac{a^D\prod_{i=1}^D\lambda_i(M)}
      {\operatorname{covol}(M)}
 \le \frac{a^D2^D}{\operatorname{vol}(\mathbb B_D)}
 \le a^D D^{D/2}.
\]

The last bound uses the cube of side \(2/\sqrt D\) inside the unit
ball. Each orbit has constant length, and the \(n\)-block property
makes (1) precisely the required product of all successive minima.
Thus

\[
 I_0=(11D)^D D^{D/2},
 \qquad |\det P_{\mathbb Q}|\le I_0,\qquad
        |\det A_{\mathbb Q}|\le I_0.                     \tag{2}
\]

Only the square \(I_0^2\), an explicit integer, is needed for the prime
bound below. This construction uses no unknown minimum in its algorithm.
No free \(R\)-basis of \(L\) is asserted: the \(a_j\) form a \(K\)-basis
of the full rational space, and their free orbit submodule can have
nontrivial index in the original nonfree module.

## 3. Transition determinants and every capped Cramer numerator

Retain the short dual seeds \(v_1,\ldots,v_r\) and their field-linear
reading map

\[
 A(x)_i=\sum_{k=0}^{n-1}v_i^{\mathsf T}J^{-k}x\,\zeta^k.
                                                               \tag{3}
\]

Their full orbits form a rational dual basis, so \(A\) is an invertible
\(K\)-linear map from \(L\otimes\mathbb Q\) to \(K^r\). The source
bounds are

\[
 \|v_i\|_{G^{-1}}\le \frac{11D^2}{\sqrt\mu},\qquad
 y=A(x)\in R^r,\qquad
 |[\zeta^k]y_i|\le U_0:=121D^3\quad(q(x)\le B).           \tag{4}
\]

Here \(\lambda_D(L^*)\lambda_1(L)\le D\) gives the dual length
bound; Cauchy--Schwarz and \(\sqrt B\le11D\sqrt\mu\) give the
coefficient bound on every signed orbit reading.

Let \(P:K^r\longrightarrow L\otimes\mathbb Q\) send
\(\alpha\) to \(\sum_j\alpha_j a_j\). Its ordinary matrix is
\(P_{\mathbb Q}\). Define

\[
 C=[A(a_1)\ \cdots\ A(a_r)]\in R^{r\times r},
 \qquad \delta=\det_K C\ne0.                             \tag{5}
\]

The full primal-relative coordinates of every original word are

\[
 x=\sum_{j=1}^r\alpha_j a_j,\qquad
 \alpha=C^{-1}y,\qquad y=C\alpha.                        \tag{6}
\]

The ordinary rational matrix of the \(K\)-linear map \(C=A\circ P\)
is exactly \(A_{\mathbb Q}P_{\mathbb Q}\). Determinant compatibility
with restriction of scalars gives

\[
 |N_{K/\mathbb Q}(\delta)|
   =|\det(A_{\mathbb Q}P_{\mathbb Q})|
   \le I_0^2.                                           \tag{7}
\]

There is no extra discriminant factor: these are matrices of the same
maps in the fixed coefficient bases and the original rational basis.

For a capped word \(x\), let \(C_j(x)\) replace the \(j\)-th field
column of \(C\) by \(y=A(x)\), and put \(N_j(x)=\det_K C_j(x)\).
These are the Cramer numerators, so \(\alpha_j=N_j(x)/\delta\).
Let \(P_{j,\mathbb Q}(x)\) replace the \(j\)-th primal orbit block in
\(P_{\mathbb Q}\) by \(x,Jx,\ldots,J^{n-1}x\). It is an integral
ordinary matrix and

\[
 N_{K/\mathbb Q}(N_j(x))
       =\det\bigl(A_{\mathbb Q}P_{j,\mathbb Q}(x)\bigr).
\]

If this matrix is singular, \(N_j(x)=0\). Otherwise its replaced block
obeys the same assigned successive-minima bound as before, because

\[
 \|x\|\le\sqrt B\le a\lambda_1(L)
                    \le a\lambda_{(j-1)n+1}(L).
\]

The other orbit blocks are unchanged. The same Hadamard/Minkowski
calculation therefore bounds
\(|\det P_{j,\mathbb Q}(x)|\le I_0\). Consequently, for every capped
word and coordinate,

\[
 N_j(x)=0\quad\hbox{or}\quad
 0<|N_{K/\mathbb Q}(N_j(x))|\le I_0^2.
 \qquad I_0^2=(121D^3)^D=U_0^D.                         \tag{8}
\]

Equations (7)--(8) bound absolute norms, not the magnitudes of individual
coefficients or embeddings. The entries of \(C,\delta,N_j(x)\) can
retain the original written height. Exact field arithmetic and their
modular reduction are charged in that written length; the algorithm
does not enumerate their possible numerical coefficient values.

## 4. One dimension-only prime makes all nonzero coordinates units

Acquire a prime

\[
 p\equiv3\pmod8,\qquad p>U_0^{2r},\qquad p\le U_0^{O(r)}.
                                                               \tag{9}
\]

The effective Linnik progression construction and deterministic search
used in the original modular decoder apply unchanged. For example,
choose a power of two \(M>U_0^{2r}\), \(M\ge8\), and search the progression
\(M+3\bmod2M\). Its least positive residue is already above the required
threshold, and all its primes are \(3\bmod8\). The existing effective
bound gives polynomial numerical search in \(U_0^{2r}\).

The explicit factorization of \(X^n+1\) at this prime gives

\[
 R/pR\simeq F_+\times F_-,\qquad
 F_\pm\simeq\mathbb F_Q,\qquad Q=p^{n/2}.                 \tag{10}
\]

If an algebraic integer \(b\ne0\) vanishes in either field of (10), its
absolute norm is divisible by the corresponding prime-ideal norm
\(p^{n/2}\). But

\[
                    p^{n/2}>U_0^{rn}=U_0^D.             \tag{11}
\]

Apply (7)--(8) to \(\delta\) and every nonzero \(N_i(x)\).
None can vanish in either field. Thus \(\delta\) is a unit in both
fields, all the \(\alpha_i(x)\) are defined there, and every nonzero
relative coordinate of every capped word is a unit in both fields.
This norm argument replaces the coefficient-bound unit test of the
original modular decoder. Its root and CRT procedures require only
these unit properties and \(p\equiv3\pmod8\), so apply unchanged.
Also \(p>U_0^2>2U_0\), as needed for final bounded integer lifting.

There is no restriction on the original lattice index or the rational
denominators of \(G\) or \(A^{-1}\) at \(p\). The latter inverse is
applied over \(\mathbb Q\) after bounded integer lifting.

The dimension dependence is explicit:

\[
 \log p=O(r\log(2D)),\qquad
 p=D^{O(r)}.                                           \tag{12}
\]

The prime is polynomial in \(D\) for fixed \(r\), and quasipolynomial
for polylogarithmic \(r\). Choosing it from the bound (9), rather than
from the particular entries of \(C\), makes it independent of the
auxiliary dual frame.

## 5. Exact decoding of supplied relative-coordinate power tags

Fix a nonzero coordinate pivot \(j\in\{1,\ldots,r\}\), let \(h\ge0\)
be written in binary, and write \(e=2^h\) symbolically. The supplied
modular tuple has the intended form

\[
 Z_i=\alpha_j^{e-1}\alpha_i\in R/pR,\qquad
 Z_j=\alpha_j^e.                                       \tag{13}
\]

False tuples are allowed. Reject a tuple whose pivot vanishes in either
field of (10). Otherwise use the exact root procedure from
[the modular decoder](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md):
the two-primary subgroup of each \(F_\pm^\times\) has size \(2n\),
and its odd complement admits unique inversion of the \(2^h\)-power
map. The complete root list of \(T^{2^h}=Z_j\) therefore has at most
\(2n\) elements per field and at most \(4n^2\) CRT pairs \(\tau\).

For each such common root set

\[
 \widehat\alpha_i=Z_i\tau/Z_j,\qquad
 \widehat y=C\widehat\alpha\quad\text{in }R/pR.           \tag{14}
\]

Center every scalar power-basis coefficient of \(\widehat y\) modulo
\(p\), and reject unless its magnitude is at most \(U_0\).
Since \(p>2U_0\), a genuine capped \(y\) has exactly this lift.
Apply \(A^{-1}\) to the lifted integer tuple and test

\[
 x\in L,\qquad x\ne0,\qquad q(x)\le B.                  \tag{15}
\]

Also check that the relative coordinates of the accepted word have
the supplied tag (13) modulo \(p\). This check uses field arithmetic
with exponents reduced modulo \(Q-1\); it does not construct any
characteristic-zero power. The full primal frame spans the original
rational space, so no separate proper-span condition is needed.

Every genuine capped word with \(\alpha_j\ne0\) is recovered: its
pivot is a unit in both fields by (11), the true pivot root occurs,
and (14) restores its original bounded reading tuple. Conversely
every accepted output is an original capped word having exactly the
tested modular tag. Each supplied tuple has at most \(4n^2\) accepted
preimages for a named pivot. Trying all \(r\) pivots covers every
nonzero capped word whose tag is supplied.

The cases \(h=0\), and an odd complement of order one, are covered by
the cited root procedure. The exponent \(2^h\bmod(Q-1)\), or its
odd-part version in that procedure, is computed by integer modular
exponentiation with binary exponent \(h\). The per-tuple cost is

\[
 \operatorname{poly}\bigl(D,r,\log p,\,
                    1+\log(h+1),\beta\bigr),              \tag{16}
\]

with fixed exponent on the written bit length \(\beta\) of the original
input and acquired data. There is no numerical dependence on \(e\).
Exact construction of \(C,\delta\), original-coordinate linear algebra,
and all scalar denominator sizes are included in the written-data
charge; the field powers in (13) are never expanded over \(\mathbb Q\).

## 6. Characteristic-zero tensor ranks survive at the acquired prime

The coordinates \(\alpha_i\) need not be integral. This does not require
a new bad-prime hypothesis. Put \(d_\delta=N_{K/\mathbb Q}(\delta)\).
The adjugate of the integral multiplication matrix of \(\delta\)
shows that

\[
       \delta^{-1}\in d_\delta^{-1}R,\qquad
       \alpha_i\in R[1/d_\delta].
                                                               \tag{17}
\]

The prime construction proves \(p\nmid d_\delta\). For the
characteristic-zero tuple in (13), every scalar coefficient belongs to
\(\mathbb Z[1/d_\delta]\); a common denominator divides
\(d_\delta^e\). This is a proof of local integrality, not an instruction
to write that enormous denominator.

Order the \(nr=D\) scalar coefficients by relative coordinate and then
power-basis index, pad with zeros to length \(2^\ell\), where
\(\ell=\lceil\log_2 D\rceil\), and use the specified binary order.
If an unfolding has rank at most \(b\) over \(\mathbb Q\), all its
\((b+1)\)-square minors vanish in \(\mathbb Z[1/d_\delta]\).
Reduction modulo \(p\) preserves that vanishing. Consequently

\[
 \operatorname{rank}_{\mathbb F_p}
       \operatorname{Unfold}_k(Z\bmod p)
 \le
 \operatorname{rank}_{\mathbb Q}\operatorname{Unfold}_k(Z)
 \quad(1\le k<\ell).                                   \tag{18}
\]

Unknown characteristic-zero tensor cores may have bad denominators or
large cancellations. Only the entries of the final tensor are reduced;
the localization argument prices their defined reduction without
constructing those cores or any huge power.

## 7. The acquired tensor bank and its full rank dependence

For a requested bound \(b\ge1\), enumerate all finite-field binary
tensor-train cores of bond dimensions

\[
 d_k=\min(b,2^k,2^{\ell-k}),\qquad d_0=d_\ell=1.
\]

There are at most \(2\ell b^2\) scalar core entries, so at most
\(p^{2\ell b^2}\) assignments. Evaluate their scalar arrays, reject
nonzero padding, and apply the decoder above to all \(r\) pivots.
Base-field tensor-train factorization proves that these assignments
contain every array of the stated unfolding ranks; this is the already
priced construction in
[all-prime tensor-rank readout](ALL_PRIME_TENSOR_RANK_READOUT.md).

After the separately charged source calls, the resulting bound is

\[
 D^{O(r)}
 +r\,p^{O(b^2\log D)}
       \operatorname{poly}\bigl(D,r,b,\log p,\,
                       1+\log(h+1),\beta\bigr).          \tag{19}
\]

For fixed or polylogarithmic \(r,b\), this is quasipolynomial in
dimension times a fixed polynomial in original written bits. Prime
search pays its numerical \(D^{O(r)}\) cost. The source calls retain
their independently stated quasipolynomial rank/degree cost and
amplified failure convention. All subsequent steps are deterministic
on a successful source preparation.

This search recovers precisely the original capped words whose
relative-coordinate tag has the modular rank bound for at least one
tried pivot, allowing repetitions. In particular (18) covers every
such word having the characteristic-zero rank bound. It does not
claim that all capped words satisfy either bound.

There is also a completely input-derived finite schedule. For fixed
integer \(c\ge1\), put
\(s=\lceil\log_2(2D)\rceil\), \(b=s^c\), and \(H=2^{s^c}\).
Try every \(0\le h<H\), every permutation of the \(\ell\) binary
positions, and every pivot. Pad before permuting, and undo the
permutation before checking padding and decoding. These are \(\ell!\)
bit-position orders, not arbitrary permutations of the \(D\)
coefficients. The total scheduled cost is

\[
 D^{O(r)}
 +H\,\ell!\,r\,p^{O(b^2\ell)}
     \operatorname{poly}(D,r,b,\log p,\log H,\beta).
                                                               \tag{20}
\]

For polylogarithmic \(r\) this is still quasipolynomial. The frame and
prime are acquired only once. The schedule covers exactly its union
of modular-rank strata and, by (18), the corresponding union of
characteristic-zero strata. It neither searches every binary \(h\)
nor proves that all distinct dyadic-power maps have appeared.

The known first incumbent is always covered. In the acquired primal
frame, \(a_1\) has relative vector \(e_1\). At pivot \(j=1\), (13)
is again \(e_1\) for every \(h\). Its padded scalar coefficient tensor
has a single nonzero entry and hence rank one across every cut and
bit-position order. The search therefore has a guaranteed verified
output of energy at most \(B\). This does not guarantee an improvement
over that incumbent.

## 8. What the normalization removes, and what remains

For fixed \(a_1,\ldots,a_r\), the coordinates \(\alpha\) are defined
by \(x=\sum_j\alpha_j a_j\). Replacing the auxiliary dual frame by any
other acquired dual orbit frame satisfying the source bounds replaces
\(C\) but leaves this equation, and hence \(\alpha\), unchanged.
The dimension-only prime choice is unchanged as well.
Thus the tensor condition now refers to the same relative-coordinate
residue tuple regardless of that auxiliary dual-frame choice.

The bound is compatible with arbitrary invariant rational metrics,
nonfree modules, and the full original module rank. Original membership,
original energy, and original-coordinate witnesses remain explicit.
There is no optimization in a powered lattice and no assumption that
its shortest vectors are powers of original minima.

The remaining coverage question is now stated in the acquired primal
coordinates: does an affordable input-derived choice or bank of primal
frames and corrections guarantee that at least one global minimum has
small scalar tensor-train ranks at a scheduled tag and ordering?
The approximation and orbit-index bounds alone do not prove this.
Changing from an arbitrary dual frame to a primal-relative frame does
not establish robustness under every allowed primal frame.

Alternatively a successful global method could use a different
minimum-preserving contraction, a short agreement derivation, or a
compact full-support acceptance tensor with priced acquisition.
No such alternatives are excluded by this note. If a covered stratum
contains a global minimum, the least verified output energy is that
minimum; absent this coverage guarantee, the construction gives a
verified incumbent and complete readout only of its stated strata.
