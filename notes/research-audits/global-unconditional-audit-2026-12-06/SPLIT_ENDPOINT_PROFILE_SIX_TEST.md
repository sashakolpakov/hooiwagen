# An exact profile-six test on the two acquired split endpoints

Given an acquired orthogonal split quadratic algebra on an integral
binary dyadic module, one can decide whether either of its two actual
endpoint lattices contains a word of **constant Hermitian profile six**.
The test uses at most **two deterministic polynomial-time
prescribed-generator calls in total**, one per endpoint, and returns an
original-coordinate word whenever it succeeds. Nonprincipal endpoint
ideals are included. The acquisition cost of the split algebra is charged
separately.

This specializes the existing [unary profile allocation
procedure](UNARY_PROFILE_ALLOCATION_BOUND.md) and the explicit
[profile-six relation readout, equation (32)](BALANCED_TENSOR_WEAK_WORD_READOUT.md#a-supplied-binary-relation-has-a-polynomial-profile-six-readout).
That readout already proves at most two allocations per line. Here their
explicit norm-one equivalence reduces them to one call, and the two
already acquired endpoints provide a complete, unconditional test of
those endpoints. No new prescribed-generator algorithm or whole-lattice
minimum-coverage theorem is asserted.

Root, proof auditor, Socratic peer and as-of auditor completed full
saved-text review and returned PASS. No mathematical program, source call,
experiment, import, build or replay was executed.

## 1. Exact endpoint input and the value ideal

Let \(n\geq4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\),
\(R=\mathcal O_K\), and let \(L\) be an integral marked projective
\(R\)-module of rank two with positive Hermitian form \(H\). Suppose
an adjoint-stable algebra \(E=K\times K\subset\operatorname{End}_K(KL)\)
has been acquired. Its two idempotents determine orthogonal \(K\)-lines
\(\ell_1,\ell_2\). Compute the **saturated intersections**
\[
 N_i=L\cap\ell_i,
 \qquad N_i\simeq I_i,
 \qquad H_i(x,x)=h_i x\bar x,\quad h_i\gg0.                 \tag{1}
\]
Integer normal forms and field linear algebra acquire these fractional
ideal charts, their positive scalars, and their exact maps back to the
original words. The lines need not be free over \(R\). This is a test
on the intersections, not on enlarged projected-image lattices.

Fix one endpoint and write its data as \((I,h)\). Marked integrality
and self-duality of the coefficient trace pairing on \(R\) imply
\[
 A=hI\bar I\subseteq R.                                  \tag{2}
\]
Indeed, all \(\operatorname{av}_K(hx\bar y a)\), for \(x,y\in I\)
and \(a\in R\), are integers. Thus every \(hx\bar y\) belongs
to \(R\). The ideal \(A\) is conjugation-stable and invertible,
because \(R\) is the maximal order. Neither ordinary unimodularity
nor freeness is needed for (1)--(2) or the endpoint test itself.

For a desired \(v\in I\) with \(hv\bar v=6\), put
\[
 T=(6)A^{-1},\qquad J=(v)I^{-1}.
 \quad J\subseteq R,\qquad J\bar J=T.                    \tag{3}
\]
Reject if \(T\) is not integral. Otherwise \(A\subseteq R\)
implies \((6)\subseteq T\subseteq R\), so \(T\) divides \(6R\).
All its prime support is therefore explicitly known.

## 2. Forced dyadic allocation and two equivalent odd allocations

There is one prime \(\mathfrak p_2=(1-\zeta_{2n})\) above two,
fixed by conjugation, with \((2)=\mathfrak p_2^n\). Write
\(e=v_{\mathfrak p_2}(T)\), where \(0\leq e\leq n\).
If \(e\) is odd, (3) is impossible. Otherwise the dyadic part
of \(J\) is forced to be \(\mathfrak p_2^{e/2}\).

For \(n\geq4\), the order of \(3\) modulo \(2n\) is \(n/2\),
and \(-1\notin\langle3\rangle\). Hence exactly two conjugate
primes \(\mathfrak p_+,\mathfrak p_-\) lie above three, each of
absolute norm \(3^{n/2}\). They can be acquired directly from
\[
 X^{n/2}+X^{n/4}-1,\qquad X^{n/2}-X^{n/4}-1
 \quad\text{over }\mathbb F_3.                           \tag{4}
\]
These are the two irreducible reciprocal factors of \(X^n+1\).
Their product is \(X^n-3X^{n/2}+1\), which reduces to \(X^n+1\).
Thus no general integer-factorization oracle is hidden here.

More particularly, let \(\vartheta=\sqrt{-2}=i\sqrt2\in R\),
using the fixed degree-four dyadic subfield, and put
\[
 \rho_+=1+\vartheta,\quad \rho_-=1-\vartheta,\quad
 \rho_+\rho_-=3,\quad \bar\rho_+=\rho_- .                 \tag{5}
\]
Their absolute norms are \(3^{n/2}\), and their ideals are
coprime above three: a common prime would contain both 2 and 3.
Consequently, after labeling, \((\rho_\pm)=\mathfrak p_\pm\).
This is an explicit principality statement about these two primes,
not an assumption that arbitrary dyadic ideal classes are trivial.

Conjugation stability of \(T\) forces its two odd exponents to
be equal to a common \(t\in\{0,1\}\). All possibilities are
\[
 T=\mathfrak p_2^e(\mathfrak p_+\mathfrak p_-)^t,
 \qquad
 J=\mathfrak p_2^{e/2}\mathfrak p_+^a\mathfrak p_-^{t-a},
 \quad a=0,\ldots,t.                                   \tag{6}
\]
When \(t=0\), there is one allocation. When \(t=1\), the two
allocations differ by the principal multiplier
\[
 c=\rho_-/\rho_+,\qquad c\bar c=1.                       \tag{7}
\]
Multiplication by \(c\) carries \(I\mathfrak p_2^{e/2}\mathfrak p_+\)
onto \(I\mathfrak p_2^{e/2}\mathfrak p_-\), preserving the prescribed
norm. Thus either allocation has a prescribed generator if and only
if the other does. It suffices to keep either one.

## 3. One prescribed-generator call per endpoint

For the retained allocation set
\[
 B=IJ,\qquad w=6/h.
 \qquad B\bar B=wR,\qquad w\gg0.                        \tag{8}
\]
Apply [Lenstra--Silverberg, *Testing isomorphism of lattices over
CM-orders*, Theorem 1.3](https://arxiv.org/pdf/1706.07373).
Under exactly (8), their deterministic polynomial-time algorithm
decides and constructs a generator \(v\) with \(B=Rv\) and
\(v\bar v=w\). Since \(J\) is integral, \(B\subseteq I\);
every returned generator is an endpoint word with original
Hermitian profile six. Recover its original integer coordinates
and verify membership and \(H(v,v)=6\) exactly.

Conversely, every profile-six endpoint word defines an allocation
in (6). If it uses the discarded allocation, (7) transports it to
the retained one. Thus rejection of that one prescribed-generator
call certifies absence on this endpoint. Running this on both
lines uses at most two calls and decides their union completely.

All ideal products, inverses, valuations at the three explicitly
known primes, normal forms and coordinate maps have polynomial
cost in \(n\) and the written original/endpoint data, with a fixed
bit exponent. The dyadic exponent is at most \(n\); the odd
exponents are at most one. There is no conductor enumeration or
exponential allocation box. Acquiring the split algebra and its
input presentation retains its separately stated source cost.

## 4. A successful endpoint supplies a short actual order-line word

Now retain the unimodular setting of the canonical-order route.
Let \(O=E\cap\operatorname{End}_{\mathbb Z}(L)\) be the actual
multiplier order and
\[
 P(a)=a-\tfrac12\operatorname{Tr}_{E/K}(a),\quad
 M=P(O),\quad H_M(t,u)=2\operatorname{Tr}_{E/K}(tu^\dagger).
                                                               \tag{9}
\]
If an endpoint vector \(v\) has constant profile \(k\), its
rank-one Hermitian operator
\[
 B_v(x)=H(x,v)v
\]
preserves \(L\) by marked integrality. It is diagonal in the
acquired orthogonal pair, with eigenvalues \(k,0\); hence
\(B_v\in O\). Its centered part is a nonzero actual image word
\[
 t=P(B_v)\in M,\qquad
 H_M(t,t)=2\bigl((k/2)^2+(-k/2)^2\bigr)=k^2.             \tag{10}
\]
In particular a successful test above constructs \(q_M(t)=36\).
This is an explicit cap for the already priced
[phase-one order-line processor](TRACE_PROFILE_CODIFFERENT_MENU.md#a-short-discriminant-line-word-would-compress-the-value-menu).
The direct endpoint test is stronger for this particular query:
it has already returned the original profile-six word.

No such conclusion is asserted here for a profile-six word mixing
both endpoints: its rank-one operator need not lie in the acquired
diagonal algebra. The remaining positive split query can therefore
be restricted to mixed-site words after both endpoint tests fail.
This does not decide that mixed query, a nonsplit query, or exact
SVP for arbitrary original input. Constant profile six is distinct
from average energy six; returning this word certifies a shortest
vector only when an independent lower bound excludes smaller energy.

## 5. Prior credit and resulting scope

The ideal-allocation equivalence and prescribed-generator endpoint
are existing results, not new recognition oracles. The two-allocation
profile-six case is already explicit in the linked balanced-tensor
note. The low-degree origin of the primes above three is also part
of [bounded-profile descent](../../BOUNDED_PROFILE_DESCENT.md#an-additional-restriction-at-squared-length-three).
Equations (5)--(7) make the elementary isometry between those two
allocations explicit. The present composition applies that existing
arithmetic directly to an acquired split pair and records the
centered actual-order consequence (10).

The [small-order-line counterfamily](CANONICAL_ORDER_LINE_SHORTNESS_LIMIT.md)
has no constant-profile-six word, as its Section 6 now proves. It
therefore does not contradict a theorem conditioned on a positive
profile-six query. The endpoint test settles one such positive
subcase; it supplies no shortness theorem for mixed-site witnesses.

Full saved-text reviews: root, proof auditor, Socratic peer and as-of auditor PASS.
