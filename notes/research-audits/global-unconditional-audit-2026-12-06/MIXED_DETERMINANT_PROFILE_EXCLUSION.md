# A mixed determinant tensor excludes small-conductor profiles

**Status.** The author, root agent, proof auditor and Socratic peer
completed full saved-text review and returned PASS. This is an analytic
composition; no mathematical program, experiment, verifier or build was
executed.

A same-word mixed tensor gives an additional exclusion test on the
actual split quadratic-order branch. It needs a norm-one generator of
the **product** of the two unitary endpoint ideals, not generators of
either ideal individually. In particular, both endpoint ideals may
remain nonprincipal. For a free original binary module, the required
product is its determinant line and the generator exists.

For a proper odd square conductor \(\mathfrak a=\mathfrak P^2\),
coprime to six, this test certifies absence of a constant-profile-six
word whenever
\[
                         (N\mathfrak P)^{72}\leq 2^n.
 \tag{1}
\]
It uses one prescribed-generator call and polynomial exact
postprocessing after the actual split order and its ideal presentation
have been acquired. Failed hypotheses or a failed generator test give
a decline. This is not a decision procedure for every split input,
and a constant Hermitian profile is stronger than a prescribed average
energy.

## 1. Actual order, original ideal and the determinant line

Let \(K=\mathbb Q(\zeta_{2n})\), with dyadic \(n\geq4\), and
\(R=\mathcal O_K\). Conjugation is denoted by a bar. Normalize the
coefficient metric by
\[
                  q_0(t)=\operatorname{Tr}_{K/\mathbb Q}(t\bar t)/n.
\]
Let \(L\) be an integral unimodular binary Hermitian \(R\)-lattice,
possibly given in a nonfree projective presentation. Suppose an
orthogonal split algebra has already been acquired, together with its
actual multiplier order and the exact original-lattice presentation
\[
\begin{split}
 O&=\{(a,b)\in R^2:a-b\in\mathfrak a\},\\
 I&\subset K\times K,\qquad
 H(x,x)=\beta_1x_1\bar x_1+\beta_2x_2\bar x_2,
 \quad \beta_i\gg0.
\end{split}
 \tag{2}
\]
Here \(I\) is the actual invertible \(O\)-ideal representing \(L\),
with its original membership conditions. There is no enlargement to
\(R\times R\). The exact transfer and invertibility are supplied by
[the original-module construction](QUADRATIC_SITE_MINIMUM_TRANSFER.md).
Its acquisition cost remains separate.

Set \(I_i=\operatorname{pr}_iI\). The existing split-order calculation
gives
\[
 I\cap Ke_i=\mathfrak a I_i e_i,
 \qquad \beta_i I_i\bar I_i=\mathfrak a^{-1}.
 \tag{3}
\]
Assume that \(\mathfrak a=\mathfrak P^2\) for a proper odd integral
ideal \(\mathfrak P=\bar{\mathfrak P}\). For an integer \(k\geq1\),
also assume \(\mathfrak P+kR=R\). Define the acquired unitary ideals
\[
 B_i=\mathfrak P I_i,
 \qquad \beta_i B_i\bar B_i=R,
 \qquad B=B_1B_2.
 \tag{4}
\]
As an ideal with its induced Hermitian metric,
\[
       \det_R L\simeq
       (\mathfrak a I_1I_2,\beta_1\beta_2)
       =(B,\beta_1\beta_2).
 \tag{5}
\]
This follows locally by taking the wedge of a basis of the graph order;
its determinant ideal in the two projection coordinates is
\(\mathfrak a\). Its metric is the product of the two coordinate
weights. In particular (5) is a unitary Hermitian line.

Run the deterministic prescribed-generator algorithm on (5), asking for
\[
        B=gR,
        \qquad \beta_1\beta_2g\bar g=1.
 \tag{6}
\]
The norm-ideal hypothesis is exactly (4), so the existing
[Lenstra--Silverberg interface](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md#3-one-prescribed-generator-call-per-endpoint)
applies. A successful generator is verified by ideal equality and the
field identity in (6).

For free \(L\), the underlying determinant ideal is principal. Its
positive metric on any generator is a totally positive real unit;
the dyadic positive-unit-square theorem rescales that generator to
satisfy (6). Conversely (6) makes the determinant ideal principal,
which recognizes freeness of a projective rank-two module over the
Dedekind ring \(R\). No free basis of \(L\) must be found. The
[unitary-class prior](../../DYADIC_WITTPIC_CLASS_STATES.md)
already uses this equivalence. The theorem below only needs the
verified output (6).

## 2. Exact common poles without principalizing the endpoints

Suppose \(x=(x_1,x_2)\in I\) has constant profile
\[
                       H(x,x)=k.
 \tag{7}
\]
For each coordinate define its denominator relative to its unitary
ideal by
\[
       A_i=\{a\in R:a x_i\in B_i\}.
 \tag{8}
\]
These are integral ideals containing \(\mathfrak P\), since
\(x_i\in I_i=\mathfrak P^{-1}B_i\).

We prove that \(A_1=A_2=A\ne R\). Work at a prime dividing
\(\mathfrak P\), together with its conjugate if distinct, so that
conjugation is defined on the semilocal ring. All invertible ideals
there are principal. Choose a generator \(p\) of \(\mathfrak P\)
and an invertible-ideal generator \(v=(v_1,v_2)\) of \(I\) over
\(O\). Write
\[
             x_i=v_i a_i,
             \qquad a_2-a_1\in p^2R.
 \tag{9}
\]
The local generators of \(B_i\) are \(pv_i\). Thus the relative
coordinates are \(b_i=a_i/p\), and
\(b_2-b_1\in pR\). Any negative valuation of one \(b_i\)
therefore equals that of the other. Away from \(\mathfrak P\),
both coordinates already lie in \(B_i\). This proves
\(A_1=A_2\), without any global generator of \(B_i\).

If \(A=R\), both \(a_i\) in (9) belong to \(pR\). Put
\(c_i=\beta_i v_i\bar v_i\). Equations (3) and the integrality of
\(H\) give
\[
        c_i\in\mathfrak P^{-2}R_{\rm loc},
        \qquad c_1+c_2=H(v,v)\in R_{\rm loc}.
\]
Consequently
\[
 H(x,x)=(c_1+c_2)a_1\bar a_1
                  +c_2(a_2\bar a_2-a_1\bar a_1)
                 \in\mathfrak P R_{\rm loc}.
 \tag{10}
\]
Indeed the first term has two factors of \(\mathfrak P\), and
the difference in the second has three before multiplication by
\(c_2\). This holds at every prime dividing \(\mathfrak P\).
Since the original profile is integral, (10) puts it in
\(\mathfrak P\), contradicting \(\mathfrak P+kR=R\).
Thus
\[
                1<NA\leq N\mathfrak P,
                \qquad A\text{ is odd}.
 \tag{11}
\]
Both coordinates are nonzero: a zero coordinate would have relative
denominator \(R\), forcing the excluded case. Hence the argument
also rules out endpoint words under these hypotheses; no regularity
promise on a proposed profile word was silently added.

## 3. The same-word mixed scalar and the strict bound

Use only the product generator (6) to form the hypothetical tag
\[
                           t=\frac{x_1x_2}{g}\in K^*.
 \tag{12}
\]
Locally \(g\) differs from \(p^2v_1v_2\) by a unit. Thus \(t\)
differs from \(b_1b_2\) by a unit. At any pole of the common
relative denominator, its valuation is twice that of either \(b_i\).
At all other primes it has no pole. Therefore its scalar denominator
is **exactly**
\[
            \mathfrak d(t)=A^2,
            \qquad N\mathfrak d(t)=(NA)^2>1.
 \tag{13}
\]
There is no cancellation between a pole of one factor and a zero of
the other, because the pole valuations agree. This is the useful
coupling that would be absent for two unrelated words or arbitrary
Galois products.

Let \(h_i=\beta_i x_i\bar x_i\). At every complex embedding,
\(h_i>0\) and \(h_1+h_2=k\). Equation (6) gives
\[
             t\bar t=h_1h_2,
             \qquad q_0(t)=\operatorname{av}(h_1h_2)
                           \leq k^2/4.
 \tag{14}
\]
If \((NA)^2\leq2^n\), the strict odd-denominator clause of
[the sharp denominator theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md#all-equality-cases)
gives
\[
       \frac{k^2}{4}\,2\log_2 NA
          \ \geq\ q_0(t)\log_2N\mathfrak d(t)
          \ >\ n/4.
\]
If \((NA)^2>2^n\), then \(\log_2 NA>n/2\) directly, and
\(k\geq1\) gives the same final strict inequality. In both cases,
\[
       k^2\log_2N\mathfrak P>n/2.
 \tag{15}
\]
The actual split-order discriminant has norm
\(D=(N\mathfrak a)^2=(N\mathfrak P)^4\). Hence a represented
constant profile necessarily satisfies
\[
             D^{1/n}>2^{2/k^2},
             \qquad (N\mathfrak P)^{2k^2}>2^n.
 \tag{16}
\]
For \(k=6\), the contrapositive is precisely (1). Equality in the
integer comparison is excluded by the odd-denominator strictness.

## 4. Acquisition, cost and scope

The complete negative test uses only the given original input and the
previously acquired actual split algebra:

1. Compute the actual conductor and projection ideals, and verify (3).
   Check that the conductor is a proper odd square
   \(\mathfrak P^2\), with \(\mathfrak P+kR=R\).
2. Form (4)--(5), run one prescribed-generator call, and verify (6).
3. If \((N\mathfrak P)^{2k^2}\leq2^n\), return
   **NO constant-profile-\(k\) word in the original lattice**.
   Otherwise decline.

Any failed hypothesis or failed prescribed-generator call also gives
a decline. The exact ideal-square acquisition is the already charged
polynomial quantum factorization operation of the
[split-order pretest](CANONICAL_ORDER_LINE_SHORTNESS_LIMIT.md#an-acquired-split-order-exclusion-test);
a supplied square root can instead be verified by multiplication and
HNF. Once the square root and actual order are available, all work is
deterministic polynomial in their written bit size, \(n\), and
\(\log(2k)\). The original-input bit exponent is fixed. Capped integer
powering compares against \(2^n\) without constructing an unnecessarily
large \((N\mathfrak P)^{2k^2}\) when numerical \(k\) is large.
No quotient of size \(N\mathfrak P\), polynomial value list, ideal
class group, or word set is enumerated.

In particular the algorithm never needs the unknown \(x\) or tag
\(t\): their forced properties prove the exclusion. A successful
product-line test does not change \(I\), replace either \(B_i\) by
\(R\), or remove any original membership condition. The two individual
classes can remain inverse and nontrivial. On free inputs with
\(N\mathfrak P=n^{O(1)}\), (1) eventually holds, so this excludes
constant profile six even on that nonprincipal endpoint branch.

When both endpoint ideals themselves admit norm-one generators, the
earlier test gives the stronger threshold
\((N\mathfrak P)^{2k}\leq2^n\). The present threshold is numerically
weaker for \(k>1\), but covers product-principal inputs where that
test declines. Nonprincipal determinant lines, nonsquare or dyadic
conductors, larger conductors and general nonsplit fields remain
outside this theorem. It also does not exclude nonconstant Hermitian
profiles whose average energy equals \(k\).

The new step is the combination of inverse endpoint classes in a
**same-word** degree-two tensor with the exact doubled pole ideal.
The scalar denominator theorem and the actual split gluing are prior
results. Product-line arithmetic and class-preserving reconstruction
are already present in
[Witt--Picard allocation](../../WITTPIC_ALLOCATION.md),
[class-state relations](../../DYADIC_WITTPIC_CLASS_STATES.md), and
[short Galois class relations](../../SHORT_GALOIS_CLASS_RELATIONS.md).
The latter retains the original cofactor and prescribed-generator
tests; it does not make every short Galois relation available.
[Balanced-tensor readout](BALANCED_TENSOR_WEAK_WORD_READOUT.md)
also distinguishes tensor information from an original integral word.
Here no tensor purity search is assumed: the hypothetical tag is built
from the same proposed original word, and only its impossibility is
used. The global unconditional quasipolynomial exact-SVP objective
remains unproved.
