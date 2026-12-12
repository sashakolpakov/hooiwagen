There is an exact reduction of the primitive affine objective to a
determinant objective on rank-one graph submodules, increasing ring rank
by one. It accommodates arbitrary invariant integral metrics and nonfree
modules. The determinant optimizer needed at its end is not yet supplied
by the published canonical-filtration theorem.

For the original layer objective \(q(\pi^j(\delta+\pi z))\), apply the
construction to \(q_j(x)=q(\pi^j x)\). In basis coordinates its Gram
matrix is \((\Pi^j)^{\mathsf T}G\Pi^j\), with \(\Pi=I-J\); its action
is still \(J\). Injectivity of \(\Pi\) preserves positive definiteness,
and commutation with \(J\) preserves invariance. The layer indices in
[PRIMITIVE_COSET.md](PRIMITIVE_COSET.md) are polynomially bounded, so
forming these matrices has polynomial bit cost. Below \(q\) may
therefore denote any of these layer metrics.

Let \(R=\mathbb Z[\zeta_{2n}]\), let \(b\) be the integral invariant
bilinear form on \(L\), and define
\[
h(x,y)=\sum_{a=0}^{n-1}b(x,J^a y)\zeta^a,\qquad
\sigma_x=h(x,x),\qquad q(x)=b(x,x).
\]
Then \(h\) is an \(R\)-valued Hermitian form, linear in its first
argument, with normalized trace \(b\). For \(x\ne0\), \(\sigma_x\) is
totally positive: its multiplication matrix is the positive Gram matrix
of \(x,Jx,\ldots,J^{n-1}x\). For \(x=0\) it is zero. In particular its
embedding values \(a_1,\ldots,a_n\) satisfy
\[
a_i\ge0,\qquad \sum_i a_i=nq(x).
\tag{1}
\]

**The exact threshold.** Given an integer \(B\ge1\), put
\[
S=nB,\qquad \tau=4S^2,\qquad
T_B=\tau^{\,n-1}(\tau+nB+1).
\]
Then
\[
\boxed{\quad q(x)\le B\quad\Longleftrightarrow\quad
              N_{K/\mathbb Q}(\tau+\sigma_x)<T_B.\quad}
\tag{2}
\]
All these numbers have polynomial bit length in the original input:
\(\log\tau=O(\log n+\log B)\) and
\(\log T_B=O(n(\log n+\log B))\).

Here is a proof with an explicit error bound. Let \(A=\sum_i a_i\).
For \(a_i\ge0\), expansion into elementary symmetric functions gives
\[
\prod_i(\tau+a_i)=\tau^n+A\tau^{n-1}+R,\qquad R\ge0.
\]
If \(A\le S\), then each degree-\(k\) elementary symmetric function is
at most \(A^k\), so, using \(\tau\ge2S\),
\[
0\le \frac{R}{\tau^{n-1}}
 \le\sum_{k=2}^{n}\frac{S^k}{\tau^{k-1}}
 \le\frac{2S^2}{\tau}=\frac12<1.
\tag{3}
\]
For \(q(x)\le B\), equations (1)--(3) prove the strict upper inequality
in (2). If \(q(x)>B\), integrality gives \(A\ge n(B+1)\), and
\[
\prod_i(\tau+a_i)\ge\tau^{n-1}(\tau+nB+n)\ge T_B.
\]
This proves (2) without enumerating possible correlations.

**A graph submodule over the same ring.** Let
\(\pi=1-\zeta\) and fix a nonzero primitive residue representative
\(\delta\in L\). Form the module of rank \(r+1\)
\[
E_\delta=\{(x,t)\in L\oplus R:\ x-\delta t\in\pi L\},
\]
with Hermitian form
\[
h_\tau((x,t),(y,u))=h(x,y)+\tau t\bar u.
\tag{4}
\]
It is integral and totally positive. For every
\(v\in\delta+\pi L\), the graph
\[
N_v=R(v,1)\subseteq E_\delta
\]
is saturated and its projection onto the last \(R\)-coordinate is an
isomorphism. Conversely every rank-one submodule with this projection
property has a unique generator \((v,1)\), with
\(v\in\delta+\pi L\). Saturation follows also from
\(E_\delta/N_v\simeq\pi L\), by the map \((x,t)\mapsto x-tv\).
Thus neither freeness of \(L\) nor a unit-generator condition on \(v\)
is required.

The Gram determinant of \(N_v\), on the basis
\((v,1),\zeta(v,1),\ldots,\zeta^{n-1}(v,1)\), is
\[
\det\operatorname{Gram}(N_v)=N_{K/\mathbb Q}(\tau+\sigma_v).
\tag{5}
\]
The bounded primitive task is therefore exactly:
\[
\exists N\subset E_\delta:\quad
\begin{cases}
\operatorname{rank}_R N=1,\\
N\longrightarrow R\text{ by last projection is an isomorphism},\\
\det\operatorname{Gram}(N)<T_B.
\end{cases}
\tag{6}
\]
Given such \(N\) by an integral basis, its generator with last coordinate
one is recovered by an integer linear solve, not a shortest-generator
oracle. Checking the projection property and the final energy is
polynomial-time.

For the unrestricted affine minimum, take \(U=q(\delta)\) and choose
\(\tau=4(nU)^2\). The same determinant orders all distinct energies at
most \(U\) in their correct order, and no point of energy above \(U\)
beats the point \(\delta\). Consequently minimizing (5) over the
admissible graph submodules also solves the exact affine minimum.

**Explicit input matrices.** Let \(\Pi=I-J\), let \(J_0\) be the degree-\(n\)
coefficient shift, and let
\[
V_\delta=(\delta,J\delta,\ldots,J^{n-1}\delta).
\]
In coordinates \((z,t)\mapsto(\Pi z+V_\delta t,t)\), the input is
\[
G_E=
\begin{pmatrix}
\Pi^{\mathsf T}G\Pi&\Pi^{\mathsf T}GV_\delta\\
V_\delta^{\mathsf T}G\Pi&V_\delta^{\mathsf T}GV_\delta+\tau I_n
\end{pmatrix},
\qquad J_E=\operatorname{diag}(J,J_0).
\tag{7}
\]
The identity \(JV_\delta=V_\delta J_0\) verifies the scalar action.
These are valid original-type inputs at ring rank \(r+1\), with
polynomial description length. A graph point has coordinates \((z,1)\)
exactly when \(v=\delta+\Pi z\).

**What still needs an algorithm.** Equation (6) is a constrained
rank-one determinant problem. A nonzero last projection is essential.
It is not the unconstrained dense-submodule problem solved by the
published canonical filtration. For example, for standard \(L=R\),
\[
\det\operatorname{Gram}(E_\delta)=4\tau^n,\qquad
\operatorname{nd}(E_\delta)=(4\tau^n)^{1/(4n)},
\]
whereas every admissible graph has normalized determinant at least
\(\sqrt\tau\). For our \(\tau\) and \(n\ge2\), the latter exceeds
\(\operatorname{nd}(E_\delta)\); none of those graphs is destabilizing.
Thus invoking the published densest-line theorem without enforcing the
projection condition would not implement (6).

In ring rank one, changing \(\tau>0\) in (4) cannot make an admissible
graph destabilizing, for any metric. Indeed put
\(i_v=[L:Rv]\ge1\), so \(N(\sigma_v)=\det(G)i_v^2\).
The pointwise inequality \((\tau+a)^2\ge4\tau a\) gives
\[
\Delta(N_v)^2=N(\tau+\sigma_v)^2
 \ge4^n\tau^n\det(G)i_v^2
 =4^{n-1}i_v^2\Delta(E_\delta)>\Delta(E_\delta)
 \qquad(n\ge2).
\tag{7a}
\]
Since the two ranks are \(n\) and \(2n\), this says
\(\operatorname{nd}(N_v)>\operatorname{nd}(E_\delta)\).
Thus a relative optimizer is needed even if the offset is allowed to
vary. The finite-product inequality used here is already proved as
`IntegralMixing.product_sum_square`; (7a) is its rank-one number-field
application, not a lower bound for other algorithmic constructions.

This reduction gives a full-scope determinant formulation to investigate
with the new tools. It does not assert a quasipolynomial optimizer for
(6), an efficient low-temperature sampler, or the full exact-SVP theorem.

**Removing the explicit rank and projection-isomorphism constraints.**
The invariant integral module structure itself supplies the necessary
determinant gap, for every input \(L\).
Write
\[
M=\ker(E_\delta\longrightarrow R)=\pi L\times\{0\},
\qquad \Delta(W)=\det\operatorname{Gram}(W),\quad \Delta(0)=1.
\]
Then (6) has the equivalent, simpler form
\[
\boxed{\quad\exists\text{ an }R\text{-submodule }W\subseteq E_\delta:
        \quad W\not\subseteq M,\qquad \Delta(W)<T_B.\quad}
\tag{8}
\]
In particular there is no need to test freeness, rank one or unit
generation during the optimization. All three follow from the
determinant bound. The condition \(W\not\subseteq M\) remains essential.

Here is the proof. First every nonzero \(R\)-submodule
\(K\subseteq\pi L\) satisfies
\[
\Delta(K)\ge2.\tag{9}
\]
Indeed its positive Gram determinant is an integer. If it were one,
its inverse Gram matrix would be integral. The orthogonal projection
\(P\) onto \(K_{\mathbb R}\) would therefore satisfy \(P(L)=K\).
Both \(K_{\mathbb R}\) and its orthogonal complement are \(J\)-stable,
so \(PJ=JP\). Applying \(P\) to \(K\subseteq\pi L\) gives
\[
K=P(K)\subseteq P(\pi L)=\pi P(L)=\pi K.
\]
The reverse inclusion holds because \(K\) is an \(R\)-submodule.
But \([K:\pi K]=2^{\operatorname{rank}_R K}>1\), a contradiction.
This argument needs no freeness or ordinary indecomposability assumption.
Equivalently, \(\pi K=K\) and \(\pi^nK\subseteq2K\) would imply
\(K=2K\), contradicting the existence of a nonzero vector of least
positive integral energy in \(K\). This second contradiction avoids
computing the index.

For \(W\not\subseteq M\), let \(\mathfrak a\subseteq R\) be its
nonzero projection ideal and put \(K=W\cap M\). The exact sequence of
free abelian groups
\[
0\longrightarrow K\longrightarrow W\longrightarrow\mathfrak a
\longrightarrow0
\]
gives the determinant product formula, using the quotient metric on
\(\mathfrak a\). For a fixed last coordinate \(t\), minimization over
the real span of \(K\) leaves squared norm at least
\(\tau\|t\|_{\mathrm{coeff}}^2\), by (4). Consequently
\[
\Delta(W)\ge\Delta(K)\,\tau^n N(\mathfrak a)^2.\tag{10}
\]
Here \(N(\mathfrak a)=[R:\mathfrak a]\) is a positive integer; no
principality assumption occurs. Our choice of offset gives
\[
\tau^n<T_B<2\tau^n.\tag{11}
\]
Equations (9)--(11) imply \(K=0\); otherwise
\(\Delta(W)\ge2\tau^n\). They also imply
\(N(\mathfrak a)=1\); otherwise
\(\Delta(W)\ge4\tau^n\). Thus the last projection is an
isomorphism \(W\simeq R\). Its unique preimage of one is
\((v,1)\), and (2) recovers exactly the original affine answer.
The converse takes \(W=N_v\).

It is enough to optimize over saturated submodules: saturation
preserves the nonzero projection and decreases the Gram determinant
by the square of its index. A submodule satisfying (8) is already a
saturated graph by the preceding proof. This yields a polynomial-time
reduction on the full input class to relative minimum-determinant search
with one known forbidden kernel,
at ring rank \(r+1\) and polynomial bit length. The published
canonical filtration minimizes an unconstrained normalized
determinant; it does not supply this relative optimizer. Thus (8)
sharpens the remaining task rather than completing its algorithm.

More precisely, a sufficient new algorithmic theorem is a uniform
quasipolynomial quantum search algorithm for (8), on these explicit
lifted inputs and their supplied kernels. For the exact-SVP reduction,
success need only be guaranteed on promised inputs
\(\lambda_1(M)^2>B\) that have a certificate; all returned vectors
are checked even on other inputs. Thus the new search theorem may
exploit the original primitive kernel-gap promise. Equivalence (8)
itself holds without the promise. A returned submodule is
converted to a vector by taking the preimage of one. The final checks
\(v-\delta\in\pi L\) and \(q(v)\le B\) are exact integer linear
algebra, so false certificates are rejected. A short vector has
polynomial coordinate bit length: if \(G\) is positive integral of
dimension \(D\), then
\[
\lambda_{\min}(G)\ge(D\max_{ij}|G_{ij}|)^{-(D-1)},
\qquad \|v\|_2^2\le B/\lambda_{\min}(G).
\]
The same holds for the orbit basis of its graph, using the given
integer action. Thus certificate size introduces no hidden
exponential description-length cost. The primitive reduction in
[PRIMITIVE_COSET.md](PRIMITIVE_COSET.md) would then finish full exact
SVP with polynomially many calls and the usual success amplification.
The quasipolynomial search theorem for (8) itself is still missing.

The [relative-search scope calculation](RELATIVE_DETERMINANT_BOUNDARY.md)
now shows why this theorem should retain the explicit ramified inputs
and their promise. Arbitrary principal-ideal CVP reduces to a broader
relative Gram-determinant search at ring rank two, by the same graph
construction with a doubled integral metric. Combined with the cited
principal-ideal CVP hardness theorem, that generic extension is NP-hard.
The reduction does not preserve the fixed target class
\(\delta\in\pi^{-1}M\setminus M\), or the primitive kernel gap.
It neither gives hardness for our promised task nor disproves the
quasipolynomial quantum existence objective.

One should not obtain that theorem merely by adding a flag weight to
the canonical-filtration degree. For example set
\[
\rho(W)=\operatorname{rank}_R\operatorname{pr}(W)\in\{0,1\},\qquad
F(W)=-\tfrac12\log\Delta(W)+\tfrac12\log T_B\,\rho(W).
\tag{12}
\]
The desired decision is exactly \(\max_W F(W)>0\), with \(F(0)=0\).
But this score is not a supermodular degree function. On any yes
instance, both \(N_v\) and \(N_{-v}\) have positive score: they belong
to the same primitive residue because \(2L\subseteq\pi L\).
Their intersection is zero, whereas their sum has a nonzero kernel
and, by (9)--(11), negative score. Hence
\[
F(N_v)+F(N_{-v})>F(N_v+N_{-v})+F(N_v\cap N_{-v}).
\]
The same holds for the saturated sum. This excludes using (12) as
an ordinary supermodular slope degree; it does not exclude an
efficient relative search algorithm or quantum sampler. Such an
algorithm needs a new search mechanism in addition to the published
canonical filtration.

**Comparison with generic determinant algorithms.** Here a rank-one
\(R\)-graph has integer rank \(K=n\) in ambient integer dimension
\(N=(r+1)n\). The generic
[Dadush--Micciancio determinant algorithm](https://homepages.cwi.nl/~dadush/papers/min-det.pdf)
has work \(K^{O(KN)}\), so its small-\(K\) statement does not refer to
fixed ring rank. Likewise the
[Hamiltonian formulation of Barberà-Rodríguez et al.](https://arxiv.org/abs/2309.16256v2)
gives polynomial qubit bounds but a stated running-time exponent
\(5KN\log N/2\), not quasipolynomial work in our parameters. These
generic results also do not by themselves enforce the relative
kernel condition. A polynomial-size Hamiltonian encoding therefore
does not fill the search theorem above.

**Checks.** [TraceNormLift.lean](../formalization/TraceNormLift.lean) proves the
finite-product threshold, its determinant window (11), and the integer
gap used after (10). [GraphModule.lean](../formalization/GraphModule.lean) proves
the affine-module construction and the classification of submodules
whose last projection is bijective, over an arbitrary commutative
ring and an arbitrary module. Both files pass Lean with warnings as
errors; the audited theorems use only `propext`, `Classical.choice` and
`Quot.sound`.
[UnimodularProjection.lean](../references/UnimodularProjection.lean)
also proves the integral orthogonal projection from an invertible Gram
matrix, its equivariance, transfer of surjectivity to the summand, and
the earlier indecomposable-lattice determinant corollary. These five
theorems pass separately on the published project's
Lean 4.34.1/mathlib setup, with the same three standard axioms and
warnings as errors; the published tracked sources are not modified.
To replay these five proofs, run `lake env lean --root=../..
-DwarningAsError=true ../../UnimodularProjection.lean` from
`research_sources/formal-math/lattices`.
[RamifiedSurjectivity.lean](../formalization/RamifiedSurjectivity.lean) proves that
\(1-J\) is not surjective under the dyadic relation and a nonzero
positive integral energy; it reuses the checked ramified-power and
well-ordering lemmas. Number-field embeddings, the determinant-product
bound (10) and the assembled graph-module instantiations are mathematical
proofs above, rather than asserted completed Lean instantiations.
[RamifiedGramGap.lean](../references/RamifiedGramGap.lean) assembles
the universal kernel gap (9) in integer coordinates: from an invariant
basis matrix \(S\), its restricted action \(A\), and
\(S=(I-J)B\), it proves that a positive Gram determinant is at least
two. Its parity proof excludes a right inverse of \(I-A\), using
\((I-A)^{2^k}\in2M(\mathbb Z)\); it requires neither an index formula
nor ordinary indecomposability. The reproducible driver is
`python3 research_sources/check_ramified_gap.py`, which builds separate
Lean 4.34.1 objects and audits their dependencies.
[trace_norm_lift.py](../code/experiments/trace_norm_lift.py) checks (2), (5) and
(7) over integers on free, rank-two and nonfree examples, on both sides
of the threshold.
