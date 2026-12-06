# A tensor criterion at a stopped tower graph

Fix a trimmed additive directed acyclic graph with edge labels in \(V^*=\mathbb F_q^N\), a source and a sink. The mismatch is a linear map \(\sigma:V^*\to\mathbb F_q^d\) of rank \(d\). A physical word must land in a specified fiber of this map. A binary choice consists of two paths from the same vertex to the same later vertex. Several choices are *serial* if their endpoint pairs concatenate, allowing fixed paths between choices. A fixed prefix and suffix then extend all combinations to accepted paths. Their labels have the form
\[
                    y_0+\sum_{i=1}^{s}\epsilon_i v_i,
                    \qquad \epsilon_i\in\{0,1\}.
\]
We call these labels an independent cube if the \(v_i\) are linearly independent over \(\mathbb F_q\).

## What can be extracted from the input

For any positive integer \(s\), in \((2+|{\rm edges}|)^{O(s)}\operatorname{poly}(N,\log q)\) work the following search lists affine flats of dimension less than \(s\) or exhibits independent cubes of dimension \(s\) on the branches it stops. Each accepted path is accounted for by a completed flat or a stopped branch. A stopped branch supplies actual paths realizing all the alternatives in its cube, in a description with only two arms per choice.

At a recursive call start at vertex \(u\) with a known prefix-label coset \(b+W\). Initially \(W=0\). From \(u\) propagate up to two distinct residues modulo \(W\) at every vertex, with paths as witnesses. Two suffice since two distinct residues remain distinct after any fixed edge translation. If the sink has only one residue \(x+W\), return \(b+x+W\). Otherwise branch on edges \(e\) whose tail has one reachable residue and whose head \(v\) has two. Every \(u\)-to-sink path crosses such an edge when it first reaches an ambiguous vertex. Choose an actual prefix through \(e\) of label \(x_e\). All prefixes using this crossing lie in \(x_e+W\). Choose a second actual path to \(v\) with a label outside that coset, and write \(w\) for its label minus \(x_e\). Recurse at \(v\) with \(b+x_e\) and \(W+\langle w\rangle\). The enlarged coset retains every true prefix assigned to the crossing. Starting each later pair of arms at the preceding head makes all chosen pairs composable in the original graph. The new difference lies outside the old span. Thus reaching depth \(s\) proves the cube assertion. Arbitrary new suffixes may overcover the original branch.

There is a stronger guarantee about the particular path being searched. If a path reaches depth \(s\), **its own terminal label is a corner of an independent \(s\)-cube of accepted paths**. On each of the selected segments replace the first arm by the segment of this very path. Its label differs from \(x_e\) by an element of the preceding span. Thus the new arm differences come from the old independent differences by a triangular basis change with diagonal entries one. Keep the path's actual suffix after the final segment. All switches remain composable and the all-first choice is precisely the original path. The search does not need to know which path minimizes to obtain this implication.

For a prime field, suppose one can write the desired outputs as integer coordinate arrays of norm squared at most \(B\), with \(2\sqrt B<p\). Intersect each completed flat with the original mismatch equation. At dimension \(r\), choose \(r\) pivot coordinates giving an injective projection of the direction space. Trying the \(2\lfloor\sqrt B\rfloor+1\) possible digits on each pivot recovers every bounded word in the intersection. Center the result and check the original metric and lattice. This costs \((2\sqrt B+1)^{s}\) per flat. A bound on the integer **reading array** works as well if the original frame has a priced inverse and membership test. The argument does not require small integer lifts for the individual edge labels.

## A two-copy Fourier bound for each actual cube

Let \(E\subset V\) be a section of the dual mismatch directions, of size \(\alpha q^{N-d}\), and use its uniform measure. Let \(\psi\) be a nontrivial additive character of \(\mathbb F_q\). At a nonzero dilation \(t\) each cube label \(y\) gives the unit vector \(\phi_{y,t}(a)=\psi(t\langle a,y\rangle)/\sqrt{|E|}\) indexed by \(a\in E\). Let \(\rho_t=\mathbb E_y\,\phi_{y,t}\phi_{y,t}^{*}\) for uniform independent cube bits. For this one cube,
\[
 \boxed{\displaystyle
   \left(\mathbb E_{t\ne0}{\rm tr}\,\rho_t^2\right)^{d+1}
    \ \le\ {2^{d+1}-1\over 2^s}+{1\over\alpha q}.}
 \tag{1}
\]
This holds for every choice of section, including a different section for each cube. The estimate itself uses only the cardinality of the section.

**Proof.** For \(v=y-y'\) with \(y,y'\) independent, put \(k(v)=\mathbb E_{t\ne0}|\mathbb E_{a\in E}\psi(t\langle a,v\rangle)|^2\). The expected purity equals \(\mathbb E_v k(v)\). Orthogonality in \(t\) gives \((1+(q-1)k(v))/q=\sum_c\Pr[\langle a,v\rangle=c]^2\). This is at most the probability of a most populated slice \(H_v\), and at least \(k(v)\). Take \(H_0=V\). Set \(Z(a)=\Pr_v[a\in H_v]\). By Jensen,
\[
   (\mathbb E_v k(v))^{d+1}\le \mathbb E_{a\in E} Z(a)^{d+1}.
\]
Expand the right side using \(d+1\) independent draws of the difference. When their normals are independent, their slices meet in at most \(q^{N-d-1}\) points, a fraction at most \(1/(\alpha q)\). If \(d=N\) this independent case is empty. For the other tuples use the bound one.

Any affine \(i\)-flat contains at most \(2^i\) points of the independent cube. Indeed intersect it with the cube's affine span, identify that span with \(\mathbb F_q^s\), and project onto pivot coordinates of the intersection. For fixed \(y'\), the probability that \(y-y'\) belongs to any fixed linear \(i\)-space is therefore at most \(2^{i-s}\). On exposing the \(d+1\) normals in order, their probability of dependence is at most \(\sum_{i=0}^d2^{i-s}\). These two cases give (1).

For one checksum the exponent loss in (1) can also be removed:
\[
             \mathbb E_{t\ne0}{\rm tr}\,\rho_t^2
                       \le 2^{1-s}+(\alpha q)^{-1/2}.
\]
The diagonal has mass \(2^{-s}\). In the cube basis a nonzero difference has coordinates in \(\{0,1,-1\}\). In odd characteristic each nonzero projective direction of support \(j\) has mass at most \(2^{1-s-j}\le2^{-s}\). In characteristic two each direction appearing has mass \(2^{-s}\). For each such direction choose a most populated slice and weight it by the direction's probability \(w_i\). With \(S=\sum_i w_i\Pr_E(H_i)\), the second moment of \(\sum_iw_i1_{H_i}\) gives \(S^2\le 2^{-s} S+1/(\alpha q)\). Distinct chosen hyperplanes meet in at most \(q^{N-2}\) section points. The stated inequality follows on adding back the diagonal. For \(N=1\) the distinct-direction cross terms are empty.

The same argument applies to a nonuniform dual source \(\nu\). Use amplitudes \(\sqrt{\nu(a)}\psi(t\langle a,y\rangle)\) in the overlap calculation and define \(\alpha=(q^{N-d}\sum_a\nu(a)^2)^{-1}\). The intersection of \(d+1\) independent hyperplanes has \(\nu\)-mass at most \(1/\sqrt{\alpha q}\) by Cauchy–Schwarz. In (1) replace \(1/(\alpha q)\) by \(1/\sqrt{\alpha q}\). In the sharper one-check bound replace \((\alpha q)^{-1/2}\) by \((\alpha q)^{-1/4}\). This concerns the actual weight used in the phase overlaps. If a preparation algorithm uses distinct amplitude and sampling envelopes, its overlap distribution determines \(\nu\). [Dual source normalization](DUAL_TEMPLATE_PHASE_COVER.md)

## Consequence for a minimizing branch

Set \(s=d+2+\lceil(d+1)\log_2 R\rceil\). Suppose the graph represents a minimizing word and every independent serial cube of dimension \(s\) with that word as a corner admits a section with \(\alpha q>2R^{d+1}\) and mean purity at least \(1/R\). The preceding corner guarantee and (1) rule out stopping on its path. It suffices more directly that **some minimizing path belongs to no such independent cube of dimension \(s\)**, regardless of the cubes elsewhere. The hypothesis can alternatively be imposed on all cubes in the graph. At prime \(q=p\), exact Fourier rank at most \(R\) on the cube at one nonzero dilation suffices for the purity condition on the same section, since Galois conjugation preserves vanishing minors. For approximate rank the average over dilations matters.

Under this hypothesis the flat search reads a verified minimizing word before any successful branch or section is named. Polynomially bounded reading digits, polylogarithmic \(d,\log R\), and a quasipolynomial input graph give quasipolynomial work, including failed branches. For a state, the combined lists can be deduplicated and searched for minimum energy, or sampled before energy selection with at least the reciprocal list size on the covered word. If the data at a node contain only an interface, use its named child solver and charge it. At tower depth \(H\), with at most \(M\) interfaces, two child calls per interface and a uniform local cap \(T\), the full cost is at most \((H+1)(2M)^H\max(T,T_{\rm leaf})\) when reconstruction preserves a minimizing decomposition. This remains quasipolynomial for \(H=O(\log N)\) and quasipolynomial local bounds.

A stopped cube certifies failure of **all** dense high-purity sections at the displayed parameters on those actual paths. Discarding that branch is justified for the minimizing search only with the stated coverage promise or a further minimum-preserving argument. In signed overlap graphs the differences on those paths may be foreign. The energy comparison for genuine original-lattice differences applies when those differences can be shown to belong to the original lattice. [Tower energy and path differences](BOUNDED_OVERLAP_DIAMONDS.md) · [Affine cover from hereditary overlap](DILATION_PURITY_WINDOW_PROOF.md)

## A preserving cut on the affine branch after overflow

Suppose the window admits rational physical edge labels or an exact rational inverse to its integer reading array. Lift the path labels to \((1,f)\), initializing the source with \((1,0)\). Translation by an edge applies a linear integral map after clearing a common coordinate denominator. Form the integer span of each vertex's incoming translated spans. The resulting lattice is exactly the integer span of the augmented terminal labels. Intersect its coefficient-one section with \(f\) in the original lattice \(L\), using integer linear equations. This gives either an empty set or a computable affine lattice \(a+\Lambda\) containing every genuine word of this branch. A representative of the coset need not be attained by a path. This construction can be run on the actual subgraph for a restricted family of paths.

For \(j=1,\ldots,m\), choose rational linear readings \(T_j\) into the physical space. Check by HNF that \(T_j\Lambda\subset L\). Take named \(r_j\) with \(T_j a-r_j\in L\). This only requires repairing differences inside the branch. For every surviving original word \(f\), all \(T_j f-r_j\) lie in \(L\). Discard constant rows before setting \(m\), so a nonempty equality \(T_j f=r_j\) defines a proper affine cut of the branch. Write \(\|\cdot\|\) for the original metric and use the sum metric on the \(m\) outputs.

Let \(W=\mathbb R\Lambda\) and let \(z\) be the closest real point to zero of \(a+W\). If \(\ell=\|z\|^2>0\), test the rational quadratic inequality
\[
       \|(T_j w+c(T_j z-r_j))_j\|^2
                   <m\big(\|w\|^2+c^2\ell\big)
       \qquad ((w,c)\in W\times\mathbb R,\ (w,c)\ne0)
\]
by positive definiteness. At \(c=1\) the quantity in parentheses on the right equals \(\|z+w\|^2\) by orthogonality. Thus on an original minimum \(f\) the sum of all repaired energies is strictly below \(m\mu(L)\). At least one repaired word must vanish. The \(m\) named affine cuts together preserve **every** original minimum in the branch. This test needs no prior value of \(\mu(L)\). For \(z=0\) and \(r_j=0\) use the same strict comparison on nonzero \(w\) alone. At a given first-shell trial \(B=\mu(L)\), another sufficient test with \(\ell\le B\) is
\[
  \big(\|T|_W\|_{\rm op}\sqrt{B-\ell}
               +\|(T_j z-r_j)_j\|\big)^2<mB .
\]
The inequalities are sufficient and are testable for written readings and shifts. They also show which part of a failed homogeneous repair the affine branch can change. They do not guarantee that a useful set of readings exists, or that repeatedly taking the cuts has logarithmic depth. For lower-field slot readings on an inherited field-affine branch a nonconstant equality deletes at least one dimension over that field. [Native slot readings and repair multipliers](NATIVE_SYNDROME_SPECTRAL_CUT.md)
