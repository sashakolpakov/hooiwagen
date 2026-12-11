# Rank bounds for approximate Euclidean prices of a high bit

Alexander Kolpakov

An auxiliary price may vary slightly on accepted labels and still preserve an exact physical optimum if the physical grades have a sufficient gap. The following bound quantifies the rank needed when the auxiliary metric respects multiplication by the marked root of unity. It extends the [exact common-floor argument](EXACT_HIGH_BIT_GLUE_PRICES.md#a-matching-rank-and-branch-bound).

## Theorem

Let \(O=\mathbb Z[\eta]\), where \(\eta\) is a primitive \(2m\)-th root of unity and \(m\) is a power of two. In \(C=O/MO\), \(M\ge2\), accept a label when its constant coefficient, after a fixed translation modulo \(M\), lies in \(0,\ldots,h-1\), where \(h=\lfloor M/2\rfloor\) or \(\lceil M/2\rceil\). For \(M=2^e\) this tests either value of a translated high bit. Call the \(M^{m-1}\) labels whose translated constant coefficient equals zero the **boundary labels**.

Each of \(J\) branches has domain an affine \(O\)-coset \(c_i+H_i\subseteq C\). In a real Euclidean space \(V_i\) of dimension at most \(mp\), fix a full lattice \(\Lambda_i\) in its span. We take \(V_i\) to be that span. Assume \(O\) acts on \(\Lambda_i\), with multiplication by \(\eta\) an isometry of \(V_i\). The branch specifies an \(O\)-linear map \(\phi_i:H_i\to V_i/\Lambda_i\), a target \(t_i\in V_i\), and a real additive constant \(b_i\). Its price at \(c_i+u\) is
\[
 f_i(c_i+u)=b_i+\min_{v+\Lambda_i=\phi_i(u)}\|v-t_i\|^2.
\]
Its price outside its domain is \(+\infty\). Write \(F=\min_i f_i\). Suppose \(A\le F(c)\le A+\epsilon\) at every accepted label, and \(F(c)\ge A+\Delta\) at every rejected label, with \(\epsilon\ge0\) and \(\Delta>4\epsilon\). In particular every finite branch price is at least \(A\).

Let \(J_\partial\) count the branches pricing at least one boundary label at or below \(A+\epsilon\). Then
\[
             J\,2^{mp}\ \ge\ J_\partial\,2^{mp}\ \ge\ M^{m-1}.
\]
If there is only one branch, then \(2^{mp}\ge hM^{m-1}\). In particular, at \(M=2^e\) and \(m\ge2\), a single branch of integral auxiliary ring rank \(p\) needs \(p\ge e\). The \(e\) digit tracks in the exact construction attain this bound.

For example, suppose the nonnegative physical energies lie on a mesh of spacing \(\delta>0\), and a search uses a cap \(B\ge4\delta\). A separate auxiliary penalty with accepted spread \(\epsilon<\delta\) preserves the least accepted physical grade. Taking its rejected gap \(\Delta>B+\epsilon\) excludes rejected words from the combined cap \(B+A+\epsilon\). These sufficient conditions already imply \(\Delta>4\epsilon\). Thus merely replacing the exact accepted floor by a grade-preserving spread does not avoid the bound for this direct penalty construction.

## Proof

Fix a boundary label \(c_*\) with a cheap witness \(v_*\) in one branch. Suppress the branch subscript. If \(0\ne k\in\ker\phi\), some signed rotation \(\eta^j k\) has nonzero constant coefficient \(a\bmod M\). At the boundary, at least one of \(a,-a\) lies outside the accepted interval. Indeed the two representatives of a nonzero residue and its negative sum to \(M\), while \(2(h-1)<M\). Thus one of \(c_*\pm\eta^j k\) is rejected, yet the same \(v_*\) represents it at cost at most \(A+\epsilon\). This contradiction proves \(\phi\) injective on \(H\).

The union of all the branch fibers is the lattice
\[
       \Gamma=\{v\in V:v+\Lambda\in\phi(H)\}.
\]
It contains \(\Lambda\) at finite index and is stable under \(O\). Each \(v\in\Gamma\) has a unique label \(c_i+\lambda(v)\), where \(\lambda:\Gamma\to H\) is the \(O\)-linear map obtained by applying \(\phi^{-1}\) to \(v+\Lambda\). The target lies in the quadratic cost, so all the witness vectors here belong to the same lattice \(\Gamma\).

Suppose cheap witnesses \(v_1,v_2\) for distinct labels agree modulo \(2\Gamma\). Their midpoint \(u\) and half-difference \(d=(v_1-v_2)/2\) belong to \(\Gamma\), and \(2\lambda(d)=\lambda(v_1)-\lambda(v_2)\ne0\). For \(P(v)=b_i+\|v-t_i\|^2\), the parallelogram identity gives
\[
       P(u)+\|d\|^2=\tfrac12(P(v_1)+P(v_2))\le A+\epsilon.
\]
Every witness costs at least \(A\), so \(\|d\|^2\le\epsilon\). Rotate \(d\) by \(\eta^j\) so that \(\lambda(\eta^j d)\) has nonzero constant coefficient. One of \(v_*\pm\eta^j d\) now represents a rejected label, and the other costs at least \(A\). Root invariance of the norm gives
\[
 A+\Delta/2
 \ \le\ \tfrac12\big(P(v_*+\eta^j d)+P(v_*-\eta^j d)\big)
 \ =\ P(v_*)+\|d\|^2\ \le\ A+2\epsilon,
\]
contradicting the gap hypothesis.

Each such branch therefore serves at most \(|\Gamma/2\Gamma|\le2^{mp}\) distinct cheap labels anywhere in its domain. All boundary labels must be served by these branches, proving the first bound. A single branch must also serve all \(hM^{m-1}\) accepted labels. For \(M=2^e\), this count equals \(2^{me-1}\), which exceeds \(2^{m(e-1)}\) when \(m\ge2\).

## Every fixed rejection-to-spread ratio greater than one

Keep the branch model above but assume only \(\Delta>\epsilon\). Define
\[
 \delta_*=\frac{(\Delta-\epsilon)^2}{2(\Delta+\epsilon)},
 \qquad
 K=2\left(1+2\sqrt{\epsilon/\delta_*}\right).
\]
Then
\[
             J_\partial K^{mp}\ge M^{m-1}.
\]
For a single branch the stronger right-hand side \(hM^{m-1}\) holds. In particular, for every fixed \(\rho=\Delta/\epsilon>1\), a single branch needs \(\Omega_\rho(\log M)\) auxiliary ring tracks when \(m\ge2\). At \(\epsilon=0\), take \(K=2\). The earlier sharper bound \(p\ge e\) remains available when \(\Delta>4\epsilon\).

Here is a quantitative separation argument. Fix a cheap boundary witness \(y\) in a branch. Kernel injectivity and the lattice \(\Gamma\) follow exactly as before, since they need only \(\Delta>\epsilon\). For any \(v\in\Gamma\) with \(\lambda(v)\ne0\), rotate \(v\) so that its label has nonzero constant coefficient. One sign of \(y\pm v\) is rejected. Write
\[
  s=\|v\|^2,\qquad \ell=\langle y-t_i,v\rangle,
  \qquad a=P(y)-A\le\epsilon.
\]
All integer-line witnesses remain in the branch and have price at least \(A\), so
\[
                   a+2j\ell+j^2s\ge0\qquad(j\in\mathbb Z).
\]
The norm \(s\) is positive. Choosing the integer nearest to \(-\ell/s\) gives
\[
              \ell^2/s\le a+s/4\le\epsilon+s/4.
\]
The rejected sign therefore forces
\[
       \Delta\le\epsilon+s+2|\ell|
              \le\epsilon+s+\sqrt{s^2+4\epsilon s},
       \qquad s\ge\delta_*.
\]
For the last implication, put \(u=\Delta-\epsilon>0\). If \(s\ge u\) the claimed bound is immediate; otherwise square
\(u-s\le\sqrt{s^2+4\epsilon s}\) to obtain
\(u^2\le2(\Delta+\epsilon)s\).

Choose one cheap witness for each label served by this branch. In one parity class modulo \(2\Gamma\), any two distinct labels have a half-difference whose squared norm lies between \(\delta_*\), by the preceding argument, and \(\epsilon\), by the midpoint identity. Their witnesses are thus separated by at least \(2\sqrt{\delta_*}\), and have diameter at most \(2\sqrt\epsilon\). Fixing one witness places them all in a ball of radius \(2\sqrt\epsilon\). Disjoint open balls of radius \(\sqrt{\delta_*}\) about them lie in a ball of radius \(2\sqrt\epsilon+\sqrt{\delta_*}\). Volume comparison in ordinary dimension \(D=\dim V_i\) bounds their number by
\[
                  \left(1+2\sqrt{\epsilon/\delta_*}\right)^D.
\]
For \(D=0\) there is at most one witness and the same bound holds. Multiplication by the \(2^D\) parity classes gives at most \(K^D\le K^{mp}\) cheap labels in each boundary-touching branch. Cover the boundary labels, or all accepted labels when there is just one branch, to conclude.

This strengthens the permitted error range, not the model of auxiliary pricing. If \(\rho=1+g\) tends to one, then \(\delta_*/\epsilon=g^2/(4+2g)\), so the displayed single-branch lower bound is of order \(\log M/\log(1/g)\) as \(g\downarrow0\). The argument is algebraic and does not enumerate labels or run the associated closest-vector problems.

## Scope

Root invariance is essential for the approximate bound. Take \(m=4\), \(M=8\), \(p=1\), and four branches with domain \(O/8O\), the identity residue map to \(V/8O\), centers \(0,1,2,3\), and coefficient metric \(\operatorname{diag}(1,\delta,\delta,\delta)\). An accepted constant coefficient matches some center exactly, while the other three coefficients admit representatives of magnitude at most four. Thus \(A=0\), \(\epsilon=48\delta\) suffice, whereas every rejected label costs at least \(\Delta=1\). Taking \(0<\delta<1/192\) meets the gap condition. Here \(J2^{mp}=64<8^3=512\). Rotating a cheap difference can move it into the expensive coordinate.

The theorem concerns a minimum of separately supplied affine Euclidean prices. A search that exploits the original physical metric, calls a sequence of adaptive feasibility problems, or needs a witness at only one physical label has different hypotheses. A single unshifted bit on a root-invariant homogeneous arm can sometimes be met by rotating its word. Several bits may require incompatible rotations. Already on the signed-root orbit of \(1\in O/2O\) for \(m\ge2\), either of two distinct coefficients can be made one, while no orbit element has both coefficients one.

The theorem and its metric counterexample were checked independently by three agents. This is an algebraic audit; no numerical experiments or success-rate claims are used. The unrestricted minimum-selection problem remains open, and the published manuscript is unchanged.
