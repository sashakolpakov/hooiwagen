# Integral quadratic kernels on affine caps

**Alexander Kolpakov — Advent 2026**

This chapter constructs an integral positive tensor metric from a measured affine section of the original lattice. The construction works at every specified integer grade and uses only quadratic features. Every original point of that grade in a passing section is recovered. The numerical condition on the section is explicit; a uniformly successful choice of sections on every input is a separate problem.

## 1. The geometric information supplied by a reading

Let \(L\) be a positive integral unimodular lattice of rank \(N\geq5\). Write \(b\) for its bilinear form and \(q(x)=b(x,x)\). Integral means \(b(L,L)\subseteq\mathbb Z\); unimodular means that the Gram determinant is one. Fix a primitive vector \(u\in L\), an integer grade \(c\geq2\), and an integer reading \(k\ne0\). Put

\[
A=q(u),\qquad d=N-1,\qquad a=\frac{k^2}{A},\qquad
\delta=c-a.
\]

The affine hyperplane \(b(u,x)=k\) has nearest real point \((k/A)u\) to the origin. Accordingly write

\[
x=\frac{k}{A}u+y,\qquad y\perp u.
\]

Then \(q(x)=a+q(y)\). Thus \(\delta\) is the squared radius left for \(y\) when \(q(x)=c\). The theorem applies when

\[
0<\delta\leq1+\frac1d. \tag{1}
\]

If \(a>c\), the section has no grade-\(c\) point. If \(a=c\), its only possible point is \((k/A)u\), and lattice membership decides that case directly.

Primitivity and unimodularity make the reading surjective onto \(\mathbb Z\). Indeed, in an integral basis the row defining the reading is the product of a primitive coordinate vector with a unimodular Gram matrix, so its entries have greatest common divisor one. Extended gcd therefore supplies \(v\in L\) with \(b(u,v)=1\). Integer kernel computation supplies a basis \(B\) of \(L\cap u^\perp\). Every integral point of the affine source is uniquely

\[
x=kv+Bn,\qquad n\in\mathbb Z^d. \tag{2}
\]

All these operations are classical exact rational and integer linear algebra.

## 2. A positive kernel agreeing with an integer-valued polynomial

For \(y,y'\in u^\perp\), let \(Q=q(y)\), \(Q'=q(y')\), and \(t=b(y,y')\). The trace-free part of the symmetric square is

\[
\operatorname{tf}(y\otimes y)=y\otimes y-\frac{Q}{d}I.
\]

Here \(I\) denotes the identity tensor for the Euclidean space \(u^\perp\). With its induced tensor inner product,

\[
\left\langle\operatorname{tf}(y\otimes y),
\operatorname{tf}(y'\otimes y')\right\rangle
=t^2-\frac{QQ'}d. \tag{3}
\]

This construction is rational in any rational basis: orthogonal square roots are unnecessary. Use the feature vector

\[
\Phi(y)=\bigl(1,y,\operatorname{tf}(y\otimes y)\bigr).
\]

Its ordinary dimension is \(P=d(d+3)/2\). Set \(\epsilon=\delta-1\), so \(-1<\epsilon\leq1/d\). Define a block diagonal form on these features by the kernel

\[
\widehat K(y,y')=\frac12\left[
t^2-\frac{QQ'}d+(1-2\epsilon)t
+\frac{\delta^2}{d}-\epsilon(1-\epsilon)\right]. \tag{4}
\]

Each block is strictly positive. For \(\epsilon<0\), this is immediate. For \(0\leq\epsilon\leq1/d\), the linear coefficient is positive since \(d\geq4\), and the constant satisfies

\[
\frac{(1+\epsilon)^2}{d}-\epsilon+\epsilon^2>0.
\]

For example, \(1/d-\epsilon\geq0\), and either it is positive or one of the remaining positive terms is. Thus (4) is a positive definite rational metric on the entire feature space, not merely on the set of pure tensors.

Consider the integer-valued polynomial

\[
P_c(T)=\frac{(T-c+2)(T-c+1)}2.
\]

Since \(b(x,x')=a+t\), direct expansion gives

\[
\widehat K(y,y')-P_c(b(x,x'))
=\frac{\delta^2-QQ'}{2d}. \tag{5}
\]

On the grade-\(c\) section, \(Q=Q'=\delta\); hence the difference vanishes and every such feature has squared norm \(P_c(c)=1\).

There is also useful rigidity. Two distinct original points \(x,x'\) in this section have integral inner product, strictly less than \(c\), and

\[
b(x,x')\geq a-\delta=c-2\delta>c-3.
\]

Their inner product is therefore either \(c-2\) or \(c-1\). Both are zeros of \(P_c\). Their feature vectors are orthogonal unit vectors. In particular the section contains at most \(P\) points. This finite-dimensional conclusion follows from actual integral distances in the cap.

## 3. Integrality on an acquired source

The metric need not be integral on all quadratic features of the affine hyperplane. Instead take the explicit congruence source

\[
\mathcal S=\{x\in L:b(u,x)=k,\ q(x)\equiv c\pmod D\},
\qquad D=2dA. \tag{6}
\]

Every desired grade-\(c\) point belongs to this source. If \(q(x)=c+Dm\) and \(q(x')=c+Dm'\), then

\[
QQ'-\delta^2=D\delta(m+m')+D^2mm'.
\]

Both \(D\delta/(2d)=Ac-k^2\) and \(D^2/(2d)\) are integers. Equation (5), together with the integer-valued property of \(P_c\), proves that (4) is integral on the actual value lattice

\[
\Gamma=\operatorname{span}_{\mathbb Z}
\{\Phi(x-(k/A)u):x\in\mathcal S\}. \tag{7}
\]

It is essential to compute this integer span, rather than replace it with its saturation. Saturation could introduce vectors on which the form is not integral.

Here is an explicit way to acquire (7). In coordinates (2), let \(F(n)=q(kv+Bn)\), an integral quadratic polynomial. Keep the vector \(V(n)\) of all monomials of degree at most two, including the constant. Translation is represented by integral matrices \(T_w\), with \(V(n+w)=T_wV(n)\).

Factor the numerical modulus \(D\), charging the cost of trial division. Over each prime power, elimination splits the quadratic part of \(F\) into blocks of at most two variables. At odd primes a least-valuation off-diagonal coefficient yields a suitable diagonal after adding coordinates. At two, an off-diagonal least valuation is handled as an invertible two-variable block. Linear terms remain attached to their blocks. The Chinese remainder idempotents combine these local coordinates; mixed terms between distinct local blocks vanish modulo \(D\).

Process the blocks using a dynamic program with \(D\) states, indexed by \(F\bmod D\). A block has at most \(D^2\) residue choices. For each transition, translate the currently acquired module of monomial values by its integral matrix \(T_w\). At a merge, add the incoming integer modules using Hermite normal form. This computes the span of the actual values, because translation is linear on \(V\); it does not assume that an arbitrary module vector is itself a source point. The terminal state \(c\bmod D\) gives representatives for all allowed residue classes without enumerating \(D^d\) tuples.

Finally close under translations by \(D\mathbb Z^d\). On polynomials of degree at most two,

\[
T_{Dm}=\sum_{|\alpha|\leq2}
\left(\prod_i\binom{m_i}{\alpha_i}\right)
\prod_i(T_{De_i}-I)^{\alpha_i}. \tag{8}
\]

The coefficients are integers for every \(m\in\mathbb Z^d\). Conversely every difference operator on the right is an integer combination of translations. Applying these finitely many operators therefore gives exactly the whole-source value module. Project it by the rational feature map \(\Phi\), and compute its integer basis. A nonempty source contains a full translate of \(D B\); independence of the feature polynomials then shows that \(\Gamma\) has rank \(P\). Empty states are rejected exactly.

The dynamic program, translation closure and integer basis operations cost a polynomial in the numerical quantities \(N,D,c\) and the written input size, with a fixed exponent on the latter. There is no hidden enumeration of the finite grade-\(c\) shell.

## 4. Exact recovery and the quantum cost

Apply the ordinary integral unit algorithm, developed in the [quantum decoder and bootstrap chapters](DUAL_GAUSSIAN_BOOTSTRAP.md), to the acquired positive integral lattice \(\Gamma\). With the allocated completeness probability it returns every unit. For each returned vector, require constant coordinate one, read \(y\) from its linear coordinates, and set \(x=(k/A)u+y\). Check original membership, the reading, grade \(c\), and every quadratic coordinate. These classical checks reject all units that do not encode original points.

Every original grade-\(c\) point in the section has a unit feature, so none is lost on a complete run. The quantum call has cost \(P^{O(\log P)}\operatorname{poly}(\beta)\), including short advice and amplification; here \(\beta\) includes the acquired Gram and rational feature data. Since \(P=O(N^2)\), this is quasipolynomial in \(N\), with a fixed polynomial exponent in original bit height.

An input-derived finite portfolio is immediate. The preceding short-vector construction supplies \(N\) independent original vectors of norm at most \(12N\); saturate their lines to obtain primitive normals with \(A\leq144N^2\). For each normal try \(2\leq c\leq N\) and all nonzero integers \(|k|\leq\sqrt{Ac}\), retaining only (1). This has polynomially many trials and polynomial numerical moduli. The ordinary unit algorithm already handles grade one. The unimodular Minkowski bound guarantees that a first grade is at most \(N\), but does not guarantee that a tried section satisfies (1) on a first vector.

## 5. Several readings and the remaining selection step

For independent dual normals with Gram matrix \(K\) and attained reading vector \(b_0\), the squared norm of the nearest real point is

\[
a=b_0^tK^{-1}b_0.
\]

The same proof applies in the perpendicular dimension \(d\). Replace \(A\) in (6) by a denominator \(m\) of \(a\), and use modulus \(2dm\). Solve the integer preimage first, so that an unattained reading is rejected rather than treated as an affine source.

Appending a reading has a precise effect. Let \(w\) be its dual normal projected perpendicular to the previous normals, and let \(\rho\) be its value minus the value predicted by the previous readings. Then

\[
a_{\rm new}=a+\frac{\rho^2}{q(w)}. \tag{9}
\]

The perpendicular rank drops by one and the residual \(c-a\) never increases. When (1) holds, the entire grade slice is recovered by the proved algorithm. At perpendicular rank at most two, ordinary fixed-dimensional closest-point algorithms handle the attained fiber directly. For polylogarithmically many polynomial-norm readings, all numerical denominators and labels have quasipolynomial upper bounds and are charged.

Equation (9) is a measured progress rule. It supplies neither a lower bound on each increment at an unknown minimum nor a guarantee of reaching (1) after polylogarithmically many readings. The clean Gaussian construction in the [attained-projection chapter](COHERENT_GAUSSIANS_ON_ATTAINED_PROJECTIONS.md) can process the same projections coherently at its stated costs; it does not by itself provide this selection guarantee. No uncertainty principle is invoked between equation formation and root recovery: on every passing section, both are performed within the budget above.

The accompanying [research proof](../../research-audits/global-unconditional-audit-2026-12-06/ARBITRARY_GRADE_AFFINE_HARMONIC_CAPS_AND_LOW_DEGREE_VALUE_LATTICES.md) also gives an optional degree-\(h\) harmonic construction. Writing \(H=\sum_{j=1}^{h-1}1/j\), its certified additional cap width is \(\min\{1/(4H),H/(2d)\}\), of order \(\log(h)/d\) when \(d\geq2H^2\), with \(N^{O(h)}\) features and every numerical denominator charged. It does not replace the section-selection obligation. The earlier [grade-two construction](../../research-audits/global-unconditional-audit-2026-12-06/AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md) is a predecessor; the shifted quadratic used here removes both its grade-two restriction and its square-normal requirement.
