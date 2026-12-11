# Separate subfield image minima on canonical unitary ideals

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\). Count classes uniformly in \(\mathcal H=(1-\mathrm{conj})\operatorname{Cl}(K)\), and take a representative \(L\) with \(L\bar L=O_K\), equipped with the coefficient metric \(q_0(x)=n^{-1}\operatorname{Tr}(x\bar x)\). The real metric dual of \(L\) is \(L\). Write \(g(S)=(\det\operatorname{Gram}(S))^{1/k}\) for a rank-\(k\) lattice in its own span. All lengths and minima below are squared except the explicitly named singular values.

**Except on a fraction \(\exp(-\Omega(n))\), every shared sum of individual homogeneous image minima as specified below is \(O(n^{3/4})\), while the true minimum is \(\Omega(n)\).** A read may have any ordinary rank \(d=[E:\mathbb Q]\), up to \(n/2\), if its actual metric row space is the real span of \(tE\), for any \(t\in K^\times\) and any proper subfield \(E\) of \(K\). This includes arbitrary nonzero \(E\)-linear measurements \(K\to E\). Each codomain may use its own positive definite metric. The fields, charts, linear measurements, metrics and finite number of reads may depend on the entire input. The new ingredient over the general low-rank image bound is a class lower bound on all these row lattices, including half-dimensional rows. [Earlier general rank and trace estimate](<CONVEX_CERTIFICATE_COST.md>) · [Independent audit of the earlier estimate](<DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md#exact-class-norms-and-budgeted-arithmetic-floors>)

## Uniform scale of the row lattices

For each \(W=tE\), the intersection \(S=L^\#\cap W=tA\) is a fractional \(O_E\)-ideal times \(t\). Put \(h=[K:E]\). Since \(O_E[\zeta]=O_K\), the first \(h\) powers of \(\zeta\) form an integral \(O_E\)-basis of \(O_K\), by the monic relative minimal polynomial. The resulting direct sum for \(SO_K\) has \(h\) diagonal Gram blocks identical to the Gram of \(S\), because every power of \(\zeta\) is an isometry. Fischer's determinant inequality gives
\[
     g(S)\ \ge\ g(SO_K)=[L^\#:SO_K]^{2/n}.
\]
In particular the integral ideal \(\mathfrak b=(SO_K)/(L^\#)\) has norm below \(u^{n/2}\) whenever \(g(S)<u\).

Every proper \(E\) is fixed by at least one of the three nonidentity Galois involutions \(\tau\), so \((1-\tau)[L^\#]=-(1-\tau)[\mathfrak b]\). Each homomorphism \(1-\tau\) on \(\mathcal H\) has equally sized fibers and image of size at least \(n^{n/8}\exp(-O(n))\). The number of integral ideals of norm at most \(X\le n^{n/2}\) is at most \(X\exp(O(n))\) by the dyadic Euler-product estimate at \(1+1/\log n\). Hence simultaneously over all the fields and lines,
\[
 \Pr\big[\text{some }g(L^\#\cap tE)<u\big]
       \ \le\ \min\{1,\exp(O(n))u^{n/2} n^{-n/8}\},
       \qquad 1\le u\le n.
\]
For fixed \(\delta\in(0,1/4)\) taking \(u=n^{1/4-\delta}\) gives failure at most \(n^{-\delta n/2}\exp(O(n))\). Taking \(u=c n^{1/4}\) at a sufficiently small positive absolute \(c\) gives failure at most \(\exp(-\Omega(n))\). The separate canonical physical minimum bound \(\mu(L)\ge c_0 n\) has exponentially small exception. These statements apply to polynomial-height canonical presentations. [Involution images and the sharp ideal count](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) · [Canonical minimum theorem](../../IDEAL_CLASS_MINIMUM.md)

## Exact trace price per read

For a real linear read \(f\), take its target to be the image span, with its chosen metric, and require \(B=f(L)\) to be a discrete full lattice there. Write \(W_\mathbb R=(\ker f)^\perp\); assume \(W_\mathbb R=(tE)\otimes_{\mathbb Q}\mathbb R\) as above. For an \(E\)-linear read the kernel is \(E\)-stable, so its orthogonal complement for \(q_0\) is \(E\)-stable by the adjoint action of complex conjugation, and has \(E\)-dimension one. The target metric need not be \(E\)-invariant for this conclusion.

The physical adjoint gives the exact lattice identity \(f^*(B^\#)=L^\#\cap W_\mathbb R=S\). In fact each vector on the right equals \(f^*v\) for a unique \(v\) in the target, and its integrality on \(L\) is exactly integrality of \(v\) on \(f(L)\). If \(s_1,\ldots,s_d>0\) are the nonzero singular values, transforming covolumes and using \(g(B^\#)=1/g(B)\) gives
\[
    g(B)=\frac{(\prod_{j=1}^d s_j^2)^{1/d}}{g(S)}
       \ \le\ \frac{\operatorname{tr}(f^*f)}{d\,g(S)} .
\]
Consequently \(\mu(B)\le(\gamma_d/d)\operatorname{tr}(f^*f)/g(S)\), where \(\gamma_d\le d\) is the ordinary Hermite constant.

Consider any finite bank \(f_i\) whose actual metrics satisfy \(\sum_i f_i^* f_i\preceq\mathrm{Id}\) on the full physical space. Nonnegative scalar prices may be included in the codomain metrics, omitting zero prices. On inputs for which the preceding uniform lower scale is \(u\),
\[
              \sum_i\mu(f_i(L))
             \ \le\ \frac1u
               \sum_i\frac{\gamma_{d_i}}{d_i}\operatorname{tr}(f_i^*f_i)
             \ \le\ \frac n u .
\]
For a vector with entirely nonzero read values the separate-sum certificate lower-bounds its cost by this sum. Omitting zero reads only decreases the claimed floor. The estimate holds even if every image minimum is supplied exactly, with no limit on the bank size. It places no bound on a cost computed from jointly correlated read values, on affine image minima conditional on the other reads, or on a hypothesis that independently ensures a winner in a zero kernel.

For comparison, on any selfdual input a rank-\(k\) rational read with discrete image satisfies \(g(S)\ge\mu(L)/\gamma_k\), since \(S\subseteq L^\#\). This gives the previous bound \(\mu(f(L))\le\gamma_k^2\operatorname{tr}(f^*f)/(k\mu(L))\) without a subfield assumption. Combining the two inequalities permits arbitrary additional ordinary reads of rank \(O(n^{3/4})\) under the same shared budget on the same typical linear-minimum inputs.
