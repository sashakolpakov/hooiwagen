# The cost of a Hermitian-orthogonal partner in a native dyadic graph

Alexander Kolpakov

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(X=\zeta_{2n}\), and \(\varpi=1-X\). Normalize \(v=v_{\varpi}\) by \(v(2)=n\). For \(Q=2^t\ge4\) and \(H\equiv1+2X\pmod{4R}\), put

\[
 L=\{(x,y)\in R^2:y\equiv Hx\pmod{QR}\},\qquad
 \langle (x,y),(u,v')\rangle_K=x\bar u+y\bar v'.
\]

The physical squared norm \(q\) is the sum of squares of the \(2n\) power-basis coefficients, equivalently the normalized trace of the Hermitian norm. Write \(\mu=\min_{0\ne w\in L}q(w)\). For \(Q=n^2\) and \(H\) uniform above its specified low digits, with probability \(1-O(n^{-3/2})\) the following hold simultaneously for large \(n\).

* The least possible value of \(\max(q(w),q(z))\) over nonzero Hermitian-orthogonal \(w,z\in L\) lies between \(Q^2/4096\) and \(Q^2/2\). The physical minimum is \(\Theta(nQ)\).
* For **every shortest \(w\)**, the least squared norm on its perpendicular \(K\)-line lies between \((Q/4)^2\mu\) and \((Q/2)^2\mu\).

An exact Hermitian reading on any sufficiently close local slope has a deterministic polynomial-bit decoder below squared cap \(Q^2/16\). The multiplier itself supplies one such reading direction.

## The adjoint and a named reading

Put \(J_0(x,y)=(-\bar y,\bar x)\) and \(A=1+H\bar H\). The congruence \(A/2\equiv1+X+\bar X\pmod{2R}\) gives \(v(A)=n\). The trace-dual of the coefficient lattice \(R\) is \(R\) for the normalized trace against conjugation. Hence \(J_0L=QL^\#=\{(x,y):x+\bar H y\in QR\}\). For a word in \(L\), membership in \(J_0L\) is equivalent to \(Ax\equiv0\pmod Q\). Consequently

\[
 L\cap J_0L=(Q/2)\{(u,v')\in R^2:v'\equiv u\pmod{2R}\}.
\]

Its minimum is \(Q^2/2\), attained by \((Q/2,Q/2)\) and its Hermitian-orthogonal image under \(J_0\). A conjugate-linear isometry carrying every \(K\)-line to its Hermitian perpendicular is \(cJ_0\), since its composition with \(J_0^{-1}\) fixes every line. Here \(c\bar c=1\) gives \(v(c)=0\), so twisting by \(c\) preserves the same necessary dyadic condition.

There is an exact local description for a supplied line \(U=K(1,g)\) with \(v(g-H)>n\). Let \(T=R^2\cap U\). At the dyadic place, its elements have the form \(a(1,g)\) with \(a\) integral, and \(v(1+H\bar g)=v(A)=n\). The corresponding perpendicular vector \(\bar a(-\bar g,1)\) belongs to \(L\) precisely when \(v(a)\ge nt-n\). Away from two the graph imposes no condition. Intersecting the local lattices yields

\[
                  L\cap U^\perp=(Q/2)J_0T.                         \tag{1}
\]

Given an exact value of \(\langle z,w\rangle_K\) for a specified nonzero \(w\in U\), solve its linear equations in \(L\) by integer normal form. With any solution \(z_0\), center each power-basis coefficient modulo \(Q/2\). By (1) every solution has that residue, so at \(q(z)\le B<Q^2/16\) the centered word is the only candidate. Check its reading, graph membership, cost and required nonzero flag. Denominator clearing and all normal forms take polynomial time in the written data. For the public pivot \((1,H)\), even \(a=\langle z,(1,H)\rangle_K\bmod Q\) suffices. An admissible \(a\) is divisible by two and satisfies

\[
             z_1\equiv (A/2)^{-1}(a/2),\qquad z_2\equiv H z_1
                              \pmod{(Q/2)R}.
\]

The displayed inverse exists because \(v(A/2)=0\). The final graph and reading checks apply also to arbitrary proposed residues.

For a nonzero \(w=(u,Hu+Qv')\in L\), write \(\mathfrak a=(u,v')\), \(h=\langle w,w\rangle_K\), and \(S=L\cap Kw=\mathfrak a^{-1}w\). As \(z\) runs over \(L\), \(\det(w,z)/Q\) runs over all of \(\mathfrak a\). The projection of \(z\) on \((Kw)^\perp\) is \(J_0w\,\det(w,z)/h\). Since \(S^\#=w\bar{\mathfrak a}/h\) inside \(Kw\), this gives \(\operatorname{proj}_{(Kw)^\perp}L=QJ_0S^\#\). On the same native family, each rational half-dimensional projection has exponentially many distinct glue labels affordable on its own through \(0.77\mu\), including when the pivot depends on the full input. [Determinant-fiber search](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) · [Native projection count](NATIVE_GRAPH_HALF_PROJECTIONS.md)

In particular, the normalized squared covolume of every line section satisfies
\[
 \operatorname{covol}(S)^{2/n}
 =\frac{\operatorname{GM}_K(h)}{(N\mathfrak a)^{2/n}}
 \ge \frac{\mu}{\gamma_n}\ge (2^{0.196}-o(1))Q
\]
on the event \(\mu>nQ/(\pi e)\) discussed below. The first equality uses the coefficient covolume one of \(R\). The first inequality is the Hermite bound in dimension \(n\). The second follows from \(\gamma_n\le4(\Delta_n/V_n)^{2/n}\), the packing bound \(\Delta_n\le2^{-0.598n}\), and \(V_n^{2/n}\sim2\pi e/n\) for the unit ball volume \(V_n\). [Packing estimates and normalization](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## Cost of an arbitrary orthogonal pair

Set \(Q=n^2\) and suppose \(q(w),q(z)\le Q^2/4096\). For a nonzero graph word its first coordinate has valuation below \(nt\), since otherwise both coordinates are in \(QR\). If \(w,z\) are Hermitian-orthogonal, reduction of their pairing modulo \(QR\) gives \(A w_1\bar z_1\equiv0\). Thus \(v(w_1)+v(z_1)\ge n(t-1)\). One first coordinate is divisible by the rational integer \(n/2\), and so is its second coordinate.

Write \(d\) for the exact rational two-content of that first coordinate, \(b=Q/d\le2n\), and divide the word by \(d\). Its cost is at most \(V=b^2/4096\). Nonzero integral words require \(b\ge64\). For a fixed divided pair with first-coordinate valuation \(j<n\), the random congruence has probability at most \((4/b)^n2^j\le(8/b)^n\). Indeed multiplication by the first coordinate maps the uniform perturbation in \(4R/bR\) onto \(4\varpi^jR/bR\). A Gaussian majorant with exponent \(n/V\) counts at most \(e^n(1+\sqrt{\pi V/n})^{2n}\) integer pairs. The expected number at this level is therefore at most

\[
 \left(\frac{16e}{b}+\frac{16\pi e b}{4096n}\right)^n
 \le (e/4+\pi e/128)^n<(3/4)^n.
\]

Summing the possible dyadic \(b\) gives exponentially small failure probability. The pair displayed in the first section gives the upper bound. The existing native estimate gives \(\mu>nQ/(\pi e)\) with probability \(1-O(n^{-3/2})\), and the sphere-packing upper bound in dimension \(2n\) gives \(\mu<B_*:=1.8nQ/(\pi e)\) for all sufficiently large \(n\). [Native minimum and incidence estimate](NATIVE_GRAPH_HALF_PROJECTIONS.md) · [Uniform upper bound](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md)

## Pure perpendiculars of actual winners

With exponentially high probability every nonzero word through \(B_*\) has rationally two-primitive first coordinate. For \(b\le Q/32\) this is the coarse-level estimate in the preceding sources. For \(Q/32<b\le Q/2\), the divided cap is \(V=B_*(b/Q)^2\). At valuation \(j<n\) the lattice of compatible pairs before the random check has covolume \(4^n2^{2j}\) and covering radius at most \(4\sqrt{2n}\). Enlarging the \(2n\)-ball by that radius multiplies its volume by a constant independent of \(j,b,n\), since \(V\gg n^3\). Multiplication by the incidence bound \((4/b)^n2^j\), followed by Stirling's formula, gives

\[
 O(n^{-1/2})\,2^{-j}(1.8 b/Q)^n.
\]

The base is at most \(0.9\). Summing the four possible levels and all \(j\) proves the assertion. A nonzero word with first coordinate in \(QR\) already exceeds \(B_*\).

Now fix any shortest \(w=(x,y)\), put \(j=v(x)<n\), \(g=y/x\), \(T=R^2\cap Kw\), and \(S=L\cap Kw\). Since \(v(g-H)\ge nt-j>n\), equation (1) applies. Also \(2T\subseteq S\subseteq T\), by the same local slope congruence and the absence of odd conditions. The minima satisfy \(\mu/4\le\mu(T)\le\mu(S)=\mu\). Equation (1) consequently gives the asserted interval for the cheapest integral perpendicular. At \(j=0\), \(T=S\) and the upper endpoint is exact.

Scalar rotations preserve both \(K\)-lines and the vanishing of their Hermitian pairing. A \(K\)-linear Hadamard change of coordinates that transports the metric preserves these perpendiculars and their costs, up to any specified common scale. Ordinary trace-orthogonal directions can still be abundant, including \(w\) and \(iw\) on the same \(K\)-line. The named decoder requires a winning value. The pair bounds quantify the cost of acquiring it through an integral Hermitian-orthogonal companion and leave other implicit or oblique searches open.
