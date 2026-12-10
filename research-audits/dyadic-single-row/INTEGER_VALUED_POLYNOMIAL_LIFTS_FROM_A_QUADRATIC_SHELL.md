# Integer-valued polynomial lifts from a quadratic shell

Let \(L\) be an integral unimodular lattice of ordinary rank \(N\) with integral squared norm \(q\). Fix \(k\) independent integer linear readings with a nonempty integral affine fiber \(A=x_0+K\), and suppose \(N-2(k+1)\ge12\). The kernel \(K\) is saturated. Compute an ordinary basis of \(K\) and a lift \(x_0\) by HNF. In the resulting affine coordinates \(z\in\mathbb Z^s\), \(s=N-k\), put
\[
                  D(z)=q(x_0+Kz)-c
\]
for **any written integer** \(c\). No word of grade \(c\) is supplied, and the real or integral shell may be empty.

For raw degree \(h\ge0\), take rational polynomials of total degree \(\le h\) modulo rational multiples of \(D\). The algorithm computes the whole module of classes \([F]\) for which a rational polynomial \(\Phi\), of any finite degree, is integer-valued on all of \(A\) and \(\Phi\equiv F\bmod D\). It writes a basis and produces an actual lift of each basis element or any specified member. In the exceptional case where the parity of \(q\) on all of \(A\) is opposite to \(c\), it gives a basis over \(\mathbb Z[1/2]\). The time is
\[
                (N+h+2)^{O(h+1)}\,2^{O(h)}\operatorname{poly}(\beta),
\]
where \(\beta\) includes the input Gram, readings, level \(c\) and any queried polynomial coefficients. Thus \(h=O(\log(2N))\) fits strict quasipolynomial time, with a fixed exponent on the written height. A lift uses a factored univariate polynomial in \(D\) times a raw polynomial. The bound does not include a dense expansion of that product over \(s\) variables at the enlarged degree.

An integer-valued lift implies that \(F\) is integral at every integral local point of \(D=0\), by continuity from the whole affine source. We prove the converse and compute it simultaneously for all raw coefficients. The earlier shifted-quadric argument used the unit-coordinate chart, with its two orientations, to bound harmonic indices. The new steps bound the complete degree-filtered quotient, replace exact local shells by explicit finite cylinders, and compute all their linear conditions. [Shifted integral unit charts](SHIFTED_LOCAL_QUADRICS_IN_FILTERED_TENSOR_COMPLETIONS.md) · [Hyperbolic planes after short readings](SHORT_LINEAR_READINGS_ON_AN_OCCUPIED_FILTERED_TENSOR_SHELL.md) · [Differential specialization](A_NONRADIAL_DIFFERENTIAL_TEST_ON_AN_OCCUPIED_GRADE.md)

## The local normal form and its denominator

At every prime \(p\), \(K_p=K\otimes\mathbb Z_p\) contains a unimodular hyperbolic plane with integral null basis \(e,f\) and \(\langle e,f\rangle=1\). Primitivity gives a mod-\(p\) radical of dimension at most \(k\) on \(K_p\). A nondegenerate complement lifts to a unimodular summand of rank at least \(N-2k\). The cited local plane proof applies also at two. This local plane is used for the proof. The computation below does not need its \(p\)-adic coordinates.

At odd \(p\) use all of \(A_p\). At two, first decide by binary linear algebra whether \(q=c\bmod2\) is possible on \(A\). In the compatible case choose an integral \(x_0\) of the right parity and use the affine chart \(x_0+(K_{\rm ev})_2\), where \(K_{\rm ev}=\{y\in K:q(y)\text{ even}\}\). Its index in \(K\) is at most two and the whole hyperbolic plane is in it. After subtracting the projection of the affine origin onto that plane, use coordinates \(u,v,w\) along \(e,f\) and their complement. The equation \(D/2=0\) becomes
\[
                            uv-P(w)=0 .
\]
Here \(P\) has degree at most two and integral local coefficients. At two the constant and diagonal terms of \(D\) are even in this chart and its mixed coefficients are divisible by two. The origin translation is integral. At odd primes division by two is unrestricted.

Reduce a degree-\(h\) rational representative modulo \(uv-P\) to its unique normal form
\[
             \sum_{i=0}^h u^i A_i(w)+\sum_{j=1}^h v^j B_j(w).
\]
Repeatedly replacing \(uv\) by \(P(w)\) preserves the total degree bound. For fixed integral \(w\), evaluate at \(u=t,\ v=P(w)/t\) for each unit \(t\), multiplying by \(t^h\). If the class is integral on the local quadric, this polynomial in \(t\) of degree \(\le2h\) is integral at every such unit. The coefficients at degrees \(h+i\) give the values \(A_i(w)\). Interchanging \(u,v\) gives \(B_j(w)\) in the same way, even if \(P(w)=0\).

For \(t_0\ge0\) put
\[
  w_p(t_0)=\sum_{j\ge1}\left\lfloor\frac{t_0}{(p-1)p^{j-1}}\right\rfloor,\qquad
  a_p=w_p(2h)+v_p(h!)+h\,\mathbf1_{p=2}.
\]
Use the first \(2h+1\) positive integers prime to \(p\) as interpolation nodes. Their residue classes run periodically through the \(\varphi(p^j)\) units modulo \(p^j\). For any node the number of *other* nodes equal to it modulo \(p^j\) is at most \(\lfloor2h/\varphi(p^j)\rfloor\). Thus \(p^{w_p(2h)}\) clears the local denominators in every Lagrange coefficient. The recovered \(A_i,B_j\) have degree at most \(h\). Multivariate Newton differences show that \(h!\) times the coefficients of any degree-\(h\) integer-valued polynomial on \(\mathbb Z_p^l\) are integral. Indeed the product of the factorials of the indices of each binomial monomial divides \(h!\). This needs only one such factorial across all coordinates.

The local chart changes are integral over \(\mathbb Z_p\); returning from \(K_{\rm ev}\) to \(K\) at two may add one power of two to each linear coordinate denominator, hence at most \(2^h\) in total. The result is a representative of degree \(\le h\) on \(A_p\) having coefficient denominators cleared by \(p^{a_p}\). For \(p>2h+1\), \(a_p=0\). At compatible primes \(p^{a_p}\le 2^{6h}\): use \(w_p(2h)\le2hp/(p-1)^2,\ v_p(h!)\le h/(p-1)\) and that \(\log p/(p-1)\le\log2\). At an incompatible dyadic prime there are no local points and there is no dyadic denominator restriction.

## From local shells to finite residue tests

First suppose parity is compatible. Let
\[
 M_h=\binom{s+h}{h},\qquad
 V_h=\mathbb Q[z]_{\le h}/(D\mathbb Q[z]_{\le h-2}),
 \qquad W_h=\operatorname{image}(\mathbb Z[z]_{\le h}\to V_h).
\]
For \(h<2\) the relation space is zero. Compute a basis of \(W_h\) and an integral coefficient-polynomial representative for every basis element. This is the ordinary quotient of \(\mathbb Z^{M_h}\) by its intersection with the rational relation space. Compute this **saturated** intersection and then a splitting by Smith or Hermite forms. This handles any common content in \(D\). Localization of this presentation gives the corresponding local lattice.

Put \(E=\prod_{p\le2h+1}p^{a_p}\). The normal-form argument gives
\[
                     W_h\ \subseteq\ \mathcal A_h\ \subseteq\ E^{-1}W_h ,
\]
where \(\mathcal A_h\) is the desired lift module; the same upper bound already holds for all classes integral on every local shell. Local containment in \(p^{-a_p}(W_h)_p\) for all primes gives global containment by the basis of \(W_h\). A single common integral section of the quotient therefore supplies a raw representative \(G/E\) for each candidate in the outer bound.

For each \(p\) with \(a=a_p>0\), put \(b=2a+v_p(2)\). Then
\[
 G/E\text{ is integral at every }D=0\text{ point in }A_p
 \quad\Longleftrightarrow\quad
 G(z)\equiv0\bmod p^a\ \text{whenever }D(z)\equiv0\bmod p^b . \tag{1}
\]
Here the right side may range over ordinary residue vectors \(z\bmod p^b\). For the nontrivial direction, take an integral local \(y\) with \(q(y)\equiv c\bmod p^b\), and use a hyperbolic plane in the **full** \(K_p\). Write \(y=y_\perp+ue+vf\), with integral \(u,v\). Seek \(u',v'\equiv u,v\bmod p^a\) having \(u'v'=uv+(c-q(y))/2\). The added term is in \(p^{2a}\mathbb Z_p\). When \(v_p(u)<a\) keep \(u\) fixed and divide the added term by \(u\) to correct \(v\); likewise with the roles reversed. When both coordinates are multiples of \(p^a\), take \(u'=p^a,\ v'=(uv+(c-q(y))/2)/p^a\). The corrected point belongs to \(y+p^aK_p\) and has exactly grade \(c\). Thus \(G\bmod p^a\) takes the same value there. This proof also covers a class with no nonsingular gradient mod \(p\).

For the converse from these finite tests to a global lift, define the univariate integer-valued polynomial
\[
 C_{p,b}(T)=(-1)^{p^b-1}\binom{T-1}{p^b-1}.
\]
It equals one at zero and vanishes modulo \(p\) unless \(p^b\mid T\), by Lucas's theorem (or the binomial theorem in \(\mathbb F_p[[Z]]\)). The same identity applies to negative integer \(T\) using the formal power series. If (1) holds for every needed prime, then
\[
                \Phi(z)=\frac{G(z)}E\prod_{p\mid E} C_{p,b}(D(z))^{a_p} \tag{2}
\]
is integer-valued on every integer \(z\) and agrees with \(G/E\) modulo \(D\). At each denominator prime either (1) applies or that prime's factor clears the denominator. At other primes all factors are integral. This proves the characterization by exact local-shell integrality.

## Computing every condition simultaneously

At each \(p\mid E\) compute over \(\mathbb Z/p^a\) the module of evaluation rows of the \(M_h\) ordinary monomials of degree \(\le h\) on \(D=0\bmod p^b\). Diagonalize the integral quadratic matrix modulo \(p^b\) into blocks of size at most two under an invertible linear coordinate change and carry along the affine terms. For example choose a coefficient of minimum valuation in the remaining symmetric Gram. After dividing out this power of \(p\), split by a unit diagonal or a unit determinant two-by-two pivot when only an off-diagonal entry is a unit. Eliminate its cross terms in the remaining block at the reduced precision and lift the variable operations to precision \(p^b\). Zero quadratic rows have only affine cost. The constant term is added once. [Dyadic block reduction with affine terms](AFFINE_MODULAR_GRADE_TRANSFORM.md)

For each block enumerate its at most \(p^{2b}\) input residues. Keep, for every achievable grade mod \(p^b\), generators of its evaluation-vector span mod \(p^a\). When adjoining disjoint blocks, grades add; a parent monomial is the product of its two restrictions. The corresponding bilinear operation on the two evaluation rows gives the full evaluation row on their union, with terms of degree \(>h\) omitted. Taking this operation on generating pairs and summing over all residue splits gives exactly the parent span, as all child choices at those grades combine. HNF with \(p^a\) times the coordinate module adjoined reduces every list to polynomial size in \(M_h\). At the root use the requested grade. Apply the known variable change to get the original monomial evaluations, then the integral representative matrix to evaluate the basis of \(W_h\). Equivalently, substitute the change into the basis polynomials before the final pairing. Only one modulus enters each computation. [Weighted polynomial evaluation spans](../../WEIGHTED_FEATURE_WINDOWS.md)

If \(G=\sum_i z_i'G_i\) in the chosen integral basis representatives, impose vanishing under each of those root rows modulo \(p^{a_p}\) on the coefficient vector \(z'\). Integer HNF on the resulting congruence system gives one common solution lattice. Dividing its basis by \(E\) returns precisely \(\mathcal A_h\); there is no iteration over \(E^{\operatorname{rank}W_h}\) candidates or joint physical residue space. Formula (2) lifts its whole basis with one shared gate. For a given \(F\), compute its quotient coordinates, test membership, and if it passes use its \(G/E\) in (2). Coordinates in the present note range over the written affine source; a saturated complement extends them as integral affine coordinates on the ambient lattice if desired.

There are \(O(h+1)\) primes, \(p^b\le2^{12h+1}\) when \(a_p>0\), and at most \(M_h\) generating rows per state. All matrix work, block transforms, polynomial substitutions and bilinear joins have polynomial cost in \(M_h,p^b\) and the written input. The bit bounds follow from integral normal forms, or from residue arithmetic at the individual moduli. The factored output (2) can be written explicitly as a rational arithmetic circuit by using \(p^b-1\) linear numerator factors and the corresponding factorial for each binomial. The logarithms of those factorials are bounded by \(O(p^b b\log p)\). Common coefficient height of the input and output bases is polynomial in \(M_h,h+1,\beta\) by standard integer normal-form bounds. If the input specifies weighted monomials of weighted degree \(\le h\) with positive integer variable weights, intersect their rational span in \(V_h\) with the returned module by HNF, retaining the same price. The recovered representative has bounded ordinary raw degree; its lift uses free radial degree.

If parity is incompatible, the grade parity is constant on \(A\), and \(D\) is odd at every integral point. Do the above calculation at odd primes only. With \(E_{\rm odd}\) as denominator, let \(U\) be the resulting ordinary lattice obtained with integral coefficients divided by \(E_{\rm odd}\). The exact module is \(U\otimes\mathbb Z[1/2]\), because all odd-local conditions remain unchanged under division by two. Each \(2^{-t}\) times a member of \(U\) has a lift from the odd-prime gate multiplied by \(2^{-t}(1-D)^t\), which is integral on the whole affine source and has the correct class at \(D=0\). The exponent for a queried binary-height class costs at most its denominator bit length after expressing it in this basis. For \(h=0\) these arguments give \(\mathbb Z\) in the compatible case and \(\mathbb Z[1/2]\) in the incompatible case.

## Linear and quadratic checks

For an affine-linear \(\ell\), parity compatibility has the sharper exact answer: \(\ell\) must be integral on \(x_0+K_{\rm ev}\), and this condition suffices. At each prime there is an exact-grade local point \(y\): subtract the integral hyperbolic projection of the origin and choose new hyperbolic coordinates \(1,(c-q(x_\perp))/2\). At two the new coordinates are integral because the origin has the right parity. The primitive local kernel \(K_p\cap y^\perp\) has codimension at most \(k+1\) in \(L_p\) and hence contains another hyperbolic pair \(e,f\). Differences of exact-grade points based at \(y\) contain \(e,f\). For every \(w\in K_p\) orthogonal to the pair with \(q(w)/2\in\mathbb Z_p\), they also contain
\[
                      w+e-(\langle y,w\rangle+q(w)/2)f .
\]
It follows that the generated directions are all of \(K_p\) at odd \(p\) and exactly \((K_{\rm ev})_2\) at two, where the reverse bound is grade parity. The integral affine hull at two is \(x_0+(K_{\rm ev})_2\). Thus local integrality forces the stated global condition. On the other parity, if present, the common fractional part of \(\ell\) is either zero or a half. One of \(\ell,\ell+D/2\) is integer-valued on \(A\). On an incompatible affine source only the odd-local condition survives, as above.

There is a genuine degree increase at raw degree two. In a cubic lattice of sufficiently large rank with \(c\) even and no readings, take \(F=x_1\sum_i x_i/2\). The cubic polynomial \(x_1(\sum_i x_i-q(x)+c)/2\) is an integer-valued lift, since each \(x_i-x_i^2\) is even. Any representative of degree at most two differs from \(F\) by a scalar multiple of \(q-c\). Its mixed difference in directions \(e_1,e_2\) at zero is still \(1/2\), impossible for an integer-valued quadratic. The algorithm concerns arithmetic on the entire affine source and does not infer membership of an actual global word on an unoccupied shell.
