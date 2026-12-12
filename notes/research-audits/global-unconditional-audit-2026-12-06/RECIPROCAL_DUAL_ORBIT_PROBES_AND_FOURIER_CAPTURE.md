# Reciprocal dual-orbit probes and certified Fourier-family capture

Analytical audit note, 9 December 2026. This specializes the existing reciprocal-orbit basis and signed Hermitian readout to an exact membership test and a positive repair of the fixed-template Fourier example. No mathematical execution was used for this analytical audit. Acquisition of a suitable dual word is a separately charged input operation. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.

## 1. An exact probe in the original marked coordinates

Let n>=4 be dyadic. The input is a positive rational Gram G on L=Z^n, an integral isometry J with J^n=-Id, and a written rational nonzero y in the metric dual L#. Membership in the dual means Gy is integral and is checked. Irreducibility of X^n+1 makes Y=[y,Jy,...,J^(n-1)y] invertible over Q. Compute

    x=(Y^T G)^(-1)e_0.                                      (1)

This is an exact rational linear solve. No field generator, primal word or minimum is supplied. For the proof, put K=Q(zeta_(2n)), R=Z[zeta_(2n)]. A unary field chart presents the metric as q_alpha(u)=Tr(alpha u bar(u))/n. The full Hermitian profile is

    h_y=sum_(0<=j<n) <y,J^j y>_G zeta^j=alpha y bar(y),
    x=y/h_y=1/(alpha bar(y)).                               (2)

The coefficient of zeta^j in alpha u bar(v) is <u,J^j v>_G because the dyadic power basis is orthonormal for normalized trace. Equation (1) gives alpha x bar(y)=1, proving (2). Consequently <J^i x,J^j y>_G is delta_ij for 0<=i,j<n.

Put D=Ry subset L#. The last identity says Rx=D#. Since L subset D#, the single membership test has the exact equivalences

    x in L  <=>  Rx=L  <=>  Ry=L#.                         (3)

Indeed membership of x puts its entire integral marked orbit in L, yielding the reverse containment. The same statement can be checked by integer normal forms on the two orbit lattices. In an ideal chart L=(I,alpha), normalized dyadic trace gives I#=alpha^(-1) bar(I)^(-1). For the integral cofactor ideal C=(y)/I#, equation (2) gives (x)=I/bar(C). Thus reciprocal membership is equivalent to C=R, not merely to small norm or shortness of y. In particular every seed fails this membership test when the unary ideal class is nonprincipal.

## 2. An original-metric minimum certificate after membership

If (3) passes, X=[x,Jx,...,J^(n-1)x] is an actual integral basis of L. Put c=q_G(x)>0 and K_x=X^T G X/c. Its diagonal is one. Set a=max_(i!=j)|(K_x)_ij|. If a=0, K_x=Id and the test passes. Otherwise compute N_*=floor(1/(8a)); reject if N_*<1, and test

    K_x >= (.99/N_*) Id in Loewner order.                   (4)

The off-diagonal inequality a<=1/(8N_*) holds by definition. If any integer N>=1 satisfies a<=1/(8N) and K_x>=(.99/N)Id, then N<=N_* and (4) holds. Thus no numerical scan or supplied parameter is needed. These conditions certify that the complete original first shell is exactly {+/-J^j x:0<=j<n}, of energy c. Indeed, for z in Z^n let b=||z||_2^2. If b>=2N_*, its normalized energy is at least .99b/N_*>=1.98. If 2<=b<2N_*, then ||z||_1<=b, and its energy is at least b-(b^2-b)/(8N_*)>3b/4>1. The remaining nonzero case b=1 consists precisely of the signed axes. The a=0 case is immediate. No assertion of minimum energy is made from membership alone.

Given a finite written dual-word bank, apply (1), (3) and (4) to every seed, rejecting zero or nondual inputs first. A passing seed returns a certified complete first shell. A bank with no passing seed reports a miss. Every false seed and failed test is priced. The matrix powers, inverses, lattice membership, rational semidefinite tests and output verification take polynomial time in n and the original bit heights of G,J and the bank. The binary length of N_* is polynomial in those heights. Determinant bounds for matrices of polynomial size give a fixed exponent on the original heights. The total cost is the charged bank-acquisition cost plus its size times this polynomial; there is no numerical scan over unknown field coefficients.

## 3. A bounded coefficient search with a nontrivial cofactor

Membership of x is unnecessary for a different, still exact positive test. For every valid seed, E=Rx=(Ry)# contains L, X is a basis of E, and A=X^(-1)L is an actual sublattice of Z^n. Compute it from X^(-1)Z^n; its entries are integral because X^(-1)=Y^T G. Form K=X^T G X/c as before, with c=q_G(x), diagonal one and a=max_(i!=j)|K_ij|. Acquire a positive dyadic ell with K>=ell Id by exact rational semidefinite tests. Explicitly choose a power of two ell_0<=1/Tr(K^(-1))<2ell_0 and binary-search the powers ell_0,2ell_0,...,1 for the largest passing value ell. Then ell<=lambda_min(K)<2ell. This requires only polynomially many bits and polynomial time, not numerical iteration up to an inverse eigenvalue.

For a written numerical integer s>=1, enumerate every nonzero z in Z^n with q_0(z)<=s, retain exactly those with Xz in L, and reject the seed if the retained list is empty. This list is covered by the (2n+1)^s signed-atom strings since ||z||_1<=q_0(z). Let U be the smallest retained normalized energy z^T K z and B=floor(U/ell). If B<=s, the list already contains the complete original first shell. If B>s, define f(b)=b-a(b^2-b) and test

    f(s+1)>U and f(B)>U.                                   (5)

These two endpoint inequalities suffice. Every original word of energy at most cU has integer coefficient energy b<=B by the spectral bound. For integer coefficients, ||z||_1<=b gives z^T K z>=f(b). The function f is concave, including the affine case a=0, so (5) excludes every integer b in [s+1,B]. Hence minimizing the retained list and keeping its ties returns the COMPLETE original first shell. No bound on [E:L], no principal-source assumption and no factorization enter this certificate. Both endpoints have polynomial binary height. All enumeration and failed seed tests cost (2n+1)^s times a polynomial with fixed original-height exponent, after the separately charged seed bank. Thus s=O(log n) gives a quasipolynomial conditional search.

There is a particularly simple s=3 specialization of the Fourier inequalities. If K>=(.99/N)Id and a<=1/(8N) for some N>=100, any retained word of coefficient energy at most three has normalized energy at most 3+3/(4N). For 4<=b<4N, f_0(b)=b-(b^2-b)/(8N) is increasing and is at least 4-3/(2N). For b>=4N, the spectral lower bound is at least 3.96. Both exceed 3+3/(4N). Therefore a nonempty retained list of O(n^3) words certifies the original complete first shell even with a nontrivial cofactor. These inequalities can be tested using the input-derived N_* from Section 2 when N_*>=100. They exhibit an actual repair beyond the cofactor-unit gate; they do not guarantee that an arbitrary reduced dual basis supplies such an overchart or that the retained list is nonempty.

## 4. A full-Gram repair on the growing-minimum Fourier family

The [Fourier companion](FIXED_TEMPLATE_QUARTIC_CATALOGUES_ON_FOURIER_GRAM_SOURCES.md), whose reviewed private predecessor has SHA256 `6e4e083865b42e02085c3f719cdfa1ba9a5cb55907f21c86116a51ee40941a11`, constructs (R,q_alpha) with ordinary Gram H, N=ceil(n^(1/4)), and complete dual first shell {+/-alpha^(-1)zeta^j}. For any acquired word y in this shell, (2) returns the corresponding x=+/-zeta^j. Its orbit Gram is H, up to a signed cyclic reordering, and satisfies (4). The algorithm therefore certifies all original minima. This family has mu/g>(2/3)sqrt(N), even though every logarithmic tuple from the fixed coefficient-template unit bank has residual greater than .3.

Only (G,J,y) enters the repair. Any hidden integral change of coordinates transports (1), membership, the orbit Gram and the output exactly. A common positive rational metric rescaling transports a dual seed inversely and leaves (1)'s primal output unchanged. Thus the repair does not require naming a visible primal root or a hidden field coordinate. It does require that a suitable dual seed be acquired: a supplied shortest cyclic dual frame is enough on this family, whereas an arbitrary short full dual frame is not asserted to contain such a seed. This note does not provide an unrestricted shortest-dual acquisition algorithm.

## 5. Prior credit and scope

[DUAL_ORBIT_TRACE_SVP.md](../../DUAL_ORBIT_TRACE_SVP.md), SHA256 `55286a4b9a8522d53dd31b344aa3fc686d2a856614db31d729058e6fbcafc789`, already constructs the reciprocal lattice (Ry)# and its reciprocal orbit basis from a supplied nonzero dual probe, before its separately priced ball enumeration. Equation (1) is that inherited basis operation, not a new inverse algorithm. [COMPLEMENTARY_SIGNED_READINGS.md](../dyadic-single-row/COMPLEMENTARY_SIGNED_READINGS.md), SHA256 `8c333cf0146af05e58067edc04c139c3137bf10c97f3967bf29bc45238c9bf1b`, gives x=y(C_y+iS_y)/(2h_y). Its target (C_y,S_y)=(2,0) is exactly (2); although written there for a primal probe, the algebra is unchanged for any nonzero rational field vector. Original membership must still be tested.

[HIDDEN_DIAGONAL_DOMINANCE.md](../../HIDDEN_DIAGONAL_DOMINANCE.md), SHA256 `e117da4f0552d473e054f16dd62ed43acadd40058357bad62102a084351cb0cd`, supplies the same intrinsic full-Hermitian-profile convention and earlier original-metric certification after a generator is acquired. The elementary membership equivalence and the specific Fourier-family certification are reproduced here without an operative call to those algorithms.

Reciprocal membership says that an actual generator has been found, not that it is shortest. For example, in coefficient metric on R, the dual unit y=1+sqrt(2) passes membership but gives x=sqrt(2)-1, of energy three, while the minimum is one. On a nonprincipal ideal no seed can pass (3), whether it comes from an ordinary reduced dual basis, combinations of that basis, or a different bank. This is an exact limitation of that membership gate, not a limitation of general seed-based reconstruction: Section 3 instead keeps the actual cofactor membership. A deterministic polynomial bank obtained from an ordinary reduced dual basis can be tested by all these operations, but no unconditional hit for that bank has been proved. General Gram-adapted rows and noncyclic basis acquisition remain open routes. The positive family repair neither restores the fixed-template radius guarantee nor excludes other completion methods.

Full analytical coverage through (5), Sections 1--5. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.
