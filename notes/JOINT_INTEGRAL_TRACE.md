# An exact first-shell integral PSD formulation

An integer positive semidefinite matrix can retain the original congruence jointly, without imposing rank-one equations. Below an explicit prime-dependent energy cap, its existence is equivalent to bounded homogeneous SVP. At the first nonzero shell, every such matrix is already the outer product of a minimum vector. The remaining complexity question is how to find an eligible integral matrix in quasipolynomial time.

[Exact replay](../code/experiments/integral_trace_search.py) · [Hermitian quartic trace formulation](QUARTIC_HERMITIAN_TRACE.md)

## Input and statement

Let \(P\subset\mathbb Z^d\) have prime index \(p\), and let \(G\in\operatorname{Sym}_d(\mathbb Z)\) be positive definite. Equivalently, supply a nonzero row \(\ell\in\mathbb F_p^d\) with
\[
P=\{x\in\mathbb Z^d:\ell x=0\}.
\]
Write \(q(x)=x^{\mathsf T}Gx\) and
\[
\mu=\min_{0\ne x\in P}q(x).
\]
For a positive real cap \(B\), define
\[
\mathcal T_B=
\left\{
M\in\operatorname{Sym}_d(\mathbb Z):
M\succeq0,\quad
0<\operatorname{tr}(GM)\le B,\quad
\ell M=0\pmod p
\right\}.
\tag{1}
\]
The congruence tests every original column of \(M\). Assume
\[
\exp(B/e)<p.
\tag{2}
\]
Then
\[
\mathcal T_B\ne\varnothing
\quad\Longleftrightarrow\quad
\exists\,0\ne f\in P:\ q(f)\le B.
\tag{3}
\]
In particular, if (2) holds at \(B=\mu\), there is the exact set equality
\[
\boxed{\displaystyle
\mathcal T_\mu=\{ff^{\mathsf T}:f\in P,\ q(f)=\mu\}.}
\tag{4}
\]
The two signs of a vector give the same matrix. There are no further matrices on this shell.

For integral caps, the inexpensive sufficient test
\[
B\le\lfloor\log_2p\rfloor,\qquad p\text{ odd},
\tag{5}
\]
implies (2), since \(1/e<\log 2\). Condition (2) gives the full range covered by the theorem.

## Saturating the column space

Take \(M\in\mathcal T_B\) of rank \(k>0\). Let \(U\in\mathbb Z^{d\times k}\) be an integer basis of the saturated column lattice
\[
C=\operatorname{col}_{\mathbb Q}(M)\cap\mathbb Z^d=U\mathbb Z^k.
\]
Because \(C\) is primitive in \(\mathbb Z^d\), there is an integer left inverse \(V\) with \(VU=I_k\). Symmetry and the column-space identity give
\[
M=UDU^{\mathsf T},\qquad D=VMV^{\mathsf T}\in\operatorname{Sym}_k(\mathbb Z),
\qquad D\succ0.
\tag{6}
\]
Thus \(D\) is genuinely integral, even though an arbitrary rational basis of the column space would not give this conclusion.

Let \(G^{1/2}\) denote the positive real square root, used only in the proof. The product of the nonzero eigenvalues of \(G^{1/2}MG^{1/2}\) is
\[
\det D\ \det(U^{\mathsf T}GU).
\]
Both factors are positive integers. AM–GM on its \(k\) nonzero eigenvalues therefore yields
\[
1\le\det D
\le \det D\,\det(U^{\mathsf T}GU)
\le\left(\frac{\operatorname{tr}(GM)}{k}\right)^k
\le (B/k)^k
\le \exp(B/e)<p.
\tag{7}
\]
The last bound follows by maximizing \(t\log(B/t)\) over \(t>0\).

Consequently \(D\) is invertible modulo \(p\). From \(\ell UDU^{\mathsf T}=0\), multiply on the right by \(V^{\mathsf T}\), then by \(D^{-1}\), modulo \(p\). This gives
\[
\ell U=0,\qquad C\subseteq P.
\tag{8}
\]
The original column checks thus hold throughout the saturated column lattice.

## The trace bound forces rank one at the minimum

Let \(\gamma_k\) be the Hermite constant for squared length in real dimension \(k\). Applied to \(C\) with metric \(G\), its defining bound and (7) give a nonzero \(u\in C\) with
\[
q(u)
\le\gamma_k\det(U^{\mathsf T}GU)^{1/k}
\le\frac{\gamma_k}{k}\operatorname{tr}(GM).
\tag{9}
\]
Here \(\det D\ge1\) is essential. We have \(\gamma_1=1\) and \(\gamma_k<k\) for every \(k\ge2\). For the strict inequality, Minkowski's ball bound gives
\(\gamma_k\le4\,\operatorname{vol}(\mathbb B_k)^{-2/k}\). The unit ball strictly contains the cube of side \(2/\sqrt k\) when \(k\ge2\), so this upper bound is strictly less than \(k\).

By (8), the vector in (9) belongs to \(P\). This proves the forward direction of (3). The reverse direction uses \(M=ff^{\mathsf T}\), whose columns are integer multiples of \(f\).

At \(B=\mu\), rank \(k\ge2\) would give \(q(u)<\operatorname{tr}(GM)\le\mu\), a contradiction. Thus \(k=1\). Writing (6) as
\[
M=a\,uu^{\mathsf T},\qquad
a\in\mathbb Z_{>0},\quad
u\in\mathbb Z^d\text{ primitive},
\]
equation (8) puts \(u\) in \(P\), and
\[
\mu\le q(u)\le a\,q(u)=\operatorname{tr}(GM)\le\mu.
\]
Hence \(a=1\), \(q(u)=\mu\), proving (4).

## Primitive vectors, recovery, and exact costs

The rank-one case is transparent even without the full determinant bound. If \(M=a\,uu^{\mathsf T}\), \(u\) is primitive, and \(a<p\), the column congruences imply \(u\in P\). Indeed some coordinate of \(u\) is nonzero modulo \(p\). In particular, energy below \(p\) suffices in this case, because \(q(u)\) is a positive integer. The restriction matters: \(p\,vv^{\mathsf T}\) passes the column checks for every integer \(v\), whether or not \(v\in P\).

In the first-shell setting of (4), every minimum vector is primitive in the ambient \(\mathbb Z^d\). A nontrivial common divisor coprime to \(p\) could be divided out while preserving membership. A common divisor divisible by \(p\) would force energy at least \(p^2\), whereas (2) at \(B=\mu\) implies \(\mu<p\).

Given a first-shell matrix, recovery is polynomial in its written bit size. The gcd of all entries is the coefficient \(a\) above and equals one on the first shell. Choose a positive diagonal entry, take its exact integer square root, recover the remaining coordinates from that column, and verify \(M=uu^{\mathsf T}\), the original congruence, and the energy. Saturation, the integral left inverse, and exact PSD verification also use ordinary rational or integer linear algebra. No square-root matrix needs to be computed.

If the supplied metric is rational, choose a positive common denominator so that \(G_0=cG\) is integral and the applicable cap is \(cB\). Condition (2) must then hold with \(cB\). The prime bound is not invariant under arbitrary rational rescaling.

For the native ideal \(P=(p,\zeta-\omega)\) in coefficient coordinates, take \(G=I_d\) and \(\ell=(1,\omega,\ldots,\omega^{d-1})\). The proof applies at every ring rank because it uses only prime index and integrality. Finding an integer \(M\) satisfying (1) remains the selection problem. A first-shell matrix commuting with a conductor action would give an invariant rational line, which is impossible for an action of irreducible rational degree at least two.

On the degree-eight input \(p=17,\omega=3\), the integer-matrix search found its first nonzero trace at 3. The 16 eligible matrices there represent the 32 signed shortest words. The search also found 120 rank-two matrices at trace 6. It branches on bounded diagonal and off-diagonal entries, checks the native columns and tests positivity on principal prefixes. The independent physical-vector check runs afterward. [Matrix replay](../code/experiments/integral_trace_search.py)
