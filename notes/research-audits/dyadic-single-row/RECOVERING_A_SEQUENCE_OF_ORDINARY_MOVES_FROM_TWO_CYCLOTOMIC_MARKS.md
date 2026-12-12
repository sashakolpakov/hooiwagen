# Recovering a sequence of ordinary basis changes from two marks

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\). The two written rational vector spaces \(V_1,V_2\) carry marks \(J_1,J_2\) defining \(K\)-actions. Thus each is a direct sum of copies of \(K\) over \(\mathbb Q\), with \(\zeta_{2n}\) acting by the specified matrix. Let \(F:V_1\longrightarrow V_2\) be any written rational linear map. An intertwiner is a rational matrix \(A\) satisfying \(J_2 A=A J_1\), equivalently a \(K\)-linear map.

There is a classical randomized polynomial-bit algorithm for the following recovery problem. If some intertwiner \(A\) satisfies \(\operatorname{rank}_{\mathbb Q}(F-A)<n/2\), the algorithm recovers it with probability at least \(3/4\) per trial. Every returned matrix is verified, and a failed trial may be repeated independently. Neither the error rank nor its row or column space is given. The degree threshold is independent of the two native ranks. The proof works for any number field acting via the same written primitive element on both spaces.

This is a decoding problem for the rank distance between matrices. The minimum nonzero ordinary rank in the space of intertwiners is at least \(n\). There is a substantial literature on rank-metric decoding over fields of characteristic zero, including cyclic and general Galois extensions. The multiplication-and-linear-system proof below uses the field action directly. [Augot, Loidreau and Robert on generalized Gabidulin codes](https://arxiv.org/abs/1703.09125) · [Augot, Couvreur, Lavauzelle and Neri on arbitrary Galois extensions](https://arxiv.org/abs/2006.14489)

## One polynomial in the marks identifies the error image

For rational coefficients \(t_0,\ldots,t_{n-1}\), write \(p(Z)=\sum_{j<n}t_j Z^j\). Compute the ordinary matrix

\[
                    C=p(J_2)F-Fp(J_1).
\]

Writing \(E=F-A\), we also have \(C=p(J_2)E-Ep(J_1)\). Put \(e=\operatorname{rank}_{\mathbb Q} E\). The case \(e=0\) is decided by checking the intertwining equation on \(F\). For \(e>0\) factor \(E=UV\) over \(\mathbb Q\), with \(U\) having \(e\) independent columns and \(V\) having \(e\) independent rows. These factors are used only in the proof.

A rational space \(S\subset K^r\) of dimension \(e\) with \(2e<n\) is disjoint from its translate \(\lambda S\), apart from zero, for generic \(\lambda\in K\). To see this, choose a rational basis \(s_1,\ldots,s_e\) of \(S\). If \(\lambda s=s'\ne0\) for \(s,s'\in S\), choose a coordinate \(j\) with \(s_j\ne0\). Then \(\lambda=s'_j/s_j\). In the power basis of \(K\), all \(n\) coordinates of this ratio are rational functions of at most \(2e\) scalar parameters, the rational basis coefficients of \(s,s'\). Division uses the inverse of multiplication by \(s_j\), whose determinant is nonzero at every nonzero field element. As \(2e<n\), those \(n\) rational functions are algebraically dependent. For each choice of a nonzero coordinate projection this yields a nonzero polynomial vanishing on all the corresponding bad rational parameters \(\lambda\); evaluation is legitimate whenever the denominator is nonzero. The finite union over projections lies in a proper algebraic subset of the \(n\)-dimensional coefficient space. We may exclude zero as well. Equivalently, there is a rational \(\lambda\) for which \(S+\lambda S\) has dimension \(2e\). The rational dual of a \(K\)-space is also a direct sum of field copies for the right multiplication action, by the nondegenerate trace pairing.

Apply this argument both to the column space of \(U\) and to the row space of \(V\) on the dual. A common rational choice \(\lambda=p(\zeta_{2n})\) works, since a finite union of proper polynomial zero sets cannot cover \(\mathbb Q^n\). For that choice in the factorization

\[
          C=\begin{bmatrix}p(J_2)U&U\end{bmatrix}
               \begin{bmatrix}V\\-Vp(J_1)\end{bmatrix},
\]

the left matrix has full column rank \(2e\) and the right matrix has full row rank \(2e\). Consequently \(\operatorname{rank}C=2e\). Whenever this equality holds, \(\operatorname{im}E\subseteq\operatorname{im} C\) by the same factorization.

Although the ratio polynomials served to prove existence, there is no need to form them or estimate their degrees. A nonzero \(2e\)-minor of the **computed pencil** \(C\) is a polynomial in the \(t_j\) of degree at most \(2e\). Independent uniform draws from \(\{0,\ldots,4n-1\}\) avoid its zero set with probability at least \(1-2e/(4n)>3/4\), by the elementary polynomial zero bound.

Compute \(S_C=\operatorname{im} C\) and solve the rational linear system

\[
          J_2 X=XJ_1,\qquad \operatorname{im}(F-X)\subseteq S_C .
\]

The second condition consists of ordinary linear equations obtained from the left nullspace of \(C\). On the full-rank event \(A\) solves the system. Two solutions differ by a \(K\)-linear map whose image lies in \(S_C\). Any nonzero such map has ordinary rank at least \(n\), while \(\dim S_C=2e<n\). Thus the solution on this event is unique. Return a unique solution only after checking both the intertwining equation and \(\operatorname{rank}(F-X)<n/2\). In fact two intertwiners cannot meet that radius anywhere, because the rank of their difference would be less than \(n\). An unsuccessful draw or an input outside the promised radius can never produce a false positive. All matrix powers up to \(n-1\), evaluations, row operations and verifications have polynomial bit complexity by rational minor bounds. Prescribed failure probability \(\delta\) costs \(O(1+\log(1/\delta))\) trials.

For a known upper bound \(k<n/2\) there is also a deterministic search of cost \((2+n+k)^{O(k+1)}\operatorname{poly}(\beta)\) where \(\beta\) includes the written matrices. A polynomial of total degree at most \(2k\) has a nonzero monomial supported on at most \(2k\) variables. Restrict to its support by setting the other coordinates to zero, and test the grid \(\{0,\ldots,2k\}\) on those variables. Trying all supports and these small grids hits a nonzero minor whenever the true error has rank at most \(k\). In particular \(k=O(\log n)\) permits deterministic recovery within the strict quasipolynomial budget.

## Consequence for shortest words and for compositions

For a reference mark and a source mark in ordinary integral bases of equal dimension, take the proposed alignment to be the identity. Suppose the actual change of basis \(A\) from reference coordinates to source coordinates is a product of \(k<n/2\) integral unimodular matrices \(B_j\), each satisfying \(\operatorname{rank}(B_j-I)\le1\). Telescoping the product shows \(\operatorname{rank}(A-I)\le k\), even when the intermediate changes fail to commute or have large coefficients. The two marks therefore recover the entire change of coordinates. The algorithm does not identify individual factors. It checks integrality and determinant \(\pm1\) on the recovered matrix.

When the reference is the usual shift on a free module, the reference mark is specified by the degree and rank alone. With the input Gram \(G\) the algorithm now has the exact Gram \(H=A^\mathsf{T}GA\) in those reference coordinates. A verified solver on \(H\) transports all of its winners back by \(A\). For example a directly testable condition is that \(H\succeq\lambda I\) and \(\min_j H_{jj}\le L\lambda\) for a positive rational \(\lambda\) and \(L=O(\log(2n))\). Take \(L\) to be a fixed integer bound and try \(\lambda=\min_j H_{jj}/L\). Every first has integer coefficient vector of squared norm at most \(L\), giving exact search by sums of at most \(L\) signed coordinate vectors. No base Gram, shortest word or list of moves is supplied. A reference whose useful coordinates instead exhibit a solved split, tensor, or arithmetic family can use its own priced test and solver. A proposed \(F\) other than the identity and a finite bank of reference marks can likewise be used with their actual construction costs.

This last check matters. In a presentation already carrying the reference mark, the identity map always passes the rank test and the transported Gram can still be an arbitrary invariant positive form. The rank-recovery theorem gives a transformation and an exact objective. Its conclusion about shortest words requires a solver in the recovered coordinates.

## Sharpness and additional reported information

The strict half-degree bound is sharp for recovery of the change of basis from one proposal and the marks. In two cubic tracks begin with the same mark \(J\) on both sides. Define \(N(u,v)=(v,0)\) and let \(P\) project the second track's coefficient vector onto its first \(n/2\) positions (and kill the first track). Both \(A_0=I\) and \(A_1=I+N\) are integral unimodular intertwiners. The proposed \(F=I+NP\) is also unimodular. Both \(\operatorname{rank}(F-A_i)=n/2\). In target coordinates changed by \(F^{-1}\), the proposal is \(I\), the target mark is \(F^{-1}JF\), and the two true candidates differ from the identity by disjoint sets of \(n/2\) elementary cross-track shears, with opposite signs on the two sets. Pulling the cubic target metric back by \(A_0\) and \(A_1\) in the initial coordinates gives different reference Grams. Specific extra metric information can still select a candidate.

One measured extension can use several certified sums of error spaces. Suppose an upper bound \(e\) on the rank error is available. Any observed commutator of rank \(2e\) contains the true error image, whether or not \(2e<n\). Take the intersection \(S\) of the images of any such commutators. The same linear system has at most one solution if
\[
                     \bigcap_{j=0}^{n-1} J_2^{-j}S=0 .
\]
Here \(J_2^{-j}S\) denotes the preimage under \(J_2^j\). The intersection is the largest \(K\)-subspace contained in \(S\), since \(J_2^n=-I\). Compute it by ordinary rational elimination. Thus a successful measurement still permits exact recovery in some higher-rank cases beyond the uniform radius. No general probability for this extra test is needed in the preceding result.
