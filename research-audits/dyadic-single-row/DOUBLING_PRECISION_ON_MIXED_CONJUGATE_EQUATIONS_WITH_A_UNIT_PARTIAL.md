# Doubling precision on mixed conjugate equations with a unit partial

Let \(n\ge4\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(O=\mathbb Z_2[\zeta_{2n}]\), and \(\pi=1-\zeta_{2n}\). Valuations have \(v(\pi)=1\), \(v(2)=n\). For an odd positive integer \(u\) write \(s_u(\zeta)=\zeta^u\). A list of distinct automorphisms, labelled by positive odd \(u\le D\), defines the slots of an integral polynomial \(P((Y_u)_u)\). Combine slots that are the same automorphism first. Fix a target binary precision \(a\ge1\).

The algorithm below lists **all** \(x\bmod 2^aR\) satisfying \(P((s_u x)_u)=0\bmod 2^aR\) on either residue class modulo \(\pi\) where at least one formal partial is a unit. It costs
\[
  2^{O(D[a+\log(2n)\log(2na)])}\operatorname{poly}(n,a,\operatorname{size}(P)).
\]
Here the polynomial is explicit with integral field coefficients and numerical degree charged, or supplied by a division-free circuit for the modular evaluations and derivatives. A written right-hand side can be absorbed into the constant term. In particular \(D\) fixed and \(a=O(\log n)\) give the strict quasipolynomial clock. For example, the row \(s_3x+s_5x+x^2-b\) passes the formal test in both residues when \(n\ge8\), even though adding the linear coefficients in the residue field gives zero. This theorem takes the equation as input. It supplies neither the row nor the unit-partial condition on an arbitrary occupied branch.

## The integral linear congruence

For \(B_j=O/\pi^j\), a normalized linear row \(L=\sum c_u s_u\) has \(c_u\in O\) with at least one unit. We bound its entire kernel on \(B_j\) by
\[
  |\ker L|\le 2^{O(D(\lceil j/n\rceil+\log(2n)))}.                 \tag{1}
\]
The low-order binomial argument in the independent research note *A uniform kernel bound for small numerical conjugate labels* (root and Zariski threads, frozen SHA prefix eacf5b45) gives the underlying bound for exact linear equations. Here is a finite cyclic algebra proof of the needed integral presentation, followed by a truncation argument. The proof uses no computations with infinite series. For \(n\le2D\) the ambient cardinality \(2^j\) gives (1) directly.

Write \(m=n/2\), \(\sigma=s_5\), and \(\iota=s_{-1}\). The finite algebra \(C\) is free over \(O\) on \(1,S,\ldots,S^{m-1}\), with \(S c=\sigma(c)S\) and \(S^m=1\). It acts on \(B_j\) by \(Sx=\sigma x\). For each \(u\) choose \(\epsilon_u\in\{0,1\}\) with \((-1)^{\epsilon_u}u=1\bmod4\), and choose \(0\le b_u<m\) with \(5^{b_u}=(-1)^{\epsilon_u}u\bmod 2n\). Put \(L_i=\sum_{\epsilon_u=i}c_u S^{b_u}\). The rows of
\[
 F=\begin{pmatrix}L_0&L_1\\ \iota(L_1)&\iota(L_0)\end{pmatrix}
\]
annihilate \((x,\iota x)^t\) whenever \(Lx=0\). Here \(\iota\) acts only on coefficients in the entries.

Set \(T=S-1\). Reduction of \(C\) modulo \(\pi\) is the commutative algebra \(\mathbb F_2[T]/T^m\). Lift the reduced entries by the polynomials in \(T\) obtained by substituting \(1+T\) for \(S\), before truncation. Their determinant in \(\mathbb F_2[T]\) is \(f^2\) where \(f=\sum \bar c_u(1+T)^{b_u}\). For \(J\) the smallest power of two strictly greater than \(D/2\), the exponents \(b_u\) are distinct modulo \(J\). Indeed \(J\mid m\), the signed labels are distinct in an interval of diameter \(<4J\), and \(v_2(5^t-1)=2+v_2(t)\) for \(t>0\). Modulo \(T^J\), the coefficients of the polynomials \((1+T)^b\) depend only on \(b\bmod J\); their first \(J\) rows for \(0\le b<J\) form a triangular invertible matrix. Hence \(d=\operatorname{ord}_T f<J\le D\). Over the DVR \(\mathbb F_2[[T]]\) the cokernel has length \(2d\) by ordinary Smith form. Further quotienting by \(T^m\) can only decrease that length. The finite \(O\)-module of rows \(M=C^2/(C^2F)\) therefore has at most \(2d\) generators over \(O\) by Nakayama. Here finite means finitely generated; no freeness or absence of torsion is required.

Each pair \((x,\iota x)\) as above defines a left \(C\)-map \(M\to B_j\) by evaluation. Its values \(y\) on an \(O\)-generating list of length \(k\le2d\) determine the map and \(x\). Expressing the translates of the generators on the same list yields a system \(\sigma y=A y\) with integral \(A\). It suffices to bound the number of solutions of any such system of size \(k\).

If there is a nonzero solution, let \(h\) be the smallest valuation of any coordinate of any nonzero solution. All solutions are divisible by \(\pi^h\). Dividing by \(\pi^h\) is a bijection to solutions over \(B_{j-h}\) with matrix \((\pi/\sigma\pi)^h A\), among which some solution is primitive. Extend that vector to a basis of the free module over \(B_{j-h}\). The transformed matrix is \(\sigma(U)^{-1}(\pi/\sigma\pi)^h A U\), with first column the first coordinate vector. Projection to the last \(k-1\) coordinates leaves a smaller horizontal system. Each nonempty fiber in the first coordinate has cardinality \(|(B_{j-h})^\sigma|\). Induction bounds the total by \((\max_{1\le t\le j}|B_t^\sigma|)^k\), including the trivial kernel case.

Put \(b=\lceil j/n\rceil\). Every \(B_t\) in this maximum is an equivariant quotient of \(O/2^b\). The cokernel of the additive map \(\sigma-1\) surjects to the corresponding cokernel on a quotient. Kernel and cokernel have equal order on each finite group. On the power basis \(\sigma\) is a signed permutation. Two positive singleton cycles come from exponents \(0,n/2\). For each \(2\le s\le\log_2 n\), exponent indices of additive order \(2^s\bmod n\) form two cycles of length \(2^{s-2}\); the signed product on either is negative by the valuation of \(5^{2^{s-2}}-1\). Thus the fixed group on \(O/2^b\) has size \(2^{2b+2(\log_2 n-1)}\). This proves (1) uniformly for all intermediate precisions.

## The search tree and original words

Start at precision \(j=1\) with the two elements of \(B_1=\mathbb F_2\). Test the value and the partials there; the unit condition persists on every lift. At a retained node \(x_0\bmod\pi^j\) set \(t=\min(j,na-j)\). When \(t>0\), the children are precisely \(x_0+\pi^j z\bmod\pi^{j+t}\), where \(z\in B_t\) solves
\[
 \sum_u P_u'((s_v x_0)_v)\,(s_u\pi/\pi)^j s_u z
        =-P((s_vx_0)_v)/\pi^j\pmod{\pi^t}.
\]
Every omitted term has valuation at least \(2j\ge j+t\). All ratios of uniformizers are units, so the kernel estimate (1) bounds the number of children, including on branches with a singular ordinary Jacobian modulo 2. The actual affine system is solved by additive-lattice Smith or Hermite arithmetic in the power basis. One can form the right-hand quotient by evaluating modulo \(\pi^{j+t}\) and taking its exact inverse image under multiplication by \(\pi^j\) in the quotient. Each element in a nonempty solution coset is enumerated once. Coefficients of \(\pi^j\), the automorphisms, and the lattice presentations have polynomial bit length in \(n,a\). No enumeration of \(O/2O\) is needed. Over all levels, the increments \(t\) sum to \(na-1\) and there are \(O(\log(2na))\) levels. Multiplying the bounds (1), and including the work at empty nodes, gives the stated cost.

For an original cap with an acquired affine integral word chart \(x=x_0+C z\in R\), suppose a full-column-rank bounded score frame has integer scores \(s_0+H z\) with each absolute value at most \(Q\). Suppose also \(C\bmod2\) has full column rank. A leaf gives \(z\bmod 2^a\) by the odd minor, then all scores modulo \(2^a\). With \(2^a>2Q\), centering gives the exact score vector, whose rational inverse yields at most one word. Recompute the full field residue of the reconstructed word and require equality with the trial leaf modulo \(2^a\), including its selected residue branch. Test integrality, cap, nonzero when requested, the exact equation if required, and original membership and metric. This is a complete reader for the indicated branches with every unsuccessful leaf paid. Direct bounded coefficient charts use the identity score map. For a fixed-rank marked source with a paid polynomial-numerical score cap, \(a=O(\log n)\); arbitrary chart heights enter only in the polynomial bit cost. If the chart, row, or qualifying branch is available only under an additional hypothesis, the conclusion retains it. [Original score-frame bounds](../../TIGHT_ORBIT_READINGS.md) · [Two-chart reading precedent](SHORT_FROBENIUS_EQUATIONS_IN_ARBITRARY_HEIGHT_SECTION_COORDINATES.md)
