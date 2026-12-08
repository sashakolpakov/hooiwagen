# Full-rank determinants at the last empty grade

Fix \(c>0\). Let \(I\) be any canonical unitary ideal lattice of sufficiently large dyadic degree \(n\), with squared minimum \(T\ge cn\). Thus \(I\bar I=R_n\) and the squared length is normalized trace of \(w\bar w\). This metric is integral, its covolume is one, and \(cn\le T\le n\) by Minkowski's cube bound. Such classes exist in every sufficiently large dyadic degree, with polynomial-bit representatives. [Canonical class minimum theorem](../../IDEAL_CLASS_MINIMUM.md)

Consider the first homogeneous matrix problem in the half-field product representation of \(I\). Write \(\zeta=\zeta_{2n}\), \(\eta=\zeta^2\), \(u=\zeta-\zeta^{-1}\), \(\theta=\zeta+\zeta^{-1}\), \(F=\mathbb Q(\eta)\), \(E=\mathbb Q(u)\), and \(H=F\cap E=\mathbb Q(\eta+\eta^{-1})\), of degree \(d=n/4\). This representation is isometric to \(I\) after a norm-one transport and extension of the product ideal to \(R_n\). Its first branch on \(X\in M_2(O_H)\) is
\[
       Q(X)=\operatorname{av}_H\operatorname{tr}(G_F X G_E X^{\mathsf T}).
\]
The input binary Gram matrices come from relative oriented bases of unitary child ideals \(C_F,C_E\). In particular every nonzero integral matrix here has cost at least \(T\), even if the second branch contains the only parent minimum. [Half-field product order, equation (3)](../../HALF_FIELD_PRODUCT_ORDER.md)

**Theorem.** For every such input and every such oriented presentation there are \(\exp(\Omega_c(n))\) distinct determinant ideals, even up to rational scaling and Galois conjugacy, with the following properties.

* Each has a rationally primitive totally positive generator \(\delta\in O_H\) with trivial Galois stabilizer even as an ideal. At all real places \(\delta_v\) lies between \(7a^2/8\) and \(9a^2/8\), with \(a=\lfloor\sqrt T/2\rfloor\).
* For each constructed determinant one can choose a totally positive \(h\in R_n\cap K_n^+\) with exact normalized trace **\(T-1\)**. For these same \(h,\delta\), the input has solutions in \(M_2(O_{H,v})\) at every finite place and in \(M_2(\mathbb R)\) at every real place. The equations prescribe both the determinant and the Hermitian product \(w\bar w=h\) of the corresponding matrix word. Every finite solution used here has unit first Smith factor, hence cyclic cokernel. The determinant identity \(w\bar w-\sigma(w\bar w)=2u^2\theta\,\det X\), for \(\sigma(\zeta)=-\zeta\), therefore also holds with the supplied \(h,\delta\). The mean absolute size of \(2u^2\theta\delta\) is \(\Theta(T)\).
* No nonzero integral matrix in the input represents any one of these pairs. Their trace is below the true parent minimum.

Different pairs may have different \(h\); the theorem concerns a search over determinants and profiles at a **known exact grade**. The examples have the same sign pattern, common scale to within a fixed factor, and the same primitive Smith type. They give a lower bound for explicitly listing all candidates surviving the indicated local tests. A global arithmetic test or an algorithm that prices many determinants at once could discard them together.

## Transport from the standard binary forms

Use the standard relative bases \((1,\eta)\) and \((1,u)\). A matrix
\[
        X=\begin{pmatrix}a&1\\ v&\ell\end{pmatrix}
        \quad\hbox{represents}\quad w=a+u+\eta v+\eta u\ell .
\]
At a finite \(H\)-place each \(C_D\), \(D=F,E\), has a local generator of norm one. At a conjugation-fixed prime the valuation has to vanish, so use one. At a split pair choose a uniformizer power and its inverse in the two copies of the local base field. Multiplication by this generator is an isometry of the relative trace form and has determinant one over the local base. In the standard and oriented input bases its change of coordinates belongs to \(\mathrm{SL}_2(O_{H,v})\). Acting on both factors transports \(X\) by left and right determinant-one matrices. This preserves the full local Smith type and \(\delta\). The physical word is multiplied by the product of the two local norm-one scalars, preserving \(h=w\bar w\) as well. At real places the two pairs of oriented bases span the same spaces and the identity on the field tensors gives the corresponding determinant-one real coordinate changes. Thus it suffices to construct the matrices in the standard forms. These local changes of basis are allowed to differ from place to place.

## Exponentially many choices in a fixed archimedean box

Put \(C_j=\eta^j+\eta^{-j}\). The elements \(1,C_1,\ldots,C_{d-1}\) form an integral basis of \(O_H\), by the monic Chebyshev recurrences in \(C_1\). Each \(C_j\) has absolute value at most two at every embedding. Reserve \(C_1\) and five distinct even-index elements \(C_{j_0},\ldots,C_{j_4}\) with \(2\le j_i<d-1\), e.g. \(j_i=2,4,6,8,10\). We construct \(\exp(\Omega_c(n))\) elements \(\ell\) such that their \(C_1\) coefficient is one, their reserved even coefficients vanish, and \(|\ell_v-a|\le a/16\) at every real embedding.

Choose \(m_0=\lfloor\gamma a^2\rfloor\) other distinct basis elements, where \(\gamma>0\) will be a sufficiently small constant depending on \(c\). For independent fair signs \(s_j\) on these positions put \(Z_v=\sum_j s_j C_j(v)\) and \(Y_v=\operatorname{round}(Z_v/\Delta)\), \(\Delta=a/16\), with a fixed tie rule. Hoeffding's bound and \((k-\tfrac12)^2\ge k^2/4\) for integers \(k\ge1\) give
\[
        \Pr(|Y_v|\ge k)\le2e^{-A k^2},
        \qquad A=\frac{\Delta^2}{32m_0}.
\]
In natural logarithms the entropy satisfies \(H(Y_v)\le O(Ae^{-A/2})\) for \(A\ge2\). Indeed, relative entropy against the probability mass proportional to \(e^{-A|k|/2}\) gives an upper bound \(\log\sum_{k\in\mathbb Z}e^{-A|k|/2}+(A/2)\mathbb E|Y_v|\); sum the displayed tails. Because \(a^2=\Theta_c(n)\) and \(A=\Theta(1/\gamma)\), one can choose fixed \(\gamma\) so small that the \(m_0\) positions exist and \(d\,O(Ae^{-A/2})\le m_0\log(2)/2\) for all sufficiently large \(n\). Entropy is subadditive over the \(d\) embeddings. A joint bin thus has probability at least \(2^{-m_0/2}\), since maximum point mass is at least the exponential of minus entropy. It contains at least \(2^{m_0/2}\) sign words.

Fix \(s^0\) in that bin. For its members \(s\), form distinct integral elements
\[
          \ell=a+C_1+\sum_j\frac{s_j-s_j^0}{2}\,C_j .
\]
The two unrounded sums in one bin differ by at most \(\Delta\), hence \(|\ell_v-a|\le2+\Delta/2\le a/16\) eventually. This counting argument requires no random choice of the input lattice.

## Reaching the exact grade without losing the determinant information

Start with \(w_0=a+u+\eta u\ell\). The word \(1+\eta u=1-\zeta+\zeta^3\) has squared coefficient length three. Since \(|u|\le2\) at every embedding, the length of \(w_0\) is at most \(\sqrt3\,a+2+a/8\). Its squared length is therefore less than \(T-3\) for sufficiently large \(T\). Put \(D=T-1-q_0(w_0)\), let \(v_0\in\{0,1\}\) be the parity of \(D-2\), and choose integers \(b_i\) by the four-square theorem so that
\[
      2\sum_{i=1}^4 b_i^2=D-2-v_0^2 .
\]
If explicit representatives are desired, exhaustive search in four integer intervals of length \(O(\sqrt T)\) takes polynomial time here since \(T\le n\). Put
\[
       v=v_0+C_{j_0}+\sum_{i=1}^4 b_i C_{j_i}.
\]
The word \(\eta v\) has only even \(\zeta\)-sites. Its coefficient at site zero vanishes, since every \(j_i\) is distinct, at least two, and lies away from the seam. The monomials \(\eta,\eta^{1+j_i},\eta^{1-j_i}\) are all distinct even up to negacyclic sign, so \(q_0(\eta v)=v_0^2+2+2\sum b_i^2=D\). The remaining terms \(u+\eta u\ell\) have only odd sites. Consequently \(q_0(w_0+\eta v)=T-1\), as required. The standard matrix contains an entry one, and elementary operations give a presentation of its cokernel as \(O_H/(\delta)\), with \(\delta=a\ell-v\).

At every embedding \(|v_v|\le3+2\sum|b_i|\le3+4\sqrt T\). For large \(T\) this and \(|\ell_v-a|\le a/16\) put \(\delta_v\) between \(7a^2/8\) and \(9a^2/8\). The nonzero algebraic integer \(2u^2\theta\) has geometric mean absolute value at least one and absolute value at most sixteen everywhere, proving the determinant-size assertion. The coefficient at the reserved \(C_{j_0}\) is exactly \(-1\), so the rational content of \(\delta\) is one. The coefficient at \(C_1\) is exactly \(a\). The unique involution of the cyclic 2-group \(\operatorname{Gal}(H/\mathbb Q)\) acts by \(C_j\mapsto(-1)^j C_j\). Hence \(\delta\) has trivial stabilizer as an element.

Different sign words give different \(\delta\), because \(v\) has no coefficient on any variable sign position. The quotient of any two constructed generators, including any conjugate of either, lies at every embedding in \([7/9,9/7]\). If it were a unit other than one, subtracting one would give a nonzero algebraic integer of absolute norm strictly less than one. It follows that equality of their ideals entails equality of the generators; the same argument gives trivial stabilizer for the ideal. A rational rescaling between their ideals must be a sign, since both generators are rationally primitive. Explicitly, for a reduced positive fraction \(p/q\), integrality of the new generator up to a unit forces \(q\) to divide the old generator, and primitivity of the new one then forces \(p=1\). Dividing the resulting count by the at most \(d\) conjugates still gives \(\exp(\Omega_c(n))\) inequivalent ideals.

This calculation uses the special binary Gram matrices in the half-field construction, including their finite-place integral structures. The standard matrices realizing the pairs lie in the standard product order, not in the high-minimum global input. Nothing here bounds the complexity of a global determinant-constrained optimizer or proves hardness of exact SVP.

## An explicitly indexable subfamily

Given \(T\), one can produce a superquasipolynomial subfamily with deterministic polynomial delay, bypassing the entropy argument. Take \(\ell=a+C_1+\sum_{j\in S}C_j\), with \(S\) any \(\lfloor a/64\rfloor\)-element subset of the unreserved even indices. Then \(|\ell_v-a|\le 2+2\lfloor a/64\rfloor\le a/16\) for large \(n\). Use the exact grade adjustment above. Ordinary subset indexing and four-square search cost polynomial time per output. There are \(\exp(\Omega_c(\sqrt n\log n))\) choices. Here the odd-index part of \(\delta\) is exactly \(aC_1\). Galois reindexing preserves index parity and sends \(C_1\) to a signed basis element. Since \(C_1\) generates \(H\), equality up to conjugacy of two constructed generators forces the identity automorphism. The primitivity and unit arguments above therefore give distinct principal ideals even after rational scaling and Galois conjugation are allowed.
