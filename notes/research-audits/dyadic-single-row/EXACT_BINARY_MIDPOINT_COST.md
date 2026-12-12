# The exact binary cost at half precision

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, and \(\pi=1-X\). Take \(q=2^b\ge4\), \(M=2^c q\) with \(c\ge0\), and \(Q=Mq\). Set \(C^{-1}=1+(q/2)A\bmod qR\) for an arbitrary \(A\in R\); this multiplier is a unit. Consider the prescribed row \(v-(1+MC)u=Q/\pi\bmod QR\) with the ordinary coefficient norm on two tracks.

## Pricing all integer lifts

Work in \(\mathcal B=\mathbb F_2[X]/(X^n+1)\). Put \(P=A+1\) in \(\mathcal B\) when \(c=0\), and \(P=A\) when \(c>0\). Write \(J=1+\cdots+X^{n-1}\), \(\lambda=4^c\), and \(\eta=\lambda+4/q^2\). For each input mask \(x\) put \(e=J+Px\). Write \(|x|\) for Hamming weight and \(|x\cap e|\) for the number of sites where both bits are one. The exact squared affine minimum is
\[
              \frac{q^2}{2}\min_{x\in\mathcal B}
           \left(\eta |x|+|e|-\frac4q |x\cap e|\right).                 \tag{1}
\]

Indeed \(v=u+Mz\) with \(z=Cu+q/\pi\bmod qR\). Every unit fixes the unique nonzero socle element \(q/\pi=(q/2)J\). At fixed integral \(z\), round \(u\) in the class \(C^{-1}z-q/\pi\bmod qR\) to minimize \(2\|u+Mz/2\|^2+(M^2/2)\|z\|^2\). After multiplying by \(2/q^2\) this gives
\[
 \lambda\|z\|^2+4\sum_i\operatorname{dist}(z_i/q+e_i/2,\mathbb Z)^2,
                   \qquad x=z\bmod2.
\]
At fixed parity the second term contributes between zero and one per site. The first term forces \(z_i=0\) at an even site and \(z_i=\pm1\) at an odd site, since every other representative raises its square by at least four. Either odd sign gives the same cost. Substitution gives (1). An optimizing mask yields an integer optimizing word by taking \(z_i=x_i\) and performing the displayed rounding.

## An exact algorithm at small excess

Set \(t=|P|\ge2\). Every output bit in the support of \(Px\) is covered by a translate of the tap set, giving \(n\le t|x|+|e|\). Put \(\theta=1-4/q-\eta/t\). When \(\theta>0\), every mask of normalized cost at most \(\eta n/t+\Delta\) has \(|e|\le\lfloor\Delta/\theta\rfloor\).

For each such \(e\), solve \(Px=J+e\) in \(\mathcal B\). When consistent, the solutions form a translate of \((1+X)^{n-s}\mathcal B\) for \(s=v_{1+X}(P)\). Minimize the separable input cost with coefficient \(\eta-4e_i/q\) at site \(i\). The recursive repeated-root code decoder accommodates these site costs and the known shift. At a length-\(2h\) node the child bits combine by XOR when the modulus exponent is at most \(h\). For a larger exponent the children agree and the surviving exponent decreases by \(h\). Binary polynomial operations find a particular solution, and the minimizing masks trace back to physical words as above. [Repeated-root recurrence](../../manuscript/src/dyadic-decoding/ramified.tex)

Including all failed masks, the cost is polynomial in the input length times \(\sum_{j=0}^{\min(n,\lfloor\Delta/\theta\rfloor)}\binom nj\), with an empty search at negative excess. This gives an exact cutoff decision and a minimum affine word whenever the cutoff contains one. For \(M=q,\ q\ge16\) we have \(\theta\ge31/128\). Thus additive excess \(O(\log n)\) above \((1+4/q^2)n/t\) in normalized units suffices for the target quasipolynomial bound in this family.

When \(\lambda\ge t+1\) the empty mask is optimal at every \(q\ge4\). The normalized score is at least \(n+(\eta-t-4/q)|x|\), with positive coefficient. At \(t=\lambda\), write \(k_i\) for the number of selected translates at \(i\). The leading binary cost is \(\lambda|x|+|e|=n+2\sum_i\lfloor k_i/2\rfloor\). The empty mask certifies optimum \(n\); every collection of disjoint translates ties there. At \(q>4n\) the metric corrections in (1) can select amongst these packings. For example, when every packing has its centers uncovered, (1) selects a maximum-cardinality packing with exact normalized cost \(n-(4/q-4/q^2)|x|\). The ordinary homogeneous graph contains \((q,q)\) of grade \(2q^2\), which matters when a procedure must return a first nonzero graph word. [First-grade comparison under an identity prefix](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md) · [The prescribed affine problem and the first-grade promise](FIXED_SOCLE_TWO_TRACK_CVP.md)

At \(n=16,\ q=256,\ c=1,\ P=X+X^2+X^{14}+X^{15}\), integer rounding in the original row verified (1) at all \(65{,}536\) input masks. The leading optimum was \(16\). The Euclidean minimum was \(522{,}758\), attained by sixteen masks with three centers each. At \(n=8,\ q=32,\ c=0,\ A=X+X^3+X^6\), all 256 masks also agreed. The leading optimum was two and the Euclidean minimum was \(1028\). [General clique reduction using Euclidean ties](ABOVE_HALF_FIXED_SOCLE_PACKING.md)

## What a single last bit can change

In the entire family \(C=1-(q/2)A\bmod qR\) and hence \(H=1+M-(Q/2)A\bmod QR\). The penultimate graph is a product of identical ordinary planes. The two checked affine examples and the clique reduction change only the last binary digit of its tap coefficients. On any such graph there is a direct deterministic \(O(n^4)\operatorname{poly}(\beta)\) algorithm at the actual first grade, including for dense \(A\). Let \(b_0\) be the squared minimum of the planar lattice \(T=\{(x,y)\in\mathbb Z^2:y=(1+M)x\bmod Q/2\}\). Both fine classes lie in \(T^n\) and \(2T^n\) belongs to the zero class. A doubled one-site shortest vector supplies a fine incumbent \(4b_0\). Through that cap there are at most four occupied sites and at most 25 choices at each site by planar packing. Gauss reduction and exact enumeration obtain these local choices in polynomial bit time. Test both original syndromes on every supported combination and keep least words and ties at the first grade. This supplies a first nonzero word for all \(A\) while the minimum of the specified affine class may lie far above that grade. [General support bound for few upper bits](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md)

## Retaining idle signs while raising the kernel minimum

In the clique construction choose the degree large enough that \((t+1)m\le n/2\), where \(m\) is the source vertex count. This still permits polynomial \(n\) for each fixed loss fraction. For one maximum packing, fix the signs of its \(z\)-coefficients. Every uncovered noncenter site has \(z_i=0\) and \(u_i=v_i=\pm q/2\), with either choice independent at each of the \(\ell=n-(t+1)\omega(G)\ge n/2\) such sites. The other coordinates can all be held fixed. Changing \(h\) idle signs changes the lift by a kernel vector of squared length \(2q^2h\).

Consider a finite-index additive subgroup \(K'\) of the homogeneous graph \(K\), keeping the original physical metric. If \(\mu(K')\ge\nu=q^2n/2-2(q-1)\omega(G)\), two distinct lifts in the same \(K'\)-coset have idle-sign distance at least \(n/4\), since \(q>16n\). Hamming balls of radius \(\lfloor(n/4-1)/2\rfloor\) around these strings are disjoint. Each coset therefore retains at most the fraction
\[
   \left(\sum_{j=0}^{\lfloor(n/4-1)/2\rfloor}\binom{\ell}{j}\right)^{-1}
                         =2^{-\Omega(n)}
\]
of these optimal sign choices. All the lifts belong to one \(K\)-coset, so \([K:K']\ge2^{\Omega(n)}\). If \(K/K'\) has exponent \(g\), its pure vectors \(g(qX^i,qX^i)\) also force \(2g^2q^2\ge\nu\). These bounds charge enumeration of guard cosets or uniform sampling of idle signs. An algorithm selecting one compatible lift directly can use the written description of a large-index guard.
