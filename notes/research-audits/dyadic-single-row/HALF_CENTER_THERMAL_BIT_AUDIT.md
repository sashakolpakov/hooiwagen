# A shifted bit can be hard above an explicitly known first shell

Alexander Kolpakov

The complete proof in [*One normalized parity bit at a genuine half-lattice center*](HALF_CENTER_THERMAL_BIT_HARDNESS.md) passes this independent audit, including its fixed-center refinement. It establishes a deterministic one-query NP-hardness result for a **shifted** thermal observable on a canonical rank-two graph, with polynomial numerical modulus and a supplied homogeneous first shell. The center can be fixed as \((0,Q/2)\), rather than supplied independently of the graph. It does not establish hardness of the first minimum or of the centered nonzero-bit problem.

## Source, metric and readout checks

The twin-and-join graph has independence number \(\max(2\alpha(G),2k-1)\), even precisely when \(\alpha(G)\ge k\). Its arbitrary adjacency matrix is represented at Sidon sites \(j_i=i+2mi^2\). Reducing a positive difference modulo \(2m\) recovers the index difference; division then recovers the index sum. The chosen dyadic degree prevents negacyclic collisions.

For the invariant quadratic form \(B\), the diagonal \(d\) exceeds twenty times the off-diagonal row bound. The integer coordinate-optimality inequalities force every minimizer of
\[
 x^\mathsf TBx-(d+1)\langle s,x\rangle
\]
to have coordinates in \(\{-1,0,1\}\), then force zero off the chosen sites and forbid negative selected coordinates. Deleting an endpoint of an occupied edge strictly decreases the remaining subset objective. Hence the minimizers are exactly the maximum independent sets, all have the same coefficient-sum parity, and every opposite-parity word has an integer gap of at least one.

The positive square root \(g\) belongs to the real coefficient algebra; no square root inside the number field is presumed. The binomial series for \(g^{\pm1}\) converges in coefficient \(\ell_1\) norm at ratio at most \(1/20\). This supplies the polynomial-bit coefficient approximations used by the determinant-one rounding. Rounding the elementary shears, rather than the final matrix, preserves their determinant exactly.

At the half-parameter center, the tag is \(b=2y-1\). The only allowed signed monomial tags are \(+1\) and \(-1\); the other scalar roots do not lie in this residue class. The reciprocal tag forces all other tags beyond the relevant cap. On the two surviving tags, opposite closest points encode opposite indicator vectors and therefore the same coefficient-sum parity.

The even alternating cleared factors give \(M\bmod4R=\left(\begin{smallmatrix}1&0\\1&0\end{smallmatrix}\right)\), after prescribing numerators modulo four. Thus the bit of the lattice point \(M(x,y)\) is exactly \(x(1)\bmod2\), while the first physical center is \(t=M(0,1)/2\). In particular the first lane of \(2t\) has even coefficient sum, as required by reflection symmetry. The pivot and determinant prove equality with the canonical graph.

The fixed-center refinement is exact. Write \(M=\left(\begin{smallmatrix}P&A\\R_1&S\end{smallmatrix}\right)\), \(R_1-HP=Qk_1\), \(S-HA=Qk_2\). Then \(\det M=Q\) implies \(Pk_2=1+Ak_1\). Since \(P=1\) and \(A=0\) modulo \(4R\), \(k_2=1\bmod4R\). Hence \(t-(0,Q/2)\) belongs to the graph, and its first lane \(A/2\) is even. Translation by this lattice word preserves the measured parity and carries the whole shifted law to the fixed public center. Prescribing residues modulo four changes only a constant in the rounding error.

The matrix approximation is global, including on translated inputs. It preserves the unit affine gap through the cap and excludes all larger grades by monotonicity. The quarter-grade box bound and the chosen polynomial numerical scale bound the entire wrong-bit tail by less than \(1/100\). The ordinary homogeneous minimum is separately preserved: its full shell is the signed orbit of \(M(1,0)\), since the source first-lane roots cost \(d\), nonroots cost at least \(2(d-r)>d\), and a nonzero homogeneous tag is more expensive still.

This is a mathematical audit of the reduction. It does not report a sampled thermal distribution or a new numerical experiment.

## The exact complexity statement

The elementary twins-and-join construction gives one deterministic many-one NP reduction. More sharply, the Sidon stage itself works on any simple graph, so it directly encodes parity of the maximum independent-set size. That problem is \(\Theta_2^P\)-complete, where \(\Theta_2^P\) is polynomial time with parallel NP queries; see Wagner, [Corollary 6.4 and Table 2](https://doi.org/10.1016/0304-3975(87)90049-1). This is parity of an optimum value, not the parity of the number of witnesses.

There is a matching upper bound on the following explicitly restricted promise problem. Fix a constant \(c\), require \(Q\le n^c\), require the thermal bit to be below \(1/100\) or above \(99/100\), and also promise that every closest lattice word has the corresponding predominant bit. The construction satisfies all these promises.

For any canonical graph in dimension \(D=2n\), \(Q\mathbb Z^D\subseteq L\). Rounding each physical coordinate of \(t\) to a multiple of \(Q\) gives
\[
 4\operatorname{dist}(t,L)^2\le DQ^2.
\]
Since \(2t\in L\subseteq\mathbb Z^D\), every grade \(4\|w-t\|^2\) is integral. Ask, in parallel, for every \(0\le j\le DQ^2\) and both bits whether an appropriate lattice word of grade at most \(j\) exists. These are polynomially many NP queries. Their witnesses have polynomial coordinate bit length, even if the supplied center has large coordinates. The first occupied grade and the alignment promise determine the answer. Thus this aligned promise version is \(\Theta_2^P\)-complete. The upper bound does not follow for a thermal-gap promise alone, where entropy may make the predominant bit differ from the closest-word bit.

For full shifted Gaussian sampling with selectable width, the earlier CVP equivalence is Stephens-Davidowitz, [Corollary 7.2](https://arxiv.org/pdf/1506.07490#page=23). The present construction restricts the target to a genuine order-two class and reads one public bit at fixed temperature. The older repository [orbit-count reduction](../original-target-2026-12-05/continuation/ORBIT_BIT_CVP_HARDNESS_AUDIT.md) uses a different observable.

## Half-centers, primitive centers and first minima are different

For any nontrivial \(t\in\frac12L/L\), reflection \(w\mapsto2t-w\) is a fixed-point-free symmetry of every finite shifted ball and of the Gaussian. Its point counts are even. For an additive parity \(\phi\), if \(\phi(2t)=1\), that symmetry makes the bit exactly fair at every temperature. The audited construction arranges \(\phi(2t)=0\). It does not attempt to use parity of the number of closest points.

An order-two class need not be fixed by the scalar action. In this construction
\[
 (J-I)t=M\bigl(0,(X-1)/2\bigr)\notin MR^2.
\]
It therefore lies outside the rotation-fixed centers of [the primitive-coset problem](../../PRIMITIVE_COSET.md). That problem additionally imposes a short-kernel promise; neither condition follows from \(2t\in L\).

Even a rotation-fixed order-two center need not contain a homogeneous minimum. Let \(L=\Gamma_1(Q)\), \(Q\ge4\) dyadic, \(n\ge8\), and \(s=1+X+\cdots+X^{n-1}\). Then
\[
 t=(s/2,s/2),\qquad 2t\in L,\quad t\notin L,\quad (X-1)t=(-1,-1)\in L.
\]
All displacement coordinates are half-integral, so \(\operatorname{dist}(t,L)^2\ge n/2\). Equality requires each paired pair of lattice coordinates to be simultaneously \((0,0)\) or \((1,1)\), giving exactly \(2^n\) closest points. But \(L\) has squared minimum two, and its index-two \(R\)-overlattice \(L+\mathbb Zt\) still has squared minimum two. Every minimum of that overlattice stays in the old lattice.

There is a legitimate first-minimum implication when an added marked coset has distance strictly below the homogeneous minimum: the enlarged lattice's minima must then come from that coset. The new hard shifted instances provide no such inequality and explicitly supply the shorter homogeneous shell. Likewise, a hardness result for an arbitrary supplied center does not by itself apply to a sampler required only at centers drawn from a particular combiner, or only at a minimum-bearing center. Those center probabilities and promises must be checked.

The implication for the research target is specific: replacing the missing centered nonzero-bit supplier by a generic cold half-centered supplier asks for a known hard shifted computation. This does not settle the unrestricted dyadic SVP problem. It keeps the next algorithmic step focused on the centered bit or on the genuinely promised minimum-bearing centers.
