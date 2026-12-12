# A local-global obstruction at squared length six

There are free even unimodular lattices of dyadic ring rank two with squared minima **six and eight** that are isometric at every completion with both their ring action and their quaternionic isometry preserved. Every shortest vector in the first has the same prescribed nonconstant Hermitian value. In a separate pair with minima **six and eighteen**, the positive lattice has exactly one winning quaternion neighbor among exponentially many locally indistinguishable choices at three.

## Comparing marked graphs locally

Write \(R=\mathbb Z[\zeta_{2n}]\) and \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). Let \(U=A/\bar A\) be a fractional ideal with \(A\) supported away from two and three. The canonical Hermitian lattice \(U\) is unimodular. Apply the [scalar discriminant graph](RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md) to \((U,cq_0)\), with \(c=1\) or \(3\), using the conjugate second lane. Put \(R'=\mathbb Z[\zeta_{2N}],\ N=nt\), where \(t\) is the chosen dyadic enlargement. One can use the same slope and \(t\) on every such source for fixed \(c,K\). Indeed doubling the metric gives discriminant exponent \(2c\) and the modulus is \(4c\). A nonzero rational integer in \(U\) coprime to \(4c\) generates \(U\) locally at the bad places. Taking this element for the semilocal generator gives \(\ell=\bar a/a=1\). Write \(g\) for the resulting graph slope, satisfying \(g\bar g=-1\bmod 4cR'\).

The two primal lanes are \(UR'\) and \(\bar U R'\), and the full graph has Hermitian metric \(2c(x\bar x+y\bar y)\). The map \(S(x,y)=(-\bar y,\bar x)\) preserves the graph. At the gluing primes the equation \(y=gx\) in discriminant coordinates implies \(\bar x=-g\bar y\); elsewhere membership is just the separate lane condition. In particular \(S^2=-1\), and \(Sz=az\) for \(0\ne z\) would imply \(a\bar a=-1\). Every nonzero \(z\) and \(Sz\) therefore span the full space over the fraction field of \(R'\). Applying this to a shortest vector proves ordinary well-roundedness.

At two and three all input ideals are literally \(R\) locally, so the graphs agree there. At every other rational prime \(p\), write \(A_p=a R_p\) in the product of the local DVRs. Then \(b=a/\bar a\) generates \(U_p\) and \(b\bar b=1\). Multiplication by \(\mathrm{diag}(b,\bar b)\) identifies the local pure lanes for \(R\) and \(U\), preserves the whole Hermitian form, and commutes with both the marking and \(S\). The same construction works after extension to \(R'\). At infinity all the models have the same form. Consequently every local representation number or representability condition for any supplied Hermitian value agrees between the models. The conclusion uses full marked isometry, beyond equality of ordinary genera.

## An explicit nonconstant value on the six-shell

Take \(n=512,\ c=1\). Use \(P=(34303,\zeta^2-\zeta-1)\), \(U_+=P/\bar P\) and \(f=1+\zeta-\zeta^2\). The prime \(P\) has norm \(34303^2\), its residue root has order 1024, and \(P\ne\bar P\). Every nonintegral word of \(U_+\) has denominator \(\bar P\). The bound \((34303^2)^{12}<2^{512}\) excludes such words through squared norm three. An integral word must lie in \(P\); the full set at three consists of the 1024 signed rotations of \(f\). The exact certificate enumerates the subgroup of order 1024 in the quadratic residue field, anchoring one signed term at one and checking every other term. The same order excludes weights one and two. [Positive source and exact norm calculation](research-audits/sparse-prime-charts/EXCEPTIONAL_MINIMA.md) · [Denominator-energy theorem](SHARP_DENOMINATOR_ENERGY_GAP.md)

For the negative model put
\[
 p=1{,}038{,}337,\qquad r=880{,}230,\qquad
 Q=(p,\zeta-r),\qquad U_-=Q/\bar Q.
\]
Trial division certifies primality and the first 1024 powers of \(r\) are distinct with \(r^{512}=-1\). Thus \(Q\ne\bar Q\). Since \(p^{16}<2^{512}\), the denominator theorem excludes nonintegral words in \(U_-\) through four. For its integral words let \(D=\langle r\rangle\). Scanning the 1024 members gives no \(u\in D\) with \(-1-u\in D\), so no ternary word passes. The order excludes weights one and two. Direct evaluation gives
\[
       1+\zeta^{186}-\zeta^{143}-\zeta^{108}\in Q .
\]
It has squared norm four. The standard-library [paired replay](../code/experiments/quaternionic_six_genus.py) runs the existing positive certificate and the new negative check.

Both sources are self-dual. The graph's full shortest-shell transfer therefore applies with \(K=4\) and constant \(t\). The target minima are exactly six and eight. In the first, every minimum is a signed rotation of \(f\) in one extended pure lane or of \(\bar f\) in the other. Every one has Hermitian value
\[
                  h=2f\bar f=2(3-\zeta^2-\zeta^{-2}).
\]
This specified nonconstant \(h\) is represented everywhere locally in the second graph and nowhere globally there, since its trace energy is six. Moreover \(|Nf|^{2/512}>13/5\) by the integer Lucas-number certificate. Thus \(N(f\bar f)>2^{512}\). The corresponding literal bound \(|Nf|>2^{512}\) is impossible for every coefficient trinomial, since \(|Nf|\le3^{512/2}\) by AM–GM. Orthogonal scalar extension of the two sources preserves both minima and the complete shell up to rotation, giving the same pair at every dyadic degree \(n\ge512\). In the extended field the embedded trinomial uses powers of \(\zeta_{2n}^{\,n/512}\).

## Primitive trinomial in every dyadic degree

The preceding canonical pair embeds a fixed trinomial when the degree grows. Here the exponents are literally \(0,1,2\) in every degree, with a change to the source discriminant. For each dyadic \(n\ge128\) put
\[
 f_n=1+\zeta-\zeta^2,\qquad \alpha=f_n\bar f_n=3-\zeta^2-\zeta^{-2}.
\]
Compare \((R,q_\alpha)\) and \((U,q_\alpha)\) where \(U\) is the extension of the degree-32 norm-one ideal at 193 used below. Equivalently these are \(f_nR,f_nU\) in the coefficient norm. At every embedding \(1<\alpha<5\), and
\[
       q_\alpha(x)=q_0(x)+q_0((1-\zeta^2)x).
\]
On \(R\) every monomial has energy three. If \(q_0(x)\ge3\) then \(q_\alpha(x)>3\). If \(q_0(x)=2\) then \(q_\alpha(x)=3q_0(x)-2\langle x,\zeta^2x\rangle_0\) is even and strictly exceeds two. Thus the complete minimum consists of the signed monomials, or the signed rotations of \(f_n\) in the coefficient ideal. All have value \(\alpha\).

On \(U\) use the \(n/32\ge4\) orthogonal coefficient blocks from degree 32, each of minimum three. A single occupied block is orthogonal to its translate by \(\zeta^2\), so its \(q_\alpha\)-energy is \(3q_0(x)\ge9\). With at least two occupied blocks the first term in the displayed identity is at least six; the difference is a nonzero word of \(U\) and adds at least three. A shortest degree-32 word in one block attains nine. The Lucas norm identity gives \(|N f_n|=(1+\varphi^n)(1+\varphi^{-n})>\varphi^n\), with \(\varphi=(1+\sqrt5)/2\); the strict normalized cofactor exceeds \(\varphi^2>13/5\) in every degree.

The normalized dual of the coefficient lattice for \(R\) or \(U\) is itself. Therefore \(1<\alpha<5\) at every place gives \(\mu(q_\alpha)/\mu(q_\alpha^\#)\le25\) on both from comparison with that same coefficient lattice. Use \(K=100\) and the same constant conductor multiplier. The only possible gluing primes divide \(2N\alpha\). A prime above 193 dividing \(f_n\) would give a primitive \(2n\)-th root in \(\mathbb F_{193^2}\), since it satisfies a quadratic over \(\mathbb F_{193}\). But \(v_2(193^2-1)=7\) whereas \(2n\ge256\). The conjugate divisor is excluded as well. Hence 193 is coprime to the discriminant exponent, the two locally equal source ideals have the same exponent, and 193 itself serves as the common-place generator of \(U\). The preceding local graph argument applies with \(\alpha\) replacing \(c\). The even unimodular targets have exact minima **six and eighteen**; every positive minimum has the prescribed value \(2\alpha\). The input sources here have Gram determinant \(N\alpha\), whereas the unscaled canonical ideals in the degree-512 pair above have determinant one.

## A single global choice at three

This second example uses \(c=3\). At every dyadic \(n\ge32\) compare \(R\) with \(U=(P/\bar P)R\) extended from \(P=(193,\zeta_{64}-94)\) in degree 32. The degree-32 exact Gram enumeration has minimum three and 1024 minimizing vectors. Orthogonal extension preserves the minimum. Since \(\mu(cq_0)/\mu((cq_0)^\#)=9\) on both canonical sources, \(K=36\) suffices for the exact full-minimum lift, giving target minima six and eighteen. The local comparisons above apply without change. [Degree-32 certificate](../code/experiments/galois_class_relations.gp)

For the positive target \(\Lambda\), let \(P_0=(R')^2\) be its two pure lanes and let \(\mathcal O=R'+R'S\) act on the left. Its \(4N\) signed shortest vectors are precisely the pure coordinate vectors. All have Hermitian value six and form one orbit under the units generated by \(\zeta_{2N}\) and \(S\). In particular every shortest \(z\) satisfies \(\mathcal O z=P_0\). The ordinary Gram on \(P_0\) is \(6I_{2N}\), so \([\Lambda:P_0]=6^N\).

Put \(F=\mathbb Q(\zeta_{2N})^+\). Three is inert in \(F\) and splits in \(\mathbb Q(\zeta_{2N})/F\): the order of 3 modulo \(2N\) is \(N/2\), and its powers never equal \(-1\bmod8\). The order follows from \(v_2(3^{2^a}-1)=a+2\) for \(a\ge1\). Thus the unique prime of \(F\) above three has residue cardinality \(q=3^{N/2}\). In its completed DVR \(D\), the split CM order is \(D\times D\). In matrix coordinates it gives the two diagonal idempotents, and \(S\) gives the off-diagonal matrix units. Thus \(\mathcal O_3=M_2(D)\).

Any full left lattice in this algebra consists of matrices with both rows in the same rank-two \(D\)-lattice, by the matrix units. Sublattices of index \(q^2\) correspond to index-\(q\) row sublattices, hence to the \(q+1\) lines of the row space modulo its maximal ideal. Locally the index of \(P_0\) is exactly \(3^N=q^2\). Any one of these neighbors containing a global shortest vector must contain \(\mathcal O_3z=(P_0)_3\), so equality of indices forces the very same neighbor. All other \(q\) choices miss the global shell.

In a row basis, right multiplication by \(\mathrm{SL}_2(D)\) commutes with the left order and preserves the determinant, i.e. the local reduced norm up to its fixed scalar. These maps are isometries of the marked lattice with \(S\). They act transitively on the \(q+1\) lines. Consequently a locally equivariant deterministic nonempty list must contain every line, and a locally invariant random list of at most \(k\) entries hits the winning one with probability at most \(k/(q+1)\). This prices a local search; the ordinary global Gram can distinguish the lines. The positive graph itself has an explicit pure frame in the construction coordinates.

The [discriminant-glue replay](../code/experiments/scalar_discriminant_glue.py) checks the \(3I_4\) member of this positive family at \(K=36,t=32768\), ordinary dimension 262144, yielding 524288 signed minima by the verified support bound. In that instance the local choice count is \(3^{65536}+1\). The large graphs are certified via the exact block identities; the direct Gram enumerations in these replays concern the stated smaller fixtures.

## Exponential projective ambiguity for the primitive trinomial itself

Return to the positive graph with \(\alpha=f_n\bar f_n\) and let \(F'=\mathbb Q(\zeta_{2N})^+\). Each shortest vector generates the same pure lattice \(P_0=(R')^2\) under the left quaternion order. The ideal \((\alpha)\) is odd: \(f_n(1)=1\) modulo two. All its primes in \(F'\) split in the CM quadratic extension. Indeed \(f_n\) and \(\bar f_n\) have no common odd prime, also after extension: adding the equations \(1+X-X^2=X^2+X-1=0\) would give \(2X=0\) for a root of unity \(X\). A conjugation-fixed prime dividing the product would divide both factors.

At any \(\mathfrak q^e\parallel(\alpha)\), write \(D=O_{F',\mathfrak q}\), complete it, and let \(Q=N\mathfrak q\). As above the local left order is \(M_2(D)\). Projection to the first dual lane gives
\[
              (\Lambda/P_0)_{\mathfrak q}\simeq
              ((2\alpha)^{-1}R'/R')_{\mathfrak q}
              \simeq (D/\mathfrak q^e)^2.
\]
Indeed that projection is surjective by the discriminant graph, and its kernel modulo the pure lanes is zero. In the two-row description the quotient is two copies of the row quotient, so the pure row sublattice has elementary divisors \((0,e)\). Its possible replacements of this type are kernels of a surjective row functional to \(D/\mathfrak q^e\), up to unit rescaling. The count is \(Q^{e-1}(Q+1)\), and right \(\mathrm{SL}_2(D)\) is transitive by completing a primitive row to a determinant-one basis.

Make these local choices independently while retaining the given lattices elsewhere; their intersection defines a global left sublattice. Only the true choice everywhere can retain a global minimum, since any such word generates \(P_0\), and the competing sublattices have the same local indices. The number of candidate tuples exceeds
\[
       \prod_{\mathfrak q^e\parallel(\alpha)} Q^e
       =N_{F'/\mathbb Q}(\alpha)
       =|N_{\mathbb Q(\zeta_{2n})/\mathbb Q}(f_n)|^{t}
       >\varphi^N .
\]
This strict-profile bound requires no assumption about the number or sizes of prime factors of the Lucas number. It applies even when the unreduced target value \(2\alpha\) and its factorization are given. A globally informed algorithm is free to select the true tuple directly.
