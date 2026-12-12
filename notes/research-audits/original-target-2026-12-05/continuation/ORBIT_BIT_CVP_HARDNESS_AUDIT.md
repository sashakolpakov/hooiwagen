# The unrestricted orbit-prefix bit is parity-complete

**A single homogeneous orbit-prefix parity query counts, modulo two, all points in a rational affine CVP ball.** With the repository's parsimonious two-string matching gadget, this makes the bit $\oplus\mathsf P$-complete under deterministic polynomial-time many-one reductions already for explicit free rank-five submodules of the standard dyadic coefficient lattice. The hard family can be written with a polynomial-time shortest-vector search algorithm. This separates the strength of the proposed counting primitive from the evidence for hardness of shortest-vector search. [Orbit bit and earlier modular-bucket cancellation](../../../ONE_PLACE_ORBIT_PARITY.md) · [Two-string CVP construction](../../../../manuscripts/power-gadget/two-strings.tex)

## Single-query identity

Write $R=\mathbb Z[\zeta_{2n}]$ with $n\ge2$ dyadic. Give $L$ an invariant positive rational squared norm $q$, let $\tau\in L\otimes\mathbb Q$, and use the inclusive cutoff $B\ge0$. Set
$$
 C=\#\{x\in\tau+L:q(x)\le B\}.
$$
For a distance query with target $c$, use $\tau=-c$. Choose rational $A>B$, set $T=A+B$, and use the ordinary coefficient norm $q_0$ on $R$. Define
$$
 M=\{(x,u):u\in R,\ x-\tau u\in L\},\qquad
 q_M(x,u)=q(x)+Aq_0(u).
$$
This is an $R$-module, isomorphic to $L\oplus R$ via $(l,u)\mapsto(l+\tau u,u)$. In the ball of squared radius $T$, $u=0$ contributes exactly $N_L(T)$. Because $T<2A$, every other admitted $u$ has coefficient norm one and is one of the $2n$ signed monomials. For each of them, multiplying $x$ by $u^{-1}$ gives a norm-preserving bijection onto the affine ball counted by $C$. Thus
$$
 N_M(T)-N_L(T)=2nC.
$$
The zero of an affine coset lying in this ball is properly counted. For $u\ne0$ it gives a nonzero element of $M$. Empty balls, $B=0$, and words on the boundary require no correction.

Let $P=M\perp L$, with diagonal scalar action, and $D(S,T)=(N_S(T)-1)/(2n)\bmod2$. In $P$ the points with both summands nonzero break into classes of size $(2n)^2$ under *independent* signed rotations, even for an inclusive total-energy ball. Indeed the action on each nonzero vector is free by torsion-freeness over the cyclotomic field, and it preserves each summand energy. At the one-summand terms the common origin is counted just once. Consequently
$$
 D(P,T)=D(M,T)+D(L,T)
        =(N_M(T)-N_L(T))/(2n)=C\pmod2 .
$$
The output includes an ordinary homogeneous module, its scalar action and one numerical cutoff. It needs no prescribed coordinate, distinguished unit, affine target or instruction for recovering a hidden frame at query time. Two separate queries at ranks $r+1$ and $r$ would also suffice. The direct sum gives one at rank $2r+1$. This is the affine-coset version of the cancellation used in the repo for a modular hash bucket. [Earlier homogenization and product cancellation](../../../ONE_PLACE_ORBIT_PARITY.md:31)

For rational input coordinates, let $J$ be the scalar matrix in the written $L$ basis and form $W=(\tau,J\tau,\ldots,J^{n-1}\tau)$. If $G$ is its Gram matrix, the Gram on $(l,u)$ is
$$
 \begin{pmatrix}G&GW\\W^\top G&W^\top GW+A I_n\end{pmatrix}.
$$
It is positive definite and invariant under $\operatorname{diag}(J,J_0)$, where $J_0$ is the negacyclic shift, since $JW=WJ_0$. Multiplying this Gram, the second summand Gram, and the common cutoff by a common denominator gives integral input with the same counts. Matrix powers of length at most $n$, rational multiplication and denominator clearing take polynomial bit work in the written input. Objects in the intermediate affine coset may have nonintegral coefficients.

## Why the source count is parity-hard

Use the odd binary family $b=2,q=2^n+1$ of the power-gadget manuscript. Its lattice $L$ in two coefficient streams is the graph $x(2)=\alpha y(2)\bmod q$. It has free $R$-basis $(\alpha,1),(2-X,0)$ because the kernel of evaluation is the principal ideal $(2-X)R$. The three-dimensional matching gadget produces a target with digits $0,1/2,1$ and squared radius $B=(n-3d\ell)/4$, where $d$ is the part size and $\ell$ the digit block length. Each accepted lattice point must attain the individual minimum at every coordinate. Its Boolean $y$ selects allowed triples. There is a unique Boolean $x$ encoding the nonnegative integer $\alpha y(2)<q$, since the congruence forces ordinary integer equality. The pinned blocks enforce a perfect matching; each perfect matching gives exactly one such pair, with total distance exactly $B$. The map is parsimonious on every allowed-triple mask, including zero-match instances. [Construction and threshold](../../../manuscript/power-gadget/two-strings.tex:85) · [Free binary graph presentation](../../../manuscript/power-gadget/two-strings.tex:105)

Bosboom et al. give parsimonious reductions from 3SAT to positive one-in-three SAT and onward to tripartite 3DM in Lemma 2.1 and Theorem 2.2, citing Hunt et al. for the first step. Hence parity of these matchings is $\oplus\mathsf P$-hard. This source of parity hardness matters: the manuscript also reduces the integer permanent to the count of tied closest points, but a bipartite permanent modulo two equals a determinant and does not give the required parity hardness. [Bosboom et al., source and proof](https://erikdemaine.org/papers/PathPuzzles_GC/paper.pdf#page=3) · [Manuscript's separate permanent argument](../../../manuscript/power-gadget/two-strings.tex:118)

For this family even an arbitrary invariant Gram is unnecessary. Choose an integer $s$ with $s^2>\max(B,5)$ and $A=s^2$. Since $2\tau$ is integral, realize $P$ directly as the following free submodule of $R^5$ with the standard squared coefficient norm:
$$
 \left\{ \big(2(l+\tau u),\,2s u,\,2l'\big): l,l'\in L,\ u\in R \right\}.
$$
Its squared cutoff is the integer $4(B+s^2)$. The original two generators in each of the $l,l'$ slots and the one displayed $u$ generator supply an explicit five-column $R$-basis. The physical scaling multiplies every query energy by four. Every bit length and dimension is polynomial in the 3DM input size. $\oplus\mathsf P$ membership of the homogeneous bit follows by guessing exactly one fixed-length encoding of each integer word and accepting only nonzero bounded-energy words lexicographically least in their $2n$ rotations. The entries of $G^{-1}$ give $|v_i|^2\le T(G^{-1})_{ii}$, so the coordinate certificates and verification cost have polynomial bit length. This proves completeness.

On these very canonical reduction outputs, a shortest word can be recovered in deterministic polynomial time without evaluating a prefix bit. The graph $L$ always contains $(2-X,0)$ of energy five. Enumerating physical integer words through energy five takes $n^{O(1)}$ trials and membership is a single known congruence. Use a resulting shortest $l'$ in the last summand. A nonzero $u$ costs at least $4s^2>20$, and every nonzero $u=0$ word has squared energy at least $4\lambda_1(L)^2$. The original affine target affects the counting query; it has no effect on this returned shortest vector. This argument uses the explicit construction coordinates.

## Which oracle consequence follows

The exact-shell version on arbitrary integral invariant metrics is also hard here: all accepted affine solutions have distance exactly $B$, and the same independent-rotation cancellation applies to the homogeneous shell at $T>0$. The existing equivariant **whole-ball** reductions transfer the prefix hardness to the deterministic rank-five-to-ten-weight composite-modulus cycle and, with verified expected-polynomial prime generation, to the ten-track split-prime ordinary coefficient check. In the first construction the physical presentation above already supplies an integral coefficient module, and the low-ball bijection commutes with every signed scalar rotation. Ordered-energy rounding can split a preexisting exact shell; exact-shell transfer to one check would require an additional argument. [Composite cycle whole-ball map](../../../HOMOGENEOUS_INTEGER_CYCLE.md:18) · [Split whole-ball transport](../../../ONE_PLACE_ORBIT_PARITY.md:52)

These are hardness results for evaluating an **unrestricted** normalized count. They give no reduction from parity matching to general dyadic exact SVP, to the two-weight rank-one cycle bit, or to a promise that only near-minimum or isolated balls are queried. An algorithm evaluating the unrestricted rank-five bit in bounded-error quantum quasipolynomial time would place $\oplus\mathsf P$ in that time bound. This consequence is conditional and supplies no unconditional quantum lower bound. The earlier SVP-to-bit reduction points in the other direction. [Scope of the one-bit SVP reduction](../../../ONE_PLACE_ORBIT_PARITY.md:10)
