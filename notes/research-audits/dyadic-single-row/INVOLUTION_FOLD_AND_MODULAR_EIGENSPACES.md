# A Hadamard fold for modular involutions

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, with fraction field \(K\). Use squared coefficient length on each track. Write \(L(A,m)=\{z\in R^s:z\bmod m\in A\}\). The adjoint is conjugate transpose with \(\bar X=X^{-1}\). Suppose \(V\in M_s(R/(2m))\), where \(m\ge4\) is dyadic, \(V=I\bmod2R\), and \(V^2=I\bmod2mR\).

## The last bit coupling the two arms

Write \(h=(x+e)/2,\ l=(x-e)/2\). The graph \(e=Vx\bmod 2m\) is in bijection with the integral solutions of
\[
 E(h+l)=l\bmod m,\qquad E=(I-V)/2\bmod m.
\]
The inverse is \(x=h+l,\ e=h-l\), with energy \(2(\|h\|^2+\|l\|^2)\). Since \(V^2=I\bmod2m\), \(E^2-E=0\bmod m/2\). Define
\[
 S=3E^2-2E^3\bmod m,\qquad S_0=S\bmod2,\qquad
 D=(E-S)/(m/2)\bmod2 .
\]
The polynomial \(S^2-S\) is divisible by \((E^2-E)^2\), which vanishes modulo \(m\). Thus \(S\) is idempotent. Also \(E-S=(2E-I)(E^2-E)\) before reduction. This makes \(D\) well-defined, commuting with \(S_0\).

Let \(h_0,l_0\) denote reductions modulo two. Project the folded equation by \(S\) and \(I-S\). Modulo two this gives \(S_0h_0=0,\ (I-S_0)l_0=0\). At full precision the equivalent equations are
\[
 Sh=(m/2)b,\qquad (I-S)l=(m/2)a \pmod m,
 \qquad a=D(I-S_0)h_0,\quad b=DS_0l_0 \pmod2 .
\]
The sign of a multiple of \(m/2\) has no effect modulo \(m\). At fixed \(a,b\), each arm has independent affine congruences. The label spaces are complementary summands of \({\rm im}\,D\) because \(D\) commutes with \(S_0\). Their product has exactly \(2^{\operatorname{rank}_{\mathbb F_2}D}\) elements in coefficient coordinates. Every pair occurs. Choose \(\tilde h,\tilde b\) with \(D(I-S_0)\tilde h_0=a,\ \tilde b_0=b\) and set \(h=(I-S)\tilde h+(m/2)S\tilde b\bmod m\). Interchange the idempotents to construct \(l\).

Integer Hermite form gives the affine lattices at each label. Two exact CVPs minimize their total energy. At the zero pair use the smaller nonzero homogeneous minimum of the two arms. With ordinary exact lattice algorithms this costs \(2^{\operatorname{rank}_{\mathbb F_2}D+O(sn)}\operatorname{poly}(\beta)\). A more efficient arm decoder improves this price when it applies to the actual affine lattices.

For \(D=0\) the single pair gives the orthogonal sum
\[
 L(\ker E,m)\ \perp\ L({\rm im}\,E,m).
\]
Its arms are precisely the integral solutions of \((V-I)h=0\bmod2m\) and \((V+I)l=0\bmod2m\). Because \(2E-I\) is invertible modulo \(m\), \(D=0\) is equivalent to \(V^2=I\bmod4m\). The latter condition is independent of the representative of \(V\bmod2m\) since \(V=I\bmod2\). In particular an exact rational involution with odd coefficient denominators and residue \(I\bmod2\) has zero coupling.

## What an exact reflection can encode

For an even slope \(B\in M_r(R)\), put
\[
 W=\binom{I_r}{B},\qquad P=W(I+B^\ast B)^{-1}W^\ast,\qquad V=I-2P .
\]
The underlying integer matrix of \(I+B^\ast B\) is the identity modulo two. Its determinant is odd, so \(P\) has an odd common denominator of polynomial bit length. It is Hermitian and idempotent over \(K\), and \(V\) is an exact rational isometry and involution. Since \(W^\ast W\) is invertible modulo \(m\), its negative modular eigenspace, with integral preimage, is precisely
\[
 L({\rm im}(P\bmod m),m)
       =\{(u,v)\in R^{2r}:v=Bu\bmod m\}=\Gamma_B(m).
\]
The positive arm is the integral preimage of the span of \(\binom{-B^\ast}{I_r}\). When \(B\) is Hermitian, the signed interchange \((u,v)\mapsto(-v,u)\) gives an isometry. For scalar \(B\), conjugating as well gives an isometry even without the Hermitian condition.

Every source accepted by the existing graph compiler admits an even slope. Choose even parity for each rounded coefficient. The compiler shift is even, its error stays at most one per coefficient and its separation and grade inequalities still apply. Thus one specified modular eigenspace with supplied rational bases for both exact eigenspaces already suffices to encode every input. [Graph compiler and grade proof](../../DYADIC_GRAPH_LIFT.md) · [Earlier rational Cayley transform for graph intersections](../../SYMMETRIC_GRAPH_INTERSECTION.md)

The following transfer also covers the full pair and requires no change to the compiler. Start with an arbitrary graph \(\Gamma_B(m)\) on \(r\) input tracks. Take \(T=2^a\ge2\), \(N=mT,\ q'=4N^2\), and form
\[
 U=\begin{pmatrix}I_r&0\\-B&I_r\end{pmatrix},\qquad
 H=U^\ast\operatorname{diag}\big((q'/T)I_r,(q'/N)I_r\big)U.
\]
Here \(H\) is even and Hermitian. For \(z=(x,y)\in R^{2r}\), the congruence \(Hz=0\bmod q'\) is equivalent to \(x\in TR^r,\ y-Bx\in NR^r\), since \(U^\ast\) is unimodular. These two conditions are exactly \(z\in T\Gamma_B(m)\). Every output of \(\Gamma_H(q')\) has coefficients divisible by \(q'/N=4N\). Thus every word through grade \(N^2\) has zero output. A source \(m\)-axis gives \(T^2\mu(\Gamma_B(m))\le N^2\), so the whole first shell consists of \((Tw,0)\) for source minima \(w\).

Use the projector construction above with \(B=H,\ m=q'\). The Hadamard fold of \(\Gamma_V(2q')\) yields two isometric copies of \(\Gamma_H(q')\). Its squared minimum is **exactly** \(2T^2\mu(\Gamma_B(m))\). Each shortest word folds into one nonzero arm. Apply the inverse signed interchange if needed, and divide its first block by \(T\) to recover a source minimum. All matrices, dyadic reductions and inverse maps have polynomial bit cost. The field degree stays fixed under this transformation and the number of tracks grows by a constant factor. The search equivalence holds even when the multiplier is the reduction of an explicit rational orthogonal involution, the two children are isometric, and there are no binary labels to try. [Related modular transfer](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md)

## Which exact rational lifts contain a given word?

Let \(A\subseteq(R/m)^s\) be the image of a Hermitian idempotent. For \(0\ne x\in R^s\), put \(v=\min_{x_i\ne0}v_\pi(x_i)\) and \(u=x/\pi^v\), where \(\pi=1-X\). Some rational Hermitian projector with odd common denominator reducing to the given idempotent has \(x\) in its exact image if and only if \(u\bmod m\in A\).

Any rational image containing \(x\) contains \(u\). Conversely, \(R/m\) is finite local. Image and kernel are orthogonal free direct summands. Since \(u\bmod\pi\ne0\), extend it to a basis of \(A\) by elimination modulo \(\pi\) and lifting. Form integral columns \(Z\) lifting this basis, using \(u\) itself for the first column. Their Gram is nonsingular modulo \(\pi\), since the ambient form is nonsingular and splits orthogonally. Hence \(Z(Z^\ast Z)^{-1}Z^\ast\) has odd common denominator and reduces to the unique Hermitian projector with image \(A\). This allows \(u^\ast u=0\bmod\pi\). The calculation takes polynomial bit time. The norm of any nonzero component bounds the number of exact divisions by \(\pi\) by \(O(n\log(2+\|x\|))\). One division increases coefficient bit length by at most \(O(\log n)\), using \(2/(1-X)=1+X+\cdots+X^{n-1}\).

In the full-graph construction every minimum of either modular arm is divisible by two in the ambient module. No exact rational image lifting that arm contains one. If it contained a winner, it would contain its integral half. Reduction would put the shorter nonzero word in the same modular arm. The argument covers every choice of exact lift on these inputs. Dividing out the scale \(T\) recovers the starting SVP. The equivalence leaves open the complexity of optimizing the modular eigenspace.

## Recovering a subspace before finding the word

There is an input-only way to find a small subspace for short words. Suppose \(A\) has rank \(t\ge1\) over \(R/m\) and write \(L=L(A,m)\). For any \(K\)-subspace of dimension \(k>t\), project to \(k\) coordinate tracks injectively on that subspace. The image of the projected lattice \(L\) restricted to the subspace has at most \(m^{nt}\) residue classes modulo \(m\), since this bounds \(|A|\). Its index in the \(k\) integral coordinate tracks is at least \(m^{n(k-t)}\). An orthogonal coordinate projection decreases volume. The restricted lattice therefore has covolume to the power \(1/(nk)\) at least \(m^{1-t/k}\).

Compute the canonical lattice filtration, and take its term \(S\) consisting of all pieces with normalized covolume strictly less than \(m^{1/(t+1)}\). The bound just proved gives \(\operatorname{rank}_K S\le t\). The quotient's sublattices have normalized covolume at least the threshold. For \(w\in L\), its \(n\) rotations have equal length. In the orthogonal quotient they have lengths at most \(\|w\|\). If the projection is nonzero, they are independent by irreducibility; their generated lattice has normalized covolume at most \(\|w\|\) by Hadamard's inequality. Thus \(S\) contains *every* word with squared length strictly below \(m^{2/(t+1)}\). Computing the filtration at fixed \(s\) uses the certified quantum algorithm with expected cost \(2^{O_s(\log^2 n)}\operatorname{poly}(\beta)\). Its success flag permits retries. [Filtration and bit cost](../original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

For a Hermitian rank-one image \(A\), this acquires the winning line if the minimum is below \(m\). If it contains an ambient \(\pi\)-primitive winner, a locally primitive generator of the line reduces to a generator of \(A\); a unit multiple makes no difference. The rank-one projector formula then gives an exact rational lift containing the winner. Computing the shortest integral point on that recovered line uses its induced ideal and metric. They can retain the original unary problem. The systematic two-track case is the known short-key NTRU conclusion of Theorem D(b). [Published rank-two case and exact-SVP distinction](../../DYADIC_GRAPH_LIFT.md#what-the-published-rank-two-algorithm-returns)

One can also cover primitive candidates at higher caps by inspecting individual ramified digits. Write \(j_0=n\log_2m\). Permute tracks so that \(A\) is the graph of a matrix \(C\bmod\pi^{j_0}\) from \(t\) pivot coordinates to the others. Such coordinates exist by reduction at the maximal ideal. Choose a lift \(C_0\). If pivot coordinate \(i\) is a unit, use only the refinements
\[
 C_0+\pi^{j_0}d e_i^{\mathsf T}\pmod{\pi^{j_0+a}},\qquad
 d\in(R/\pi^a)^{s-t}.
\]
A candidate \(w\) with this pivot belongs to one refinement: divide its vector of residuals by \(\pi^{j_0}\), then divide by \(w_i\) modulo \(\pi^a\). Trying all pivots costs at most \(t2^{a(s-t)}\) filtration calls. The projection-index proof works verbatim at \(\pi^{j_0+a}\), replacing the factor \(m^n\) by \(2^{j_0+a}\). At squared cap \(B\), the least \(a\ge0\) with \(2^{j_0+a}>B^{n(t+1)/2}\) therefore covers all ambient-primitive candidates by computed rank-at-most-\(t\) subspaces. The original nondegenerate reduction at \(\pi\) is preserved in every refinement. For \(t=1\), one can test the resulting lines and form their projectors. The cost of an exact shortest-vector search *inside* any such line is additional. [Rank-two determinant bound and line reconstruction](../../DYADIC_GRAPH_RATIONAL_LINE.md) · [Primitive input and supplied exact projector](BEST_GAUSSIAN_ROWS_ON_DYADIC_MODULES.md#a-primitive-minimum-in-a-supplied-exact-projector)
