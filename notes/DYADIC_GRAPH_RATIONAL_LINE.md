# Classical rational reconstruction of the short line in a dyadic NTRU graph

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\) for dyadic \(n\ge2\). Write \(\|\cdot\|\) for the ordinary coefficient length, \(K=\mathbb Q(\zeta)\), \(Q=2^k\ge2\), and
\[
 \Gamma=\{(x,e)\in R^2:e-Hx\in QR\}.
\]
The public input is \(H\bmod Q,Q,n\). Take any fixed integral representative of \(H\). A key is a nonzero graph word of length \(L=(\|x\|^2+\|e\|^2)^{1/2}\).

**Theorem.** If \(4L^{2n}<Q\) for some key, one nearest-rational computation per coefficient recovers its \(K\)-line in deterministic polynomial bit time. Neither the key length nor an estimate of its denominator is required. All keys of length below \(\sqrt Q\) belong to the same recovered line. A larger class can be tested with \(O(\log Q)\) denominator bounds and an exact covolume check. On all outputs of the unrestricted rank-one to rank-two graph reduction, one can enforce the first condition by increasing the written modulus by polynomially many bits. The saturated line still carries the exact unary optimization problem. [Graph reduction and the published short-line theorem](DYADIC_GRAPH_LIFT.md)

## Recovering the line

An eligible key has \(x\ne0\), since a nonzero word with \(x=0\) has length at least \(Q\). Write
\[
 z=(Hx-e)/Q\in R,\qquad U=z/x,\qquad \rho=e/x=H-QU .
\]
Let \(d=|N_{K/\mathbb Q}(x)|\). By the adjugate identity \(d/x\in R\), so all coefficients of \(U\) have reduced denominators dividing \(d\). Parseval and arithmetic–geometric mean give \(d\le\|x\|^n\le L^n\). There is also the stronger coefficient error estimate
\[
 \|d\rho\|
 \le \left(\frac n{n-1}\right)^{(n-1)/2}\|x\|^{n-1}\|e\|
 \le L^n/\sqrt n .
\]
Indeed the absolute value of \(\sigma(d/x)\) is the product over the other \(n-1\) embeddings of \(|\sigma'(x)|\), whose squared sum is at most \(n\|x\|^2\). Apply arithmetic–geometric mean to that product and use Parseval on \(e\). For the final inequality maximize \(a^{n-1}b\) subject to \(a^2+b^2=L^2\); its maximum occurs at \(a^2=(n-1)L^2/n\).

Put \(D_0=\lfloor\sqrt Q\rfloor\). Every coefficient \(U_i\) has denominator \(d_i\le d\le D_0\). The error in the public real approximation is
\[
 |H_i/Q-U_i|=\frac{|(d\rho)_i|}{dQ}
 \le\frac{L^n}{\sqrt n\,dQ}<\frac1{2d_iD_0}.
\]
Every other rational with denominator at most \(D_0\) is at least \(1/(d_iD_0)\) from \(U_i\). Thus \(U_i\) is the unique nearest rational to \(H_i/Q\) with that denominator bound. The Euclidean continued-fraction algorithm finds it in time polynomial in the input bits, including for negative coefficients. This is approximation over the real line. It works equally when \(d\) is even and has no inverse modulo \(Q\). Replacing \(H\) by \(H+QT\) translates the recovered \(U\) by \(T\) and preserves \(\rho\).

For a more general list, let \(b\) be the least common coefficient denominator of the true \(U\). Try every denominator budget \(D_j=2^j\) up to \(2^{\lceil\log_2 Q\rceil}\), breaking nearest-rational ties deterministically. At the first \(D_j\ge b\) one has \(D_j<2b\) for \(b>1\), and \(D_j=1\) for \(b=1\). Thus
\[
 b\le Q,\qquad 4b^2\|\rho\|_{\mathrm{coeff},\infty}<Q
\]
suffice to recover every coefficient at that budget by the same separation argument. List \(\rho_j=H-QU_j\), remove duplicates and compute each saturated line's covolume as below. Both the number of candidates and their bit sizes are polynomial in the written input.

The graph has ordinary covolume \(Q^n\). For two distinct \(K\)-lines their saturated lattices in \(\Gamma\) give a full-rank direct sum inside \(\Gamma\). Its covolume is at most the product of their two covolumes by orthogonal projection. Consequently at most one line can have covolume strictly below \(Q^{n/2}\). Every word of length \(L<\sqrt Q\) generates a lattice of \(n\) scalar rotations of covolume at most \(L^n<Q^{n/2}\). These rotations are independent over \(\mathbb Q\) by irreducibility. Hence the covolume test identifies the unique short-key line when a listed candidate covers a promised short key. An empty list of passing candidates only excludes the tested candidates.

## The remaining exact optimization

For any listed slope \(\rho\), the first-coordinate ideal of its saturated graph line is
\[
 I_k=\{x\in R:\rho x\in R,\;(\rho-H)x\in2^kR\}
     =\{x\in R:Ux\in R\},\qquad U=(H-\rho)/Q .
\]
The second expression computes the ideal by imposing rational linear integrality in the coefficient basis and taking Smith or Hermite normal form. The equivalence uses \(H\in R\). For a fixed \(\rho,H\), put \(I_0=\{x\in R:\rho x\in R\}\). The change from \(I_0\) to \(I_k\) is confined to the unique dyadic prime \(\pi=1-\zeta\). Indeed \(2\) is a unit elsewhere. With \(v_\pi(\pi)=1\) and \(v_\pi(0)=+\infty\), the two dyadic exponents are respectively
\[
 a_0=\max(0,-v_\pi(\rho)),\qquad
 a_k=\max(a_0,nk-v_\pi(\rho-H)).
\]
In particular \(I_k=(\pi)^{a_k-a_0}I_0\); taking a dyadic graph modulus does not impose principality on the prime-to-two part.

A basis of the saturated graph line follows by adjoining its \(\rho\)-multiples to an ordinary basis of \(I_k\) as the second coordinates. Its Gram gives the covolume check by a determinant comparison with \(Q^n\) after squaring. Its squared objective is precisely
\[
 q_\rho(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}
             \big((1+\rho\bar\rho)x\bar x\big),\qquad x\in I_k .
\]
One exact rank-one SVP call therefore prices the line and finds a key there. If its covolume is \(V\), a word off this line has length at least \(Q/V^{1/n}\), by applying the same direct-sum inequality to the orbit of that word. Thus a computed line minimum at or below this threshold yields a global minimizer; strict inequality certifies that the full global first shell lies on the line. These conclusions hold under the promised \(L<\sqrt Q\) once the true line is identified.

## Unrestricted inputs and a generator obstruction

In the existing universal compiler take a feasible source threshold \(B\), let \(T_0\) be the strict upper bound on the intended lifted squared minimum, and impose the additional dyadic choice \(Q>4T_0^n\) alongside its existing inequalities. This costs \(O(n\log(T_0+1))\) additional bits. The threshold \(T_0\) is independent of \(Q\); the parity-constrained rounding error stays bounded independently of \(Q\). The entire compiler still has deterministic polynomial bit cost, \(H\equiv1\bmod 2R\), and every graph minimizer decodes to a source minimizer. The recovered line is the graph on the compiler's coefficient ideal \(I\): membership is exactly \(Ux\in R\) by its check construction. In ring rank one the preliminary coefficient reduction multiplies the original fractional ideal by a nonzero field scalar. The graph embedding \(x\mapsto(x,\rho x)\) is an \(R\)-linear isomorphism onto the saturation. Both steps preserve the original ideal class. Consequently arbitrary nonprincipal source classes remain present after exact line recovery. [Coefficient reduction](COEFFICIENT_REDUCTION.md) · [Systematic lift](DYADIC_GRAPH_LIFT.md)

Even for a free recovered line, a generator can have the wrong objective for **every** shortest key. In dyadic degree \(64\) take the free integral metric whose complete shortest shell consists of signed rotations of \(f=1-\zeta+\zeta^3\) and \(\bar f\). Its squared minimum is \(63\). In every dyadic degree \(n\ge64\), substitute \(\zeta=\zeta_{2n}^{n/64}\) in that metric. The residue blocks are orthogonal copies of the degree-64 lattice, so each shortest word is still a rotated copy of \(f\) or \(\bar f\). At degree 64,
\[
 |N(f)|=\operatorname{Res}(X^3-X+1,X^{64}+1)=65\,456\,257.
\]
For an exact check, reduce \(X^{64}+1\) modulo \(X^3-X+1\), obtaining \(11\,584\,947-20\,330\,163X+15\,346\,786X^2\); its cubic multiplication determinant gives the displayed integer. The absolute norm at degree \(n\) is its \(n/64\)-th power. Thus any graph minimizer for these compiled inputs generates a submodule of index \(65\,456\,257^{\,n/64}\) in the recovered free line. A primitive generator of that line can even be supplied by transporting \(1\) through the compiler. The class, line and generator data leave the Euclidean objective to optimize. This is a limitation of generator recovery as a shortest-word criterion, and gives no lower bound on other algorithms for that objective. [Degree-64 whole-shell proof and exact shape enumeration](FULL_DEGREE_PHASE_PAIR.md)

An exact degree-four replay uses \(Q=2^{160}\). From the public \(H,Q\) it recovers coefficient denominators 17 and 2 in two examples. The respective saturated first-coordinate ideals have indices 17 and 16, independently verified by computing the size of the check image in a finite quotient. It also checks the covolume cutoff, the graph equations on an entire basis, and the degree-64 resultant. [Executable finite checks](../code/experiments/dyadic_graph_rational_line.py)
