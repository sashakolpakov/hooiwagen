# The energy gate for arbitrary canonical unitary ideals

This generalizes the single-prime check in [the neighbor audit](EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md). It supplies an exact bounded-energy operation for every *written canonical unitary ideal*, with a numerical index cost. It does not supply the missing quasipolynomial bound in the written input length, nor an algorithm for an arbitrary invariant metric.

## The finite quadratic module

Let $R=\mathbb Z[\zeta_{2n}]$, with dyadic $n\ge2$, and use the coefficient norm $q(x)=\operatorname{av}(x\bar x)$. Let $I\bar I=R$ and put $A=I\cap R$, $N=\mathrm N A$. Taking valuations gives

\[
 A+\bar A=R,\quad I=A/\bar A,\quad
 A^\#=\bar A^{-1}=I+R.
\]

Here $\#$ denotes duality for the coefficient inner product. Conjugation-fixed primes, including the dyadic prime, have valuation zero in $I$, so $N$ is odd. Both $I$ and $R$ are integral unimodular lattices. Consequently

\[
 V=A^\#/A=X\oplus Y,\qquad X=R/A,\quad Y=I/A,
 \qquad |X|=|Y|=N
\]

is a hyperbolic finite quadratic module for $q\bmod\mathbb Z$. Both summands are isotropic, and the cross pairing $2\langle\ ,\ \rangle:X\times Y\to\mathbb Q/\mathbb Z$ is perfect. The factor two is harmless because $N$ is odd. This is the general form of the already documented [single-pair hyperbolic plane](../../NATIVE_UNITARY_POLES.md).

Fix a denominator coset $t\in A^\#/R\simeq Y$, of additive order $D$, and choose $x_0\in t$. There is a unique target class $\gamma_t\in X$ such that

\[
 x_0+u\in I\quad\Longleftrightarrow\quad [u]=\gamma_t\quad(u\in R).
\]

Energy integrality imposes just

\[
 \chi_t([u])=-q(x_0)\pmod{\mathbb Z},\qquad
 \chi_t([u])=2\langle x_0,u\rangle\pmod{\mathbb Z}.
 \tag{1}
\]

The character $\chi_t$ has exact order $D$. Thus its target fiber has size $N/D$, and contains $\gamma_t$. Equation (1) forces membership exactly when $D=N$. This statement also covers prime powers; a character need not split as a direct factor of $X$.

## What the scalar norm can and cannot replace

Suppose $A=\prod_i P_i$, with one degree-one split prime above each of *distinct rational primes* $p_i$. Then $X\simeq Y\simeq\prod_i\mathbb F_{p_i}$. On a fiber with every $t_i\ne0$, $D=N=\prod_i p_i$, so integer energy is equivalent to membership. If $t_i=0$, the norm is blind to that local membership defect; retain the $P_i$ syndrome. Contributions at distinct rational primes cannot cancel in $\mathbb Q/\mathbb Z$.

At a single odd rational prime $p$, allow several conjugate pairs and residue degrees. For squarefree $A$, write

\[
 X_p\simeq\bigoplus_{P\mid A,\,P\mid p} k_P,
 \qquad F=\sum_P[k_P:\mathbb F_p].
\]

For nonzero $t_p$, the norm gives one nonzero $\mathbb F_p$-linear functional, of the form

\[
 (a_P)_P\longmapsto\sum_P
       \operatorname{Tr}_{k_P/\mathbb F_p}(c_P t_P a_P),
 \qquad c_P\in k_P^\times.
\]

It leaves $p^{F-1}$ possible defects. Thus two negative sites at the same split prime require one additional scalar syndrome; a single residue-degree-two site does as well. A zero component $t_P$ remains invisible.

More generally consider scalar-rotation-invariant observables

\[
 q_h(x)=\operatorname{av}(h x\bar x),\qquad
 h\in R\cap K^+.
\]

They are integral on $I$. In a fixed denominator fiber each supplies one further trace-linear equation over $\mathbb F_p$. When every $t_P\ne0$, at least $F$ independent observations **in total** are required to isolate the target defect. This number can be $n/2$. It suffices to take $h=1,\eta,\ldots,\eta^{F-1}$, where $\eta=\zeta+\zeta^{-1}$: the selected residue algebra is a squarefree degree-$F$ quotient of $\mathbb F_p[\eta]$, and its trace pairing is nondegenerate. Every observable is blind to a component with $t_P=0$, so even the full collection still needs ordinary membership conditions there. This is a statement about these observables and their local rank, not a lower bound on general algorithms or proof-system degree.

For the degree-64 two-pole replay, use its unnormalized convention $c_j\equiv a_1s_1^{-j}+a_2s_2^{-j}\pmod p$. Put $r_i=s_i^{-1}$, Hensel-lift $r_i$ modulo $p^2$, and set $z_i=c(r_i)/p+u(r_i)\pmod p$. Finite Parseval gives

\[
 q(c/p+u)\equiv \frac{2}{p}(a_1z_1+a_2z_2)\pmod{\mathbb Z}.
\]

If $a_1\ne0$, energy integrality plus $z_2=0$ forces $z_1=0$; swap when only $a_2\ne0$. The zero denominator coset retains both syndromes. For its double-pole product, $X\simeq\mathbb Z/p^2\mathbb Z$: unit amplitudes have $D=p^2$ and require no extra syndrome, nonzero $p$-divisible amplitudes have $D=p$ and leave $p$ defects, and zero has $D=1$. [Existing coupling replay](../dyadic-single-row/half-class-coupling-replay/RESULTS.md)

## A globally exact operation, priced in the intersection index

For a supplied canonical unitary $I$ and integer cap $B\ge1$, an exact dynamic program computes every theta coefficient through $B$, and a witness at any nonempty grade, using

\[
 O\!\left(nN^2(B+1)(1+\sqrt B)\right)
 \tag{2}
\]

group additions and integer arithmetic, with polynomial bit overhead in the written lattice data, $n$, and $\log B$. It needs no prime ideal factorization.

Enumerate $I/A$ by ordinary integer Smith form. For each representative $y\in I$, center its coefficient vector modulo $R$ to obtain $x_0=a/D\in[-1/2,1/2)^n$, using its *minimal* positive denominator $D$. Then $D$ is the order of its denominator coset, and $u_t=y-x_0\in R$ supplies the target syndrome $\gamma_t=[u_t]\in R/A$. Since $q(y)$ and $q(u_t)$ are integers and $Dy\in R$,

\[
 k_0=Dq(x_0)=\frac{\sum_j a_j^2}{D}\in\mathbb Z.
\]

For $x=x_0+u$,

\[
 Dq(x)=k_0+\sum_j d_j(u_j),\qquad
 d_j(u)=Du^2+2a_ju\ge0.
\]

Track the nonnegative integer cost $C\le DB-k_0$ and the **full** syndrome $[\sum_j u_j\zeta^j]\in X$, one coordinate at a time. Try only $|u_j|\le\lfloor\sqrt B\rfloor+1$. At the end retain the target syndrome; the resulting energy $(k_0+C)/D$ is automatically integral. Counts and predecessor pointers supply theta coefficients and witnesses. The $D=1$ zero fiber is included without an energy-gate shortcut.

At every intermediate step, the stored cost and syndrome satisfy

\[
 C/D\equiv\chi_t([u])\pmod{\mathbb Z}.
\]

Therefore each cost can have at most $N/D$ syndrome states. There are at most $DB+1$ costs, hence at most $N(B+1)$ states at any layer, even when the character does not split. Each state has $O(1+\sqrt B)$ possible next coordinates. There are $N$ denominator cosets and $n$ layers, proving (2). Intermediate multiplicities have $O(n\log(B+2))$ bits. HNF/SNF computes the groups, quotient labels, and targets with polynomial bit overhead.

This batches the coefficient tuples; it is not physical-vector enumeration. Taking $B=n$ finds the global minimum because the lattice is integral unimodular and Minkowski's cube bound gives $\mu\le n$. However, $N$ can be exponential in the dimension or the written input length. No uniform quasipolynomial bound follows.

The underlying finite-index decoder is already present in [commensurable orthogonal search](../../COMMENSURABLE_ORTHOGONAL_SVP.md#returning-a-vector-in-the-original-lattice). With $E=R$, its generic witness search has the same supplied comparison lattice and explicitly prices its index; its displayed generic combination bound is cubic in $N$. The refinement here is the exact graded cost/syndrome relation, reducing the simultaneous bounded-energy counting bound to quadratic in $N$. It should not be presented as a new unrestricted polynomial-bit decoder. The [local Gauss boundary](../../QUANTUM_LOCAL_GAUSS_BOUNDARY.md) also remains intact: this operation uses the specified ambient coefficient coordinates and an archimedean window, not merely an isometry type of local quadratic modules.

## Free scalar orbits, including mixed prime powers

Multiplication by $\zeta$ acts freely on **every nonzero** element of $I/A$, not only on primitive denominator labels. Indeed, for $0<j<2n$, the algebraic integer $\zeta^j-1$ has support only at the dyadic prime: $\zeta^j$ has nontrivial power-of-two order, and the norm of one minus such a root is a power of two. Since $|I/A|=N$ is odd, multiplication by $\zeta^j-1$ is invertible on this finite $R$-module. Therefore $\zeta^j t=t$ forces $t=0$.

There are exactly $(N-1)/(2n)$ nonzero orbits, plus the zero class. The additive order $D$, centered baseline, and complete theta contribution are constant on each orbit. Signed coefficient rotation transports witnesses. Centering commutes with it because odd denominators exclude the half-integer boundary. Compute one representative contribution per nonzero orbit and multiply its counts by $2n$; count the zero orbit once.

The total transfer work is thus

\[
 O\!\left((N^2+nN)(B+1)(1+\sqrt B)\right)
\]

with the same polynomial arithmetic overhead. Orbit discovery by a visited table takes $O(N)$ applications of the induced scalar action, each of polynomial bit cost. This bound covers nonprincipal ideals and arbitrary mixtures of odd primes and prime powers. It remains a numerical-index bound.

## The underlying theorem does not require an ideal

Before the scalar-orbit optimization, the DP applies to **any** rational, integral, unimodular lattice $L\subset\mathbb Q^n$ in the ordinary Euclidean metric. Put $A=L\cap\mathbb Z^n$ and $N=[\mathbb Z^n:A]=[L:A]$, which may now be even. Dualizing the intersection gives $A^\#=L+\mathbb Z^n$. The cross pairing $\langle\, ,\,\rangle$ between $\mathbb Z^n/A$ and $L/A$ is perfect. At a denominator coset of order $D$, the norm character $2\langle x_0,\,\cdot\,\rangle$ therefore has order $D/\gcd(D,2)$. Each cost admits at most $2N/D$ syndromes, so the same asymptotic $O(nN^2(B+1)(1+\sqrt B))$ bound holds, with at most a factor two. The identity $Dq(x_0)\in\mathbb Z$ still follows from $x_0=y-u_t$, $y\in L$, $u_t\in\mathbb Z^n$, and $Dy\in\mathbb Z^n$.

At even denominators some centered coordinates may equal $-1/2$, and their opposite integer translate has zero incremental cost. This does not affect the finite coordinate bound or the DP: retain both choices and their multiplicities. This ordinary-lattice statement alone provides no $2n$-element scalar action; the improved free-orbit bound above uses the dyadic ideal structure and odd quotient order. The theorem assumes the rational Euclidean embedding is supplied and does not acquire such an embedding from an arbitrary integral Gram matrix.

All basis operations have polynomial bit complexity. Given a rational basis matrix $B$ of $L$, choose an integer common denominator $d$ and compute the column HNF $H$ of $[dB,dI_n]$. Then $S=H/d$ is a basis of $L+\mathbb Z^n$, and $S^{-\mathsf T}$ is an integer basis of $A$. Smith forms of $A$ and $B^{-1}A$ give the two finite quotients and their representatives. Determinant/adjugate bounds control inverses and $\log N$ polynomially in the written basis length. Standard polynomial-bit HNF/SNF algorithms provide transformations of polynomial bit size. Each representative, its centered coordinates, its minimal denominator, and its target syndrome therefore have polynomial bit length. For ideals, multiplication by $\zeta$ is an explicit signed shift in the coefficient basis, so its induced quotient action is also computed by this ordinary integer arithmetic.

## Independent finite controls

[check.py](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-multipole-gate/check.py) checks actual coefficient norms and direct ideal membership congruences for two distinct rational primes, two split pairs over one prime, and one residue-degree-two pair. It also exhaustively checks character fiber counts for a non-split prime-power character. These are algebraic controls, not a benchmark or an implementation of (2) for arbitrary ideals.

[Free-orbit controls](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-multipole-gate/free_orbit_results.json) additionally check all nonzero denominator labels, including imprimitive labels, for mixed split primes, a mixed prime-power product, two split pairs at one prime, a double pole, and a residue-degree-two prime. Every orbit has size $2n$.

[Even-index controls](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-multipole-gate/ordinary_even_results.json) check 74 characters of even finite groups and a rational Householder image of $\mathbb Z^4$ whose intersection index is two. The DP retains both zero-cost choices at half-integer coordinates and returns the correct theta prefix $[1,8,24]$, independently matched to ordinary $\mathbb Z^4$ enumeration.
