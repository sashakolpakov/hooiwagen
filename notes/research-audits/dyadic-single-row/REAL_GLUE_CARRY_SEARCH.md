# Computing both real components from one projected lattice

Alexander Kolpakov

Let \(L\) have written squared norm \(G\) and an integral isometry \(J\) marking a primitive \(2n\)-th root, with \(n\ge2\) dyadic. Set \(D=rn\), \(d=D/2\). In paired real coordinates the source is a rational lattice \(\Omega\subseteq\mathbb Q^d+i\mathbb Q^d\), invariant under \(i\), with norm \(u^tMu+v^tMv\) at \(u+iv\). The real coordinate construction computes these data and the inverse map on words from \(G,J\) in polynomial bit time at fixed ring rank. Write \(T=\Re\Omega\), \(A=\Omega\cap\mathbb Q^d\). The two arms obey \([v]=\eta[u]\) on \(T/A\). [Real coordinates and integral graph](REAL_IDEAL_PARITY_GRAPH.md)

## Exact search in a chosen direction

For any rational \(d\times d\) matrix \(B\), compute the image \(P=\{v-Bu:u+iv\in\Omega\}\) and the kernel in first coordinates \(U=\{u:u+iBu\in\Omega\}\). Both are full lattices of rank \(d\). Clearing denominators and taking integer normal forms finds their bases and a lift \((u_a,Bu_a+a)\) of each \(a\in P\). This retains every integrality constraint shared by the two arms.

Put \(N=M+B^tMB\), \(S_B=(M^{-1}+BM^{-1}B^t)^{-1}\). Completing the square gives

\[
 q(u,Bu+a)=a^tS_Ba+
 (u+N^{-1}B^tMa)^tN(u+N^{-1}B^tMa).
\]

For \(a\ne0\), exact CVP in \(U\) with metric \(N\) and target \(-u_a-N^{-1}B^tMa\) gives the least energy and a source word above \(a\). At \(a=0\), use nonzero SVP in \(U\) with metric \(N\). Take that word as the incumbent. Enumerate \(P\) by increasing \(a^tS_Ba\), solve each reached fiber and stop once the next lower bound reaches the incumbent. A minimum on the boundary ties a known source word.

A heap and the Voronoi-relevant vectors of \(P\) implement this ordering. Each nonzero lattice point has a neighbor of strictly lower norm by a violated facet inequality of the central cell. Thus the smallest missing key is discovered before a larger one can be extracted. There are at most \(2(2^d-1)\) neighbors per extracted point. If \(\mu=\min_{0\ne x\in L}q(x)\), the number extracted is at most \(1+\#\{a\in P:a^tS_Ba\le\mu\}\), even for a large initial incumbent. A winning fiber is tested by the time the lower bounds exceed \(\mu\). Deterministic running time for one shortest vector, including failed improvements, both Voronoi computations and recovery in the written basis, is

\[
 2^{O(d)}\bigl(1+\#\{a\in P:a^tS_Ba\le\mu\}\bigr)
 \operatorname{poly}(\text{input bits},\operatorname{bits}(B)).
\]

Rational norms, coordinates and targets through the incumbent have polynomial bit length by the determinant bounds for linear solves. Schur complements and Voronoi enumeration already feature in the coefficient-flag algorithm. Here the projection \(v-Bu\) acts on the two coupled real arms. [Prior Schur search](../../SCHUR_FIBER_RADIUS.md) · [Exact Voronoi algorithms](https://eccc.weizmann.ac.il/report/2010/014/)

For any slope self-adjoint in the arm metric, the real kernel plane and its rotation by \(i\) are orthogonal complements. The Schur floor is the squared length of the orthogonal projection onto that complement. The two floors of \(z\) and \(iz\) therefore sum to \(q(z)\). At least one member of each winning pair has floor at most \(\mu/2\), and completing its fiber finds a minimum. For one answer stop as soon as twice the next floor reaches the incumbent. This replaces the closed count through \(\mu\) by the closed count through \(\mu/2\) in the work bound. The zero-carry SVP handles rotations that lie in the kernel.

## Choosing by the actual number of projected points

Let \(\mathcal G=T/A\), give it the Gaussian action \(i=\eta\), and let \(d_{\rm last}\) be its last Gaussian Smith invariant, including units. Thus \(d_{\rm last}\mathcal G=0\). For primitive \(k\in\mathbb Z[i]\) write \(T_k=\Re(k\Omega)=\Im(k\Omega)\). Then \(A\subseteq T_k\subseteq T\) and \(T_k/A=\bar k\mathcal G\). Multiplication by \(k\) scales the metric by \(N(k)\), so the exact number of projected words through a source cap \(C\) is \(\#\{a\in T_k:a^tMa\le N(k)C\}\). The middle Smith invariant minimizes the quotient index, but this count also depends on the projected lattice shape. An exact example has five carries strictly below the minimum at the index-optimal orientation and only one at another orientation. [Index theorem](GAUSSIAN_CARRY_ORIENTATION.md) · [Exact comparison](../../../code/research-audits/dyadic-single-row/check_gaussian_carry_orientation.out)

The last invariant yields a finite search for a minimum of the **actual count**, simultaneously as a menu for every cap. Set \(e=\gcd(\bar k,d_{\rm last})\). Bézout and annihilation give \(e\mathcal G=\bar k\mathcal G\), hence \(T_{\bar e}=T_k\) as physical lattices in the same unscaled coordinates. The divisor \(e\) is primitive as a Gaussian integer because \(\bar k\) is primitive. Since \(N(e)\le N(k)\), the ball on \(T_{\bar e}\) is contained in the ball used on \(T_k\). Both weak and strict cutoffs satisfy this containment. In the independent HNF replay all 176 tested orientations had exactly the same unscaled projection lattice as their divisor replacement. For 140 the norm strictly decreased. [Exact orientation replay](../../../code/research-audits/dyadic-single-row/check_gaussian_carry_orientation.py) Rational real scalings of \(k\) cancel in the normalized projection. Consequently the conjugates of the primitive divisors of \(d_{\rm last}\), taken up to Gaussian units, contain a minimizer over every rational Gaussian direction. This selects by occupancy and preserves all source words in every retained chart.

Let \(M_0\) be the number of such divisor classes. Quantum integer factorization of \(N(d_{\rm last})\), Gaussian gcds and sums-of-two-squares representations produce the Gaussian prime factors in polynomial expected bit work with verification. For split \(p=\pi\bar\pi\) with exponents \(h_+,h_-\), generate zero exponent or a positive exponent on just one side, giving \(1+h_++h_-\) choices. Inert primes cannot divide a primitive divisor. At \(1+i\) allow exponent zero or one up to the available exponent. This generates the \(M_0\) entries with polynomial bit work each, including when \(\mathcal G=0\). An equivalent implementation takes the prime factorization as an explicit preprocessing cost. [Quantum integer factorization](https://arxiv.org/abs/quant-ph/9508027)

For a supplied cap, enumerate the projected balls in round-robin order, one point per surviving orientation per round. The first exhausted ball gives the minimum count. At the unknown true minimum run the exact one-word searches with the half-cap stopping rule in each rotated chart instead. Stop on the first certified completion. The work is at most

\[
  M_0\,2^{O(d)}
  \left(1+\min_{k\in\mathbb Q(i)^\times}
  \#\{a\in T_{k_0}:a^tMa\le N(k_0)\mu/2\}\right)\operatorname{poly}(\beta),
\]

apart from the stated factorization step, where \(k_0\) is a primitive Gaussian integer representing the direction of \(k\). One may time-slice in bit operations to avoid assumptions on relative costs of different CVPs. The first certified answer need not come from the direction with the smallest count. Both \(M_0\) and the least count are charged. In particular, even perfect Gaussian orientation selection retains the high-minimum obstruction below.

## A direct comparison on the same graph

Take the unary ideal \(L=(1+ib)R\) in the ordinary coefficient norm, where \(R=\mathbb Z[\zeta_{2n}]\) and \(b\) is a positive even integer. Write \(s=1+b^2\), \(F=\mathbb Q(\zeta)^+\), \(\mathcal O=\mathbb Z[\zeta+\bar\zeta]\), and \(c=(1-\zeta)/(i(1+\zeta))\in\mathcal O^\times\). In the displayed ideal chart let \(\Omega=2L/(1+\zeta)\). Its arm metric is \(q_\beta(y)=\|(1+\zeta)y\|_{\rm coeff}^2/4\).

The unrotated lattice \(2R/(1+\zeta)\) consists of \((k,j)\in\mathcal O^2\) with \(j\equiv ck\bmod 2\mathcal O\). Multiplication by \(1+ib\) gives \(u=k-bj,\ v=bk+j\), hence \(v-bu=sj\). As \(b\) is even, the graph in \((u,v)\) has \(T=\mathcal O,\ A=2s\mathcal O\), and \(\eta(u)=(b+sc)u\bmod 2s\mathcal O\). Indeed \(j\equiv cu\bmod2\) permits every \(u\), and its choices differ by \(2\mathcal O\). The slope \(B=bI_d\) gives the exact joint price \(s(q_\beta(k)+q_\beta(j))\). The chart exponent of \(T/A\) gives \(2s\), from which an integer square root recovers \(b\). There is also an input-only written presentation \(G=sI,\ J\) the signed shift. Its first basis vector is sent to \(1+ib\) in this chart. A different scalar chart can make the graph smaller.

In power-basis coordinates the image \(w=(1+\zeta)y\) for \(y\in\mathcal O\) consists exactly of the integral words fixed by \(w\mapsto\zeta\bar w\). This involution pairs distinct sites \(h,1-h\bmod n\) with known signs. A fixed word has even coefficient sum, so it is divisible by \(1+\zeta\), as \(R/(1+\zeta)=\mathbb F_2\). The quotient is real. Keeping one coordinate from each pair identifies \(\mathcal O\) with \(\mathbb Z^d\) and gives \(q_\beta(y)=\|y_{\rm pairs}\|^2/2\). Multiplication by \(c\) modulo two permutes pairs, since \(c=i-2i/(1+\zeta)\) gives \(cw\equiv iw\bmod2R\).

The zero-carry nonzero incumbent costs \(2s\). All competitors have \(\|j_{\rm pairs}\|^2\le4\). Each such carry fixes the parity of \(k\), since \(c^2=-1\bmod2\) on the graph. Independently use zero at even sites and either sign at odd sites. At most four sites are odd. The number of carries is polynomial in \(n\), uniformly in \(\log b\), and the boundary search reconstructs every tie. The mixed fibers give the strictly better answer \(s\). The independent reference shell in the original coordinates consists of the \(2n\) roots times \(1+ib\).

The explicit first-arm method visits at least \((2\lfloor\sqrt{s/(2d)}\rfloor+1)^d\) labels of cost at most \(\mu/4\) in this same chart. Choose the pair coordinates independently in the indicated symmetric interval. Their squared arm costs are at most \(s/4\) and their residues modulo \(2s\) are distinct. This count can be exponential in the binary input length at fixed dimension. The family is isometric to a scaled cube and compares the two computations on the same graph.

An exact replay checked \(n=4,8,16,32\) at \(b=2,8,256,2^{40}\). In all 16 cases it recovered the entire shell in the written coordinates and compared each candidate energy in both coordinate systems. At degree eight it tested 89 carries for each slope. For \(b=2^{40}\) the analytic lower bound on the first-arm list exceeds \(3.65\cdot10^{47}\). [Exact replay](../../../code/research-audits/dyadic-single-row/check_real_glue_carries.py)

## What scalar directions cost on high-minimum unary inputs

Let \(B\) be multiplication by any \(b\in F\), put \(t=1+ib\), and let \(W=\Omega\cap tF\) in the paired Euclidean metric. The projected lower bound at \(a=v-bu\) is \(\operatorname{av}_F(\beta a^2/(1+b^2))\). The physical kernel is \(W\). The sublattices \(W,iW\) are orthogonal and have equal covolume in their spans. Writing \(E=[\Omega:W+iW]\), the determinant formula for an orthogonal projection gives

\[
  \operatorname{covol}_{S_B}(P)=
  \frac{\operatorname{covol}(\Omega)}{\operatorname{covol}(W)}
  =\sqrt{\frac{\operatorname{covol}(\Omega)}{E}}.
\]

The reflection \(z\mapsto(t/\bar t)\bar z\) preserves \(W+iW\). Thus \(E\ge[\Omega:\Omega\cap(t/\bar t)\bar\Omega]\). The corresponding phase on \(L=(1+\zeta)\Omega/2\) is \(\zeta t/\bar t\). The vertical projection follows by rotating the two arms.

Put \(g=(\det G)^{1/n}\) in the written basis, so \(\operatorname{covol}(\Omega)=g^{n/2}\). A translate of a projected ball of radius \(\sqrt\mu/4\) contains at least its volume divided by \(\operatorname{covol}_{S_B}(P)\) points. Subtract one of them. Their differences are distinct feasible carries through squared floor \(\mu/4\). The real unit ball contains a cube of side \(2/\sqrt d\), so the number is at least

\[
 \sqrt E\left(\tfrac12\sqrt{\mu/(dg)}\right)^d .
\]

Feasibility means every counted carry has an integral source lift. That lift can exceed the cap. On all but an \(\exp(-\Omega(n))\) fraction of the canonical unitary classes, \(\mu/g\ge cn\) and every reflection phase has defect at least \(n^{n/4}\exp(-O(n))\). Consequently every field-scalar slope on these inputs, including one chosen using \(G,J\), has at least \(n^{n/8}\exp(-O(n))\) distinct carries strictly below the true minimum in projected energy. This prices explicit scalar-carry enumeration. Ordinary rational matrices, collective search and methods that certify a winner before exhausting the low floors remain open. [Class minimum](../../IDEAL_CLASS_MINIMUM.md) · [Uniform reflection defect](REFLECTION_CHILD_PRICING.md)

## Every exactly orthogonal rational pair of arms

At ring rank \(r\ge2\) start with any source, clear the Gram denominator, and write \(D=nr=2d\), \(B_0=\max_iG_{ii}\). For any positive integer \(M\) in binary one can produce an input in the same dimension and rank such that **every** rational \(d\)-plane \(W\) satisfying \(W\perp iW\) exposes more than \(M\) distinct projected carries of squared cost at most one quarter of the new minimum. Every new shortest word gives an original shortest word. This quantifier includes metric-dependent rational changes of the two arms.

Set \(X=\lceil M^2(8d B_0)^d\rceil\). The finite-index perturbation gives \(NG\preceq G'\preceq2NG\) and forbids every ordinary orthogonal split of an integral sublattice of index at most \(X\). Its bit time is polynomial in the input and \(\log M\). For any such \(W\), let \(A=L\cap W\); the isometry \(i\) carries \(A\) onto \(L\cap iW\). Therefore \(E=[L:A\perp iA]>X\). The projection of \(L\) onto \(iW\) has covolume \(g'^{D/4}/\sqrt E\), where \(g'=(\det G')^{1/D}\). Indeed \(\operatorname{covol}(A)^2=E\operatorname{covol}(L)\), and projection divides the source covolume by \(\operatorname{covol}(A)\).

A cube of side \(\sqrt{\mu'}/(2\sqrt d)\) in the projection space has a translate containing at least its volume divided by that covolume in projected lattice points. Subtract one of those points. The distinct differences then have squared cost at most \(\mu'/4\). Their count is at least \(\sqrt E(\tfrac12\sqrt{\mu'/(dg')})^d>M\), since \(\mu'\ge N\) and \(g'\le2NB_0\). Each point has an integral source lift by definition of the projected lattice. A unary source may be padded to rank two as in the perturbation theorem. The estimate concerns enumerating all projected carries for exact orthogonal pairs. Oblique cuts can have a different count. [Finite-index perturbation including the unary padding](UNMARKED_COMMENSURABLE_SPLITS_AND_EXACT_SVP.md) · [Average distortion and oblique cuts](FROBENIUS_INVOLUTION_CARRY_SEARCH.md)
