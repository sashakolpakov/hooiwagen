# Field lines connected by short moves between prime frequencies

Alexander Kolpakov

There are polynomial-bit, four-track prime endpoints of dyadic field degree \(m\) with a unique field line containing all shortest words and \(\exp(\Omega(m))\) field lines containing words of squared cost at most \(9\mu/5\). Here \(\mu\) is the actual endpoint squared minimum. On a ball containing these words, the connected components for bounded rational polynomial moves are exactly the nonempty field lines, with every two points on a line adjacent. We give the coefficient bounds for this classification and the sharp exponent in the prime for reaching a named point on another line. The question of selecting a destination using the full input remains open.

## Moves at the true cost

Let \(E=\mathbb Q(\eta)\), \(O=\mathbb Z[\eta]\), \(\eta\) a primitive \(2m\)-th root, and \(m\) dyadic. On \(V=O^s+\mathbb Z u/p\) use squared coefficient norm. Assume the action of \(\eta\) on \(V/O^s=\mathbb F_p\) is multiplication by \(\omega\). The common ratio in the printed tracks is \(\omega^{-1}\). At odd \(p\) the centered representative of each label is unique.

A move between nonzero \(k,k'\) satisfies \(b(\omega)k'=a(\omega)k\), with both evaluations nonzero. Its height is the **sum** \(H(a,b)=\|a\|_1+\|b\|_1\) in the integral power basis. For any representing words \(z,z'\), the difference \(bz'-az\) is integral. Signed convolution has operator norm at most coefficient one-norm. Hence
\[
       H(a,b)\max(\|z\|,\|z'\|)<1\quad\Longrightarrow\quad bz'=az. \tag{1}
\]
Any path of moves of height at most \(H\) between different \(E\)-lines must visit a word of squared cost at least \(1/H^2\). The same statement holds with any interleaved exact searches within the current line. From a word one obtains its saturated line section by intersecting \(V\) with the rational span of its \(m\) rotations using integer normal forms. Ordinary exact SVP costs \(2^{O(m)}\operatorname{poly}(\beta)\) on this section. Even a free optimizer on each such section leaves (1) in force.

## Many lines in an actual near-shell

Put \(n=2m\), \(K=\mathbb Q(\zeta_{2n})\), and \(\eta=\zeta_{2n}^2\). Use canonical unitary ideals \(I\) in the image of \(1-\mathrm{conj}\) on the class group of \(K\), with normalized coefficient trace form. Two previous estimates hold simultaneously on a proportion tending to one of this ensemble. There are \(\exp(\Omega(n))\) words through squared grade \(7\mu(I)/4\), with \(\mu(I)\le n\). Every \(E\)-line \(U\) has \(S=I\cap U\) of covolume at least \(n^{n/16}\exp[-O(n)]\). Such ideals have representatives with polynomial-bit bases. [Near-shell count](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#exponentially-many-profiles-pass-the-voronoi-relevance-test-below-twice-the-minimum) · [Uniform line covolumes](ORTHOGONAL_LINE_LABEL_RANK.md#from-a-field-line-to-an-integral-ideal) · [Canonical representatives](../../IDEAL_CLASS_MINIMUM.md)

Set \(d_U=\operatorname{covol}(S)^{1/m}\gg n^{1/8}\). The determinant-one lattice \(S/d_U\) is stable. A destabilizing first canonical-filtration subspace would be proper, nonzero and invariant under \(\eta\), whose rational action on \(U\) is irreducible. At \(u_0=10(\log m+2)\) the reverse Minkowski theorem gives \(\sum_{x\in S}\exp(-\pi u_0^2\|x\|^2/d_U^2)\le3/2\). In particular, on **every** line,
\[
 \#\{x\in S:\|x\|^2\le4n\}\le(3/2)\exp(4\pi n u_0^2/d_U^2)
          \le\exp(O(n^{3/4}\log^2 n)). \tag{2}
\]
Dividing the near-shell count by (2) gives \(\exp(\Omega(n))\) distinct \(E\)-lines. [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Isolating a winning line

Write \(x=x_1+\zeta_{2n}x_2\) in two tracks over \(E\). The interleaving preserves coefficient norm. Let \(D_0\) clear basis denominators for \(I\). Enumerate the \(4m\) maps \(P_l\) placing \(\eta^j x_b\) in track \(a\) and zero in the other, \(a,b\in\{1,2\}\), \(0\le j<m\). Each has norm at most one. The integers \(D_0^2\langle x,P_lx\rangle\) give, up to scale, signs and coefficient order, the Hermitian entries of \(xx^*\). Equality of these integers for two nonzero words puts them on the same \(E\)-line, by equality of the images of the two matrices.

Use \(h=16nD_0^2+2\), \(U_0=\sum_{l=1}^{4m}h^{-l}P_l\), and \(F=1+\delta U_0\) with \(\delta=1/(2000nD_0^2h^{4m})\). On words of squared norm at most \(4n\), the difference of two scaled digits has absolute value at most \(8nD_0^2\). Thus different digit lists give values of \(\langle x,U_0x\rangle\) separated by at least \(1/(D_0^2h^{4m})\), by positional uniqueness and the common denominator. Also \(\|U_0\|<1\). For equal-grade words on different lines the difference of the linear terms of \(\|Fx\|^2\) strictly dominates the difference of the quadratic terms, which is at most \(8n\delta^2\). Unequal original grades are separated by \(D_0^{-2}\) and remain ordered through \(4n\). All words above \(4n\) stay above all transported \(7\mu(I)/4\)-words by the bounds \((1-\delta)\|x\|\le\|Fx\|\le(1+\delta)\|x\|\).

Clear denominators by a positive integer \(D_c\) to obtain \(C=D_c F I\subset O^2\). Its computation from the given ideal has polynomial bit cost and needs no shortest word. Use the known cap \(B=4D_c^2 n\). The invertible \(E\)-linear map transports all the lines. There is a unique line containing the minimizers in \(C\), and the preceding near-shell lines have words within a factor \((7/4)((1+\delta)/(1-\delta))^2\) of \(\mu(C)\).

## Transport to a prime endpoint

In the rank-two prime construction set \(D=2m\), \(d=[O^2:C]\), \(H_0=16D2^D\), \(F_0=1000D^2 H_0(B+1)\), \(X_0=p^{1/(2m)}\), and \(t=\lfloor X_0/F_0\rfloor\). This last integer is computed by integer root. For \(p>d\) split, the same row algorithm gives \(V=O^4+AC\), \(V\cap AE^2=AC\), and
\[
 \|tA-\iota\|_{\rm op}\le\sqrt{2D}(D+1)H_0t/X_0\le e,\qquad
       e=1/[100(B+1)],
\]
where \(\iota\) appends zero tracks. Its determinant ideal estimate puts every word of length at most \(R=2\sqrt B/t\) in \(AC\) provided \(t^3>48m\sqrt B(pd)^{1/m}\). It suffices that \(X_0>384m\sqrt B F_0^3 d^{1/m}\) and \(X_0\ge2F_0\), since then \(t\ge X_0/(2F_0)\). Increase the prime scale so \(R<1/2\) and \(6\sqrt{mB}\,R<1\). For example, take the starting lower endpoint of the progression-prime sampling interval to be \(2^{4m^3 L}\), with \(L=m+2+\lceil\log_2(1000m(B+1)(d+1)F_0^3)\rceil\); try a squared-logarithmic budget of candidates in each dyadic interval, increasing \(L\) by one on exhaustion. The prime-density estimate and restart proof give polynomial expected bit cost. Every accepted scale satisfies these inequalities. [Prime sampler, rounded rows and determinant proof](PRIME_CANONICAL_FIRST_MINIMUM.md)

All nonzero words in the \(R\)-ball are centered, have nonzero labels and are \(Ax\) with \(\|x\|\le2\sqrt B/(1-e)<3\sqrt B\). At a global minimum, the integer grades of \(C\) are preserved by the error bound, so all global minimizers lie on one line. The near-shell witnesses all have squared grade at most \(9\mu(V)/5\), since \((7/4)((1+\delta)/(1-\delta))^2((1+e)/(1-e))^2<9/5\) for the given \(B\). They lie in the \(R\)-ball. Conversely, any word through \(9\mu(V)/5\) pulls back to an \(I\)-word through \(4n\), using the same upper and lower distortions. Hence (2) still bounds the number on each line through this smaller ball. A uniformly chosen nonzero word in the smaller ball lies on the winning line with probability \(\exp[-\Omega(n)]\) or less.

## Exact components and an attainable transition height

Take two nonzero words \(Ax,Ax'\) on the same line in the \(R\)-ball. Since \(A\) is injective over \(E\), take a common nonzero source coordinate \(j\) and set \(b=x_j,\ a=x'_j\). Then \(bAx'=aAx\), with \(H(a,b)\le6\sqrt{mB}\). Both evaluations are nonzero because a nonzero integral coordinate with zero evaluation has norm divisible by \(p\), whereas \(|N(x_j)|\le\|x_j\|^m<p\). For any
\[
                    6\sqrt{mB}\le H<1/R
\]
the induced move graph on the nonzero \(R\)-ball therefore consists of complete graphs, one per field line. For any adaptive choice of moves under the same bound, escaping such a line requires the energy excursion (1), even if the search ranges outside this ball.

For any **named** nonzero labels \(k,k'\), the congruence \(a(\omega)k=b(\omega)k'\) defines a rank-\(2m\) lattice of determinant \(p\) in the integral coefficients of \((a,b)\). HNF followed by LLL gives a nonzero vector with Euclidean length at most \(2^{(2m-1)/4}p^{1/(2m)}\). If either evaluation vanished, both would vanish, and a nonzero component would have length at least \(p^{1/m}\) by norm divisibility. Thus \(p^{1/(2m)}>2^{(2m-1)/4}\) guarantees a legal move with height at most
\[
                    \sqrt{2m}\,2^{(2m-1)/4}p^{1/(2m)}.
\]
For any two points in different components of the constructed ball, (1) requires direct-move height at least \(1/R\ge p^{1/(2m)}/(4F_0\sqrt B)\). The exponents in \(p\) agree for fixed source. With the displayed scale both bounds are \(p^{(1+o(1))/(2m)}\) as \(m\) grows. The LLL move costs polynomial *bit* time regardless of its large numerical height. One can thus reach any specified nonzero frequency efficiently. Bounded-height paths following the true energy can remain on a nonwinning line even given a free optimizer on each visited line. Selecting several independent words jointly or generating a destination from the full Gram requires a separate analysis.

## A power-of-two modulus and the last bits

The same partition occurs on an actual homogeneous graph \(G_M(Q)=\{(x,y):y=Mx\bmod QO^2\}\), \(Q=2^k\), \(M\equiv I\bmod 2O\), with two input and two output tracks of degree \(m\). A label is now the vector \(x\bmod QO^2\). Allow any integral scalars \(a,b\) and any neighboring label with \(bx'\equiv ax\bmod QO^2\) and with common value nonzero. This includes noninvertible scalars and every compatible choice of next label. The graph congruence implies \(b(x',y')-a(x,y)\in QO^4\). Thus any path crossing a field line under height bound \(H\) must visit a word of squared cost at least \(Q^2/H^2\).

Apply the dyadic graph compiler to the same integral source \(C\) and cap \(B\). In its notation \(K_0=1+a_0^2\), \(\Delta=2a_0D+D^2\), \(T_0=K_0(B+1/2)\), choose \(a_0\) dyadic with \(\Delta(B+2)<K_0/4\). Every word of squared grade below \(T_0\) has the form \(w(x)=(x,(a_0 I+E_0)x)\) for an actual \(x\in C\), \(\|x\|^2\le B\). The map is injective and \(E\)-linear, and \(\big|\|w(x)\|^2-K_0\|x\|^2\big|\le\Delta\|x\|^2\). Every \(x\in C\) through \(B\) lifts below \(T_0\). Choose \(Q\) before rounding \(M\) to satisfy the compiler's lower bound and \(Q>2\sqrt{mBT_0}+2\sqrt{T_0}\). [Dyadic graph lift and rounding estimates](../../DYADIC_GRAPH_LIFT.md#an-unscaled-graph-with-a-unit-multiplier)

For two collinear nonzero words below \(T_0\), take \(a=x'_j,\ b=x_j\) in a common nonzero source coordinate. Then \(bw(x')=aw(x)\), with \(H(a,b)\le2\sqrt{mB}\). The common product is nonzero in the field and has length \(<Q\). If its input residue vanished modulo \(Q\), its output would vanish there too by the graph equation. This would put a nonzero product of length less than \(Q\) in \(QO^4\). In fact for any such nonzero word and any nonzero scalar of one-norm at most \(Q/\sqrt{T_0}\), its input residue survives by the same argument, including when the scalar is a nonunit. For \(2\sqrt{mB}\le H\le Q/\sqrt{T_0}\) the components below \(T_0\) are complete field-line sections. Each word is centered since \(Q>2\sqrt{T_0}\). Restricting moves to units preserves the excursion bound and may split the components further. Integer-grade precision preserves the unique winning line. The same near-shell witnesses occur through \(9\mu(G_M)/5\), by (3) of the graph lift. These power-of-two moduli have polynomial written size and permit choices of multiplier using all the bits.

## Recovering the source plane from the endpoint alone

For the prime endpoints above, an ordinary LLL computation on the written rank-\(4m\) lattice recovers the whole rank-\(2m\) section containing the winner. Indeed two \(E\)-independent words of length at most \(R\) exist by the count, and their rotations give \(2m\) ordinary independent words of this length. For any word off \(AE^2\), some three-row minor is nonzero. Expanding along that word gives
\[
 \|v\|\ \ge\ t^2/[24m(pd)^{1/m}].
\]
The chosen starting scale satisfies \(2^{(4m-1)/2}R<t^2/[24m(pd)^{1/m}]\). In detail it suffices that \(X_0>384m\sqrt B F_0^3 d^{1/m}2^{(4m-1)/2}\). Each of the first \(2m\) LLL vectors has length at most \(2^{(4m-1)/2}\lambda_{2m}(V)\), so their rational span is precisely \(AE^2\). Saturate it in \(V\) by normal forms to recover \(AC\) with its actual induced metric. This acquires a minimum-bearing plane in polynomial bit time from the prime graph, with no supplied short words. Its ordinary dimension is the original \(2m\). The count above applies to choosing one field line inside this acquired plane. [Related source-plane filtration](CYCLIC_JOINT_SCORE_AUDIT.md#a-filtration-boundary-still-contains-the-original-problem)

## Components arbitrarily close to the first grade

The companion construction gives a polynomial-bit ideal \(I_j\), contained in a canonical unitary \(I_0\), with at least \(2^{\Omega(n^{\theta/2}/\log n)}\) distinct \(E\)-lines through \((1+n^{-1+\theta})\mu(I_j)\) for each fixed \(0<\theta<1\). It uses a fresh panel of congruences and a uniform bound on the number of cheap words on any line that meets the cap. Each witness here has squared norm less than \(n\). [Source ideal and line count](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md)

Use \(I_j\) in the isolation step above, with the denominator of \(I_0\), and transport its entire near-shell through either construction. For a prescribed fixed \(0<\epsilon<1\), take \(\theta=\epsilon/2\). The two multiplicative losses relative to the relevant true minimum are \(1+O(\delta)\) from the change \(F\), \(1+O(1/B)\) on the prime graph or \(1+O(\Delta/K_0)\) on the dyadic graph. Here \(B\ge4n\) and \(\Delta/K_0<1/[4(B+2)]\), so the resulting factor is at most \(1+n^{-1+\epsilon}\) for large \(n\). Only the empty subset can supply the isolated line if the isolation tie rule was used to define the subset words. In any case at most one of the distinct transported lines is globally winning. Taking the cheapest actual word on each remaining line gives a nonglobal line optimum in this same narrow band. Relation (1) and its dyadic version hold along arbitrarily long paths, including paths through words above the narrow band. A direct choice of a line using the input matrix remains possible.

The coded-panel version gives a window small enough to state without a fixed power loss. Put
\[
       s=\lfloor\log^2 n\,\log\log n\rfloor,\qquad
       \rho_n=(\log n)^3(\log\log n)^2/n .
\]
It supplies \(2^{\Omega(s)}\) distinct lines at source grade \((1+\rho_n)\mu(I_j)\), with probability \(1-O(1/\log\log n)\). Both transports give at least this many distinct lines at relative grade \(1+2\rho_n\) for all large \(n\), since their extra distortion is \(O(1/n)=o(\rho_n)\). Only one is globally winning. An independent expected-polynomial-time split-prime sampler produces the required unitary class, and the panel and both matrix encodings are computed before any shortest word is known. No oracle is used to produce the instances. Computing the word for a *named* panel message using the companion theorem does require its stated SVP oracle. [Coded panels and the shrinking window](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md#more-lines-using-separated-masks-and-polynomial-size-primes) · [Class sampling via an unramified extension](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Every word through this transported narrow cap has preimage of squared norm less than \(n\) in \(I_0\). Indeed the terminal Minkowski bound in the coded proof is at most \(c_0n\) for a fixed \(c_0<1\), and the remaining distortion tends to one. Each such field line contains only \(\exp(O(\log^2 n))\) eligible words by the strengthened Gaussian estimate there. Thus even choosing a uniformly random actual nonzero word in the narrow band extended down to the first grade, followed by exact optimization anywhere on its line, succeeds with probability at most \(2^{-\Omega(s)}\). For any prescribed bound \(H\), enlarging \(Q\) in advance can make \(Q^2/(H^2T_0)\) arbitrarily large at cost linear in the added bits. For example, a further factor \(2^{n^2}\) in the chosen \(Q\) gives superquasipolynomial headroom simultaneously for every fixed \(C\) and \(H=2^{C\log^2 n}\). The prime case has the corresponding \(1/(H^2 R^2)\) headroom. The size bound on \(H\) concerns numerical height. Applying a succinctly represented polynomial may take only polynomial bit time. [Independent panel and sampling audit](NEAR_FIRST_FIELD_LINE_PANEL_AUDIT.md)

As a finite check of the dyadic edge rule, take \(O=\mathbb Z[i]\), the two-by-two identity slope, \(Q=64\), squared grade \(<20\) and total multiplier height \(H=9\). A direct integer check enumerated the 424 nonzero words \((x,x)\) with \(2\|x\|^2<20\). Grouping all nonzero \(a x\bmod 64\) by the residue and imposing the height bound on each pair gave 1,628 unordered edges. Checking the vanishing of the Gaussian two-by-two determinant on every pair gave the identical edge set, in 78 field lines.
