# Ordinary closest points on one graph phase interval

Alexander Kolpakov

For every rational source Gram \(G\), one input-computed positive rational interval of arbitrarily small angular width suffices for exact shortest-vector search. At every point of this interval the objective is ordinary graph CVP, including the zero word. Other short intervals on the same class of graph outputs can encode single integral readings of the source.

## An interval retaining every affordable pair

Let \(B>0\) be the squared cost of a known nonzero source word, \(D\) the ordinary source dimension, and \(0<\eta\le1/8\) a rational. Use the one-coordinate exact graph quotient, increasing its scale to \(T\ge64(1+\sqrt B)/\eta\). Its rational graph Gram and integer surjection satisfy
\[
 T^2 I/2\preceq H\preceq 2T^2 I,\qquad
 H[z-th]=G[Mz]+\Delta^2(j+\ell Mz-t)^2,\quad z=S(Mz)+jh .
\]
Here \(h_1=1\), \((Sx)_1=0\), \(\Delta^2=T^2\rho\), and \(\rho=H_0[h]\ge3/4\). The base rational phase from the real projection suffices. The programmed variants satisfy the same estimates. Enlarging \(T\) costs polynomially many bits in the input and the bit length of \(\eta\). [Graph quotient and phase formulas](EXACT_GRAPH_QUOTIENT_RADIX.md)

For every \(0<G[x]\le2B\), the real minimum lift \(Sx-(\ell x)h\) has first coordinate \(-\ell x\), and \(Sx\) is a nonzero integer vector. Hence
\[
  (T^2/2-2B)/\Delta^2\ \le\ (\ell x)^2\ \le\ 2G[x]/T^2 .
\]
Set \(\alpha=1/(8\lceil\sqrt{\rho}\rceil)\) and \(I=[\alpha,\eta]\). One sign of every such \(x\) has its exact phase in \(I\). The incumbent ensures the interval is nonempty. At every \(t\in I\), the least cost of any \(jh\), including zero, is at least \(\Delta^2\alpha^2\ge T^2/256>2B\), since \(\sqrt\rho/\lceil\sqrt\rho\rceil\ge1/2\). Consequently
\[
    \min_{t\in I}\min_{z\in\mathbb Z^{D+1}} H[z-th]=\mu(G).
\]
Every optimizing \(z\) gives a shortest \(Mz\). Every lift through \(2B\) in this interval has \(z_1=0\), since \(|z_1-t|\le2\sqrt B/T\). Calling ordinary CVP at one named phase costs polynomial time on this graph. The physical length of the segment is \(\Delta(\eta-\alpha)\), which can be large. A prior short-address estimate locates rounded states for an approximate quotient. Projection of the cube and reductions to simultaneous approximation also precede this exact formulation. [Earlier short-address estimate](ROUNDED_RAY_HULL_AUDIT.md) · [Sloane, Vaishampayan and Costa](https://arxiv.org/abs/1004.3072) · [Martin](https://arxiv.org/abs/2003.12173)

## A short interval prescribing an integral reading

Choose any primitive ordinary integral covector on the source. A unimodular change of basis makes it \(x_1\). The first row of \(M\) is \((m,1,0,\ldots)\), where \(m>0\) grows linearly in \(T\) at fixed input. Hence \(h_2=-m\). For a positive integer \(d\) and rational \(0<\theta\le1/4\), use
\[
       I_d=[(d-\theta)/m,(d+\theta)/m].
\]
Increase \(T\) until \(I_d\subset(0,1/8)\) and \(\sqrt{2B}/T<\theta/2\), where \(B\) here can be any positive decision cap. This costs polynomial bit time by doubling \(T\). The leading Cholesky entry being scaled has square \((G^{-1})_{11}/P_{11}\) for the positive rational matrix \(P\) of the quotient construction. A lift through \(B\) has \(z_1=0\) and \(|z_2+mt|<\theta/2\), hence \(x_1=z_2=-d\). Conversely, for every source word through \(B\) with \(x_1=-d\), its real minimum lift has second coordinate \(-d+m\ell x\) of magnitude less than \(\theta/2\). Thus it attains its exact energy inside \(I_d\). Interval decision agrees in both directions with the source cap on this integral fiber. Negating the chosen covector exchanges the signs.

Arbitrary rational subinterval decisions are NP-complete even on exact graphs compiled from free marked sources of ring rank two with their entire ordinary first shell given. Use the strictly diagonally dominant unary MaxCut encoding with \(v\) graph vertices, \(e\) edges, \(c=2e+1\), Gram \(q\), and half target \(u\). Its source minimum is \(c\) exactly on the signed monomials. Its affine distance satisfies \(4\operatorname{dist}_q(u,R)^2=cv+2e-4\operatorname{MaxCut}\). On \(R^2\) use the integral Gram
\[
       G[(x,y)]=4q(x-u y)+A\|y\|_2^2,\qquad A=4c+cv+2e+1 .
\]
Multiplication is in \(R\otimes\mathbb Q\), so the diagonal cyclotomic mark is isometric. Take \(d=1\) and read the constant coefficient of \(y\). At cap \(B=A+cv+2e-4k<2A\), this fiber forces \(y=-1\). Its feasibility is exactly the existence of a cut of size at least \(k\), for \(0\le k\le e\). The unconditioned minimum is \(4c\), attained only at \((\pm X^i,0)\). All parameters, including the dense output Gram, have polynomial bit length. For NP membership a witness consists of \(z\). Its best phase on a rational interval is obtained by clamping \(h^{\mathsf T}Hz/H[h]\) to the endpoints. Feasibility bounds each \(|z_i|\) by its largest absolute segment endpoint coordinate plus \(\sqrt{B(H^{-1})_{ii}}\), proving polynomial witness length. This reduction requests a fiber that omits all the displayed source minima. The global interval has a guarantee of retaining a shortest word. [Unary MaxCut construction and first-shell proof](AFFINE_SIGNED_DOMINANCE_LIMIT.md)

## Polynomially many unit readings covering every shortest word

For the original fixed-rank problem, approximate primal and dual frames followed by saturation of the dual flag supply a nonzero incumbent at squared grade \(B\) and an ordinary integral dual basis \(v_i\). They guarantee \(\sqrt B\|v_i\|\le R_0=D^{O(1)}\), with expected quantum quasipolynomial preprocessing. Take \(R_0\) integral by rounding up. The readings of every primitive word through \(B\) form a primitive vector \(x\in[-R_0,R_0]^D\). The following menu depends only on \(R_0,D\). [Full chart and width bound](JOINT_COORDINATE_GRAPH_CUT.md#acquiring-a-full-chart)

Enumerate \(i\) and integers \(2\le a\le R_0\). In \((\mathbb Z/a)^{D-1}\) construct a \(1/(2a)\)-biased sample space of size polynomial in \(D,a\). Include all its rows reduced to \([0,a-1]\) off coordinate \(i\), completing the \(i\)-th coefficient by every integer from \(-Da-1\) to \(Da+1\). Add the signed coordinate rows and discard rows of content greater than one or zero. To verify coverage take \(a=|x_i|=\max_j|x_j|\). The case \(a=1\) uses a signed coordinate. Otherwise \(\gcd(a,(x_j)_{j\ne i})=1\), so the residue reading on the other coordinates is onto \(\mathbb Z/a\). Fourier inversion for residue one gives probability at least \(1/a-(a-1)/(2a^2)>0\), since every nontrivial pulled-back character is nontrivial. For a hit the missing coefficient \((1-\sum_{j\ne i}c_jx_j)/x_i\) is integral and lies in the enumerated range. The completed row has \(c\cdot x=1\), hence survives the content check. Dimension one needs just the signed coordinate rows. [Azar, Motwani and Naor, explicit cyclic sample spaces](https://cris.tau.ac.il/en/publications/approximating-probability-distributions-using-small-sample-spaces/) · [Jalan and Moshkovitz, deterministic abelian Cayley expanders](https://doi.org/10.4230/LIPIcs.FSTTCS.2021.24)

Thus polynomially many input-chosen unit intervals \(I_1\), each in its own integral chart, retain every shortest word on some branch after orienting the covector. The menu also replaces the quasipolynomial Bézout enumeration in the prior half-degree construction. Its remaining \(2r\) digit guesses are polynomially many at fixed rank, and all packed digits stay polynomially bounded since \(\|c\|_1\le2DR_0+1\). Each resulting receiver keeps its exact inverse for a supplied label. [Half-degree receivers and digit packing](ORBIT_ORTHOGONALITY_AND_HALF_DEGREE_READINGS.md#forcing-a-known-coefficient-while-keeping-the-whole-inverse)

For a winning unit equation put \(y=\sum c_i v_i\), \(K=L\cap y^\perp\), and choose any integral \(v\) with \(\langle y,v\rangle=1\). Computing \(v,K\) uses integer normal form. The squared distance of the projected shift to \(K\) is
\[
 \operatorname{dist}(\operatorname{proj}_{y^\perp}v,K)^2
      =\mu-1/\|y\|^2\le(1-P_D^{-2})\mu(K),\qquad P_D=(2DR_0+1)R_0 .
\]
Indeed the unit fiber has minimum exactly \(\mu\), \(\sqrt B\|y\|\le P_D\), and \(\mu(K)\ge\mu\) for \(D>1\). Its rank is \(D-1\); the original cyclotomic mark need not preserve it.

On the canonical selfdual unary family of covolume one with \(\mu\ge0.999D/(2\pi e)\), every winning row in the menu satisfies \(\sqrt\mu\le\|y\|\le D^{O(1)}\). Since \(y\) is primitive, \(K\) has Euclidean covolume \(\|y\|\) by the spacing of its parallel layers. With \(m=D-1\), packing \(m\)-balls of radius \(\sqrt{\mu(K)}/2\) gives
\[
   \mu(K)\le4\bigl(\Delta_m\|y\|/\operatorname{vol}B_2^m\bigr)^{2/m}.
\]
The sphere-packing density bound \(\Delta_m\le2^{-0.598m}\) and Stirling's formula give \(\mu(K)/\mu\le4\cdot2^{-1.196}/0.999+o(1)<1.8\). The squared distance of every winning target is therefore above \(0.55\mu(K)\) for sufficiently large \(D\). This exceeds the usual uniqueness guarantee at radius \(\lambda_1(K)/2\). A new algorithm could use how the shifts and directions arise jointly from the marked input. [Canonical minimum estimates](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md) · [Cohn and Zhao, sphere-packing bounds](https://arxiv.org/pdf/1212.5966#page=2)

## Coordinatewise rounding at a named phase

For integral source grades one can transfer the decisions and shortest-word search to the single scalar function
\[
             f(t)=T^2\sum_{i=1}^{D+1}\operatorname{dist}(t h_i,\mathbb Z)^2.
\]
Use the earlier integer projection construction with \(H_0=I\), \(CC^{\mathsf T}=G^{-1}\), and \(\widehat G=T^2(MM^{\mathsf T})^{-1}\). Increase \(T\) until \((1-\epsilon)G\preceq\widehat G\preceq(1+\epsilon)G\) for \(\epsilon=1/[32(B+1)]\), and impose the interval tests at cap \(B+1\). The two comparisons are rational semidefinite tests. Termination in polynomial bit length follows from \(\|M/T-[C,0]\|\le2(D+1)/T\) and the polynomial bit bound on \(\|C^{-1}\|\). The exact lift identity now holds for \(\widehat G\) with \(H=T^2I\) and \(\rho=\|h\|^2\). Coordinatewise rounding computes \(f(t)\) at a specified rational \(t\). [Cube projection and spectral error](DIAGONAL_LOW_RANK_MINIMIZATION.md)

If the prescribed source fiber has a word through \(B\), its best arc score is at most \(B+1/32\). If it has none, every putative arc score below \(B+31/32\) would identify the prescribed fiber and cost at least \((1-\epsilon)(B+1)=B+31/32\). Thus the threshold \(B+1/2\) has a two-sided margin of \(15/32\) in these scaled units. The arbitrary-arc NP-completeness conclusion holds even for this sum of unweighted squared distances after dividing the threshold by \(T^2\). With the global interval and a source incumbent, \((1+\epsilon)\mu<(1-\epsilon)(\mu+1)\) ensures that every optimizer returns an original minimum. The approximate quotient may separate ties or lose the original isometry. The earlier exact graph quotient preserves the original values. Simultaneous approximation already has classical complexity results. [Lagarias](https://doi.org/10.1137/0214016) · [Prior scalar search](ONE_PRICE_GRAPH_CUT_SELECTION.md)

An exact degree-two check used \(G=((5,-3),(-3,2))\), \(J=((3,-2),(5,-3))\), \(T=2^{34}\), \(B=5\), and \(\eta=1/64\). Nearest-integer Cholesky rounding gave rows \((23049213204,1,0)\), \((33415553262,11582665441,1)\) of \(M\). With the exact graph formula, rational arithmetic verified the quotient Gram, graph signs, the lower spectral bound, and pure-word exclusion. Enumerating the source through \(2B\) found 18 antipodal pairs, with one positive exact phase in the global interval for each. The interval with \(d=1,\theta=1/4\) retained all four words with \(x_1=-1\) through \(B\) and had minimum one. The source inverse Gram bounds both coordinates by 12 in this check. [Joint optimization on intervals with shared frequencies](COMMON_FREQUENCY_GRAPH_INTERVALS.md)

The scalar form also admits an exact prefix search that skips breakpoints. For fixed integers \(z_1,\ldots,z_j\), put \(S_j=\sum_{i\le j}h_i^2\), \(t_j=\sum_{i\le j}h_i z_i/S_j\), and \(E_j=T^2\sum_{i\le j}(z_i-h_i t_j)^2\). The best **unconstrained** prefix price after appending \(v\in\mathbb Z\) is
\[
 E_{j+1}=E_j+\frac{T^2 S_j}{S_j+h_{j+1}^2}(v-h_{j+1}t_j)^2 .
\]
This follows by completing the square in one common real variable. Enumerate just the integers satisfying \(E_{j+1}\le b\). Retain a prefix only when \(E_{j+1}+T^2S_{j+1}\operatorname{dist}(t_{j+1},I)^2\le b\), where here the distance is to the original closed interval. At the last coordinate this test gives the exact interval minimum for that integer word. Start at \(z_1=0\) on the compiled intervals at their stated caps. Exact rational interval comparisons and backpointers take polynomial bit work per tested extension. The number of nodes is at most a dimension factor times
\[
    \prod_{j=1}^{D}\left(1+\frac{2\sqrt b}{T}
                    \sqrt{1+\frac{h_{j+1}^2}{S_j}}\right).
\]
This is an all-input common-phase search with an explicit cost. A binary-height shear can make even the first branching count large. In the degree-two cube written in the basis \((1,0),(A,1)\), the scalar construction has \(m/T\to\sqrt{1+A^2}\) as \(T\) grows at fixed \(A\). At cap \(b=1\) and \(\eta=1/8\), all choices \(z_2=-k\) with \(A/4\le k\le A/2\) survive the exact interval test for sufficiently large \(T\). Indeed \(E_2=T^2k^2/(1+m^2)<1\), and \(t_2=mk/(1+m^2)\) lies between \(\alpha=O_A(T^{-2})\) and \(1/8\). This counts the actual prefixes in this order. The input cube also admits a short reduced basis. [Classical lattice enumeration of Fincke and Pohst](https://doi.org/10.1090/S0025-5718-1985-0777278-8)

For \(n\ge4\), polynomially many unit subarcs can each prescribe four linked coefficients at once. Rounding in the span of four eighth-root rotations shows that every minimum is either a primitive generator of its quartic line or \(1-\zeta_8\) times a shortest generator. A polynomial list of surjective quartic-linear readings reaches the value 1 on such generators. Packing its four bounded coefficients into one primitive integer reading preserves that value exactly throughout the cap. The remaining affine kernel inherits the quartic action and has ordinary dimension \(D-4\). [Quartic rounding, catalogue and interval packing](QUARTIC_UNIT_READING.md)
