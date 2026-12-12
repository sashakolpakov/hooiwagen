# An integral cyclic filter for the monic cycle

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\). Minimize the ordinary coefficient squared norm of a nonzero integral word \((x,z)\) satisfying \((X+\gamma)x+c\cdot z=0\). Assume \(c\in\mathbb Z^k\) is primitive, as in the [all-input monic reduction](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md), and put \(M=\|c\|^2\). An integral filter consists of \(0\ne A\in R\) and \(0\ne h\in\mathbb Z\) such that
\[
             (X+\gamma)A\equiv h\pmod{MR}.
\]
Let \(H_*\) be the least \(H=\max(\lceil\|A\|\rceil,|h|)\). A deterministic exact first-minimum and witness algorithm costs \((1+H_*)^{O(k)}\operatorname{poly}_k(n,\beta)\) in the input bit length \(\beta\), including acquisition and unsuccessful tests. In particular \(\log(1+H_*)=O(\log^2 n+\log\beta)\) suffices at fixed \(k\).

## A trial word and a bound on every winning coordinate

Use the [torus and boundary lattice of the reversible-cycle solver](MONIC_CYCLE_REVERSAL.md#a-finite-identity-and-its-recognition). For \(K_0=\ker_{\mathbb Z}c\), choose \(b\in\mathbb Z^k\) with \(c\cdot b=1\) and put \(p=b-c/M\). Then \(Mp\in K_0\), and
\[
 e(t)=\min_{v\in tp+K_0}\|v\|^2,\qquad
 \min_{c\cdot z=t}\|z\|^2=t^2/M+e(t).
\]
The square root of \(e\) is the translation-invariant torus distance from zero. Set \(\omega=1+(|\gamma|-1)^2/M\). Compute the squared minimum \(\lambda\) of the ordinary rank-\(k\) lattice
\[
 T=\{(s,v):s\in\mathbb Z,\ v\in sp+K_0\},\qquad
 G(s,v)=\omega s^2+\|v\|^2 .
\]
A basis consists of \((1,p)\) and an integral kernel basis in the second component.

Take a shortest \((s,v)\). If \(s=0\), its second component on one site gives a legal nonzero word of grade \(\lambda\). Otherwise use \(x=sA\) and cheapest constant-track lifts at every site. Only the constant coefficient of \((X+\gamma)A\) can be nonzero modulo \(M\), so the total torus cost is \(e(sh)\le h^2\|v\|^2\). The remaining cost is at most
\[
 \bigl[1+(|\gamma|+1)^2/M\bigr]s^2\|A\|^2
 \ \le\ 5\omega s^2\|A\|^2 .
\]
Indeed \((a+1)^2-5(a-1)^2\le4\) for nonnegative integers \(a\). Thus the physical minimum obeys \(\mu\le5H^2\lambda\).

Conversely, on any word of grade at most \(B\), put \(r=(X+\gamma)x\). The reverse triangle inequality for the signed shift gives \(\omega\|x\|^2\le B\), and \(\sum_i e(r_i)\le B\). Now \(Ar=hx\bmod MR\). The torus triangle inequality and Cauchy–Schwarz at each site give \(e(hx_i)\le\|A\|^2\sum_j e(r_j)\). Every winning \(hx_i\) therefore appears as the first coordinate of a point of \(T\) with
\[
                 G\le(h^2+\|A\|^2)\mu\le10H^4\lambda .
\]

List this ball by trying all \(J^k\) cosets of \(JT\), with \(J=\lfloor2\sqrt{10}\,H^2\rfloor+1\). Each has at most one ball point, found when present by a fixed-dimensional exact CVP. All metrics and comparisons have polynomial rational bit length. Keep exactly divisible first coordinates and divide by the actual nonzero integer \(h\). Join the resulting scalar states with exact prices \(t^2+(s+\gamma t)^2/M+e(s+\gamma t)\), trying each initial value and closing at its negative. Track a nonzero scalar input and recover attaining integral lifts from the local CVPs. Also test a shortest nonzero pure \(K_0\) word on one site when its rank is positive. Ties can return any attaining word.

## Acquiring the filter

For a seed \(u=A_{n-1}\bmod M\), compute \(A_{i-1}=-\gamma A_i\bmod M\) backward for \(i=n-1,\ldots,1\). The constant residue is \(h=\gamma A_0-A_{n-1}=-(1+\gamma^n)u\bmod M\). Use shortest centered representatives for each coefficient and \(h\). If \(h\equiv0\), choose \(h=M\). If \(u=0\), all coefficients vanish modulo \(M\), so choose \(A=M\) and \(h=M\). These choices minimize the height at the given seed under both nonzero requirements, including \(M=1\). At a proposed bound \(U\), try the distinct seeds represented by integers in \([-U,U]\), since \(A_{n-1}^2\le\|A\|^2\). Double \(U\) from one, stopping at \(M\) if necessary. Selecting the best filter in the first successful pass gives \(H_*\). All passes together require \(O(1+H_*)\) seed trials and \(O(n)\) modular operations per trial.

The unary packed row has constant columns \((-m-Wt,W)\), \(t^2=-1\bmod m^2\), and \(\gamma=-\lambda_1\bmod m\), where \(\lambda_1^n=-1\bmod m\). Thus \(m\mid M\). Evaluation of the filter at \(X=\lambda_1\bmod m\) gives \(m\mid h\) and \(H_*\ge m\) for every choice of its guard \(W\). Its example \(m=(2^n)^n+1\) has polynomial binary input length. This limits the height guarantee even on the explicit first shell of that family. [Compiler coefficients and example](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md)

Taking the output in a dyadic subfield of degree \(d\) allows a joint search on its \(d\)-coefficient blocks. Exact division inside each block enforces the physical seam. On the same family the least height satisfies \(d\log_2 H_d\ge n^2\) at every subfield degree. [Polynomial outputs and integral block recovery](POLYNOMIAL_CYCLE_FILTER_SEAMS.md)

## Exact cost of optimizing the rotation weights

For \(k=2\), primitivity gives \(M e(t)=|[\iota t]_M|^2\) with \(\iota\) a unit and brackets denoting a centered representative. The exact Lipschitz factor of multiplication by \(v\) on this torus is \(|[v]_M|\). The triangle inequality gives the upper bound, and any \(t\) with \(\iota t=1\bmod M\) attains it for \(M>1\). The sum of the squared factors for all rotations at seed \(u\ne0\bmod M\) is therefore exactly
\[
                         D_u=\sum_{j=0}^{n-1}|[u\gamma^j]_M|^2 .
\]

Minimizing this quantity alone includes the arbitrary unary marked source. Apply the [polynomial-bit cyclic cube compiler](SAME_RANK_CYCLIC_CUBE.md) at rank one. The cyclic numerator has modulus \(Q>1\) and taps \(a\xi^j\), with \(a\) a unit and \(\xi^n=-1\bmod Q\). Set \(M=Q,\ \gamma=[\xi]_Q\). Obtain the required two-entry row as the real and imaginary parts of
\[
             \gcd_{\mathbb Z[i]}(Q,\xi^{n/2}-i).
\]
The generated ideal is the kernel of evaluation \(i\mapsto \xi^{n/2}\bmod Q\), with index \(Q\), so its generator has squared norm \(Q\). Any rational prime dividing both components would make its cyclic additive quotient surject onto \((\mathbb Z/p)^2\). The row is therefore primitive. Gaussian Euclidean division and modular powering take polynomial bit time without factoring \(Q\).

Multiplication by \(a\) permutes the labels. Minimizing \(D_u\) gives exactly the nonzero-label numerator first grade, and a minimizing \(u\) gives the word. The zero-label axis costs \(Q^2\), and the compiler guarantees a nonzero label below it. Its scale-and-round decoder recovers the source grade even from the value alone. On these same rows \(1+\gamma^n=0\bmod M\), so all scalar modular outputs of the full rotation identity vanish. In fact the signed residual map \(r_i=x_{i-1}+\gamma x_i\bmod M\) has kernel projecting at every site onto \(\{t:(1+\gamma^n)t=0\bmod M\}\), by backward propagation from that site. Here every boundary residue has a completion with the entire modular residual zero. Physical scalar costs along those completions still enter the objective. The reduction concerns rotation-weight selection and leaves other methods of solving the monic cycle open.

## A measured test for a named seed

For fixed \(k\) one can price the individual torus multipliers even without testing reversibility. For a given \(v\bmod M\) let \(L_v\) be its least Lipschitz factor on \(\sqrt e\). For \(M>1\), compute all possible closest residuals for \(t,vt\) implicitly as
\[
 r=x-ct/M,\quad w=y-cvt/M,\quad
 c\cdot x=t,\quad c\cdot y=vt,\quad r,w\in\operatorname{Vor}(K_0),\quad 1\le t<M .
\]
Here \(t,x,y\) are integral, and \(c\) denotes its coordinate vector in the subtractions. The fixed-dimensional Voronoi inequalities and the constraints are rational linear. The vector \(r\) is nonzero because the class of \(p\) has order \(M\). Split into the signed choices of a largest coordinate of \(r\) and of \(w\). On each resulting polytope, comparing \(\|w\|_\infty/\|r\|_\infty\) with any specified rational threshold requires just one linear inequality. Bounded integer feasibility and binary search recover the exact maximum \(l_v\) in polynomial bit time: the coordinates multiplied by \(M\) are integers of polynomial bit length, as bounded by any kernel-basis parallelepiped radius. Voronoi ties cause no difficulty since the Euclidean lengths are the same for all closest lifts. The two norm comparisons give \(L_v/\sqrt k\le l_v\le\sqrt k\,L_v\). Thus \(\min(|[v]_M|,\sqrt k\,l_v)\) is a computable upper bound within factor \(k\) of the optimum.

For a named nonzero seed \(u\bmod M\), let \(D>0\) be the sum of the squared upper bounds for \(u\gamma^j,\ 0\le j<n\), and put \(h=-(1+\gamma^n)u\bmod M\). The full rotation identity and Cauchy–Schwarz give \(e(hx_i)\le DB\) on every word through \(B\). Form the rank-\(k\) lattice \(\{(s,v):v\in hsp+K_0,\ s\in\mathbb Z\}\) with norm \(\omega s^2+\|v\|^2/D\), and compute its squared minimum \(\lambda_u\). Its ball through \(2B\) supplies all required scalar labels directly as first coordinates, including if \(h=0\bmod M\). The preceding coset search and signed join cost \((1+\sqrt{B/\lambda_u})^{O(k)}\operatorname{poly}_k(n,\beta)\). For an unknown minimum, double the integral cap until a nonzero physical word passes it; the final cap is less than \(2\mu\) and the number of passes is polynomial in the written bits. This measures the cost for a supplied seed or fully priced finite bank. The filter acquisition above separately covers all seeds of bounded raw height.
