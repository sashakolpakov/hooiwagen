# Pricing a full one-delay graph trajectory

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\), and let \(Q\ge2\) be a power of two. On the graph \(y=(A+bXE_{11})x\bmod Q\), minimize the integer coefficient energy \(q_0(x)+q_0(y)\) over nonzero words in \(R^{2r}\). A short fraction for the tap gives an algorithm polynomial in the **numerical length of the fraction** at fixed \(r\). A different algorithm has this property for a short row of the evaluated matrix \(H(1)\) or \(H(-1)\), even if the tap fraction and its additive order are both large. Both algorithms compute a true minimum and a witness, allowing nonzero coefficients at all \(n\) sites. [One-delay reduction and additive-order transfer](ONE_DELAY_DYADIC_FIRST_MINIMUM.md)

## A finite local alphabet from the tap fraction

Take \(d>0,\ c=db\bmod Q\), and write \(\rho^2=d^2+c^2\). Put \(z=dy-cXE_{11}x\). At each site \((x_i,z_i)\) lies in \(\Lambda=\{(u,v):v=dAu\bmod Q\}\). Give this lattice the local squared norm
\[
 g(u,v)=\|u\|^2+(\|v\|^2+c^2u_1^2)/d^2,\qquad \lambda=\mu(\Lambda,g).
\]
A local minimizer \((u,v)\) gives the one-site graph input \(du\) with output \(v+cXE_{11}u\), of grade \(d^2\lambda\). On any graph word the cross term in the physical norm has magnitude at most \((|c|/\rho)\sum_i g(x_i,z_i)\). Consequently every winning local tuple satisfies
\[
 g(x_i,z_i)\le d^2\lambda/(1-|c|/\rho)\le 2\rho^2\lambda .
\]
List that entire ball. Disjoint balls of radius \(\sqrt\lambda/2\) around its points bound its size by \((1+2\sqrt2\rho)^{2r}\). For two consecutive tuples compute \(y_i=(z_i+cE_{11}x_{i-1})/d\), require integrality and the original congruence, and assign the physical cost at \(i\). The least nonzero path with signed seam is the true minimum. The resulting bound is \((1+\rho)^{O(r)}\operatorname{poly}(\beta)\), where \(\beta\) is the full input bit length. This strengthens the earlier support-interval runtime. Planar Gauss reduction acquires the shortest tap fraction. Even denominators work.

## A short row at either real endpoint

Write \(H=A+bXE_{11}\) and first evaluate at \(X=1\). Choose integer rows \(\ell,f\) with \(\ell_1\ne0\) and \(f=\ell H(1)\bmod Q\). Put \(D=1-X\), \(g=-b\ell_1\), \(K^2=1+\|\ell\|^2+\|f\|^2\). For every graph word,
\[
 z=(\ell y-fx)/D\in R,\qquad z-gx_1\in (Q/D)R.
\]
Indeed \(\ell H-f=gD e_1^{\mathsf T}\bmod Q\), and \(Q/D=(Q/2)(1+X+\cdots+X^{n-1})\) is integral. Modulo \(Q\), this latter ideal consists of zero and the constant coefficient string \(Q/2\). There is **one common bit for the entire trajectory**.

With primes on vectors indicating tracks \(2,\ldots,r\), the coarse site lattice \(\Pi\) consists of ordinary tuples \((u,v',z_i)\) satisfying \(v'=A'u\bmod Q\), \(z_i=gu_1\bmod Q\). Use the sum of their coefficient squares, with minimum \(\lambda\). A graph word uses this lattice or its global \(Q/2\) translate in the last coordinate. Conversely, a candidate path reconstructs the first output by
\[
 y_{1,i}=(z_i-z_{i-1}+f u_i-\ell'v'_i)/\ell_1.
\]
Check divisibility and the original first row on that edge. Other rows already hold. The signed predecessor at the seam applies to the whole tuple.

Place a nonzero minimizer \((u,v',z_0)\) of \(\Pi\) at one site. The word \(x=\ell_1u,\ y'=\ell_1v',\ y_1=fu-\ell'v'+D z_0\) is integral and satisfies all original rows. If only \(z_0\) is nonzero, \(D z_0\ne0\). Cauchy–Schwarz gives the incumbent \(B=5K^2\lambda\). For any word through \(B\), the inverse formula for \(D\) gives
\[
 |z_i|\le (\sqrt n/2)\|\ell y-fx\|\le (\sqrt n/2)K\sqrt B.
\]
Thus the squared radius \((1+nK^2/4)B\) contains each needed site tuple. Packing at \(\lambda\) bounds the alphabet in each of the two translates by \((1+C\sqrt n K^2)^{2r}\) for an absolute constant \(C\). Exact transfer costs \((1+\sqrt n K^2)^{O(r)}\operatorname{poly}(\beta)\). Substitution \(X\mapsto-X\) prices the other real endpoint. In particular \(H=c+b(1-X)\) costs \((1+\sqrt n(1+c^2))^{O(1)}\operatorname{poly}(\beta)\) for any size of \(b,Q\). For instance \(a=3-b,\ b=2^h+2,\ Q=2^{2h+4}\), \(h\ge2\), has \(H=1+2X\bmod4\), \(H(1)=3\), tap order \(Q/2\), and shortest fraction \((1,b)\) since \(1+b^2<Q\) and the determinant of any independent pair is at least \(Q\).

## Proper dyadic phases

Fold \(e\mid n\), \(m=n/e\ge2\), into \(m\) sites over \(O=\mathbb Z[\eta]\), \(\eta=X^m\) a primitive \(2e\)-th root. This is a coefficient isometry. Take a root \(\alpha\in\langle\eta\rangle\), \(D=1-\alpha X\), and rows \(\ell,f\in O^r\) with \(\ell_1\ne0\) and \(f=\ell H(\alpha^{-1})\bmod QO\). Now \(g=-\alpha^{-1}b\ell_1\). The inverse changes to
\[
 D^{-1}=(1+\alpha X+\cdots+(\alpha X)^{m-1})/\delta,\qquad \delta=1-\alpha^m\eta.
\]
Since \(m\) is even, \(\alpha^m\eta\) is primitive of order \(2e\), so \(|N(\delta)|=2\). The possible offsets at the initial site are exactly \((Q/\delta)O/QO\), of order two. The offset advances by \(\alpha\) from site to site. The predecessor at site zero is \(\eta\) times the last site. Check division by the field element \(\ell_1\) for coefficient integrality and test the original modular first row, as above.

With \(q_0\) summed over all row coefficients, set \(K=1+\sqrt{e(q_0(\ell)+q_0(f))}\). At every embedding the relevant row operator norms are at most \(K\). The same one-site construction gives \(B=5K^2\lambda\). Also \(\|\delta^{-1}\|_{\rm op}\le e\), since each conjugate has absolute value at least \(2\sin(\pi/(2e))\) before inversion. Hence \(\|z_i\|\le e\sqrt m K\sqrt B\). Packing in ordinary dimension \(2re\) and min-plus transfer give \((1+e\sqrt m K^2)^{O(re)}\operatorname{poly}(\beta)\). Polynomial row length and \(e=O(\log n)\) suffice for strict quasipolynomial time. [Earlier subfield-height cycle method](../../SUBFIELD_HEIGHT_CYCLE_CVP.md)

## Acquisition, rejected states and scope

Find the least row coefficient norm by affine lattice CVP. An incumbent takes \(\ell=e_1^{\mathsf T}\) and centered \(f\). For each ordinary coefficient of \(\ell_1\), try its first nonzero binary digit, imposing that single residue modulo the next power of two. The incumbent bounds the necessary digit positions. There are \(O(e\beta)\) calls in ordinary dimension \(2re\), and at least one contains a best eligible row. All endpoints and candidate proper phases form a polynomial-size bank. For each alphabet, bound the coordinates from the displayed radius, traverse their low-bit prefixes, and prune empty affine sublattice balls by exact CVP. At most one failed sibling per surviving prefix is charged, with a polynomial-bit depth and a single-exponential dimension factor. Rational \(g\) above is explicitly a scaled rectangular Euclidean norm. Keep a nonzero-use flag in min-plus multiplication, minimize over compatible seam states and backtrack a path attaining the minimum. The two offset classes are kept separate. [Exact Euclidean lattice algorithms](https://doi.org/10.1137/100811970)

Small endpoint rows do not follow from the one-delay promise. In the [unary prime example](UNARY_DEGREE_ONE_DYADIC_GRAPH.md) take \(H=(t-X)/p\bmod Q\), with \(t>8p^2\) of exact order \(2n\bmod p\), and \(Q>t^2+p^2+1\). For any proper phase, \(p f=(t-\alpha^{-1})\ell\bmod QO\). If both coefficient norms are below \(p\), the equality already holds integrally, since the magnitude of each coefficient of the difference is at most \(p(p+t+1)<Q\). At every prime over \(p\), the phase has order dividing \(2e\le n\), whereas \(t\bmod p\) has order \(2n\). Thus \(t-\alpha^{-1}\) is a unit modulo \(pO\), forcing \(p\mid\ell\), impossible for a nonzero row this short. The tap fraction similarly obeys \(pc=-d\bmod Q\) and has length at least \(p\). This concerns the acquired length guarantees. It does not lower-bound time for every way of optimizing these particular graphs.

The [finite replay](../../experiments/single_delay_integrated_trajectories.py) compares the signed-seam transfer against direct enumeration of all centered inputs, with the zero-residue \(Q^2\) competitor. Run \(\texttt{python3 experiments/single_delay_integrated_trajectories.py}\) from the repository root. It checks 192 real-endpoint and 96 tap-fraction answers on **all** scalar slopes at \((n,Q)=(2,4),(4,4),(2,8)\). In 73 endpoint checks only the nontrivial common offset attains the minimum. It also checks eight mixed endpoint rows and four even tap denominators on two-input/two-output graphs, and 16 Gaussian-phase costs on all scalar slopes at \((4,4)\). The replay uses direct bounded local lists at these finite sizes.
