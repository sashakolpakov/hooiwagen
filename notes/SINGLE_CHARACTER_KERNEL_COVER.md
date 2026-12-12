# Covering the native ball by kernels of one rounded character

Fix any nonzero character multiplier at the original split prime. Its coordinate fractions determine a single ordering of the physical sites. For a ternary word, sweeping the thresholds of this ordering gives at most \(n+1\) rational hyperplanes whose union contains every ternary native word. For bounded integer digits, fractional thresholds also give simultaneous equations over a chosen lower field. The entire menu can be constructed before any word, support, or measured reading is known.

## The field kernels

Let \(K=\mathbb Q(X)\), where \(X\) is a primitive \(2n\)-th root of unity and \(n\) is a power of two. Use the coefficient lattice \(R=\mathbb Z[X]\) and the signed rotation \(Jf=Xf\), so in increasing power order \(J(f_0,\ldots,f_{n-1})=(-f_{n-1},f_0,\ldots,f_{n-2})\). At an odd prime \(p\) with \(\omega\) of order \(2n\), the native ideal is \(P=\{f\in R:f(\omega)=0\bmod p\}\). Take an integer digit bound \(\Delta\ge1\), for instance \(\lfloor\sqrt B\rfloor\) at energy cap \(B\ge1\). Fix \(e\mid n\), put \(m=n/e\), \(Y=X^m\), \(E=\mathbb Q(Y)\), and \(S=\mathbb Z[Y]\). Then \([E:\mathbb Q]=e\) and \([K:E]=m\).

Choose any \(t\in\mathbb F_p^\times\), for example \(t=1\), and write
\[
 u_i=[t\omega^i]_p/p,\qquad 0\le i<n,
\]
where the brackets mean the representative in \(\{0,\ldots,p-1\}\). These fractions are pairwise distinct. For a rational vector \(b\in[0,1]^n\) with common denominator \(D\) coprime to \(p\), form the rational coefficient vector \(d=D(u-b)\). Its integer row satisfies
\[
       (pd)_i\equiv Dt\omega^i\pmod p.
\]
In particular \(d\ne0\). Define
\[
 L_d=\{x\in R: \langle d,J^{mj}x\rangle=0
                         \text{ for }0\le j<e\}.
\]
Every member is native, by reducing the \(j=0\) equation for \(pd\) modulo \(p\). The equations cut out one \(E\)-hyperplane. Indeed the coefficient dot product is \(n^{-1}\operatorname{Tr}_{K/\mathbb Q}(\bar d\,x)\). The equations say that \(\operatorname{Tr}_{K/E}(\bar d\,x)\) pairs to zero with \(1,Y,\ldots,Y^{e-1}\) under the nondegenerate trace pairing of \(E\). This relative trace is a nonzero \(E\)-linear functional, as seen by taking \(x=1/\bar d\). The integral kernel has rational dimension \(n-e\) and \(S\)-rank \(m-1\). Compute its full integral basis by taking the integer kernel of the rows \((pd)^tJ^{mj}\). This uses the signed rotations in the original coefficient metric.

## One equation by sweeping a threshold

For \(s\in[0,1]\) put \(b_i(s)=\mathbf1_{\{u_i>s\}}\). For a native word \(f\), the reading \(\langle u-b(s),f\rangle\) is an integer. Its average over \(s\) is zero since the average of \(b_i(s)\) equals \(u_i\). As \(s\) increases past \(u_i\), that reading increases by \(f_i\). If all digits are ternary, the integer readings include zero. This proves the \(n+1\) bound with \(D=1\).

For general bounded digits, either an endpoint reading is zero, or two successive integer readings straddle zero. Interpolating that step gives zero exactly, changing only its pivot entry of \(b\). The needed fraction has denominator at most \(|f_i|\le\Delta\). When \(p>\Delta\), the endpoints and all pivot fractions with denominator through \(\Delta\) therefore give at most \(n+1+n\sum_{D=1}^{\Delta}(D-1)\) trials, including repetitions. Their integer kernels cover the bounded native words, and each kernel lies in \(P\).

## Simultaneous fractional rounding

For the coverage proof fix a native \(f\) with \(\|f\|_\infty\le\Delta\). Define the \(e\)-by-\(n\) integer matrix \(V_{ji}=(J^{mj}f)_i\), with \(0\le j<e\). Every entry has absolute value at most \(\Delta\). Moreover \(Vu\in\mathbb Z^e\), since its \(j\)-th component multiplied by \(p\) is congruent to \(t\omega^{mj}f(\omega)\bmod p\). It suffices to represent \(Vu=Vb\) with a short description of \(b\) in the input ordering.

1. Order the sites by decreasing \(u_i\). The vectors \(b(s)\) are prefixes in this order. Since \(Vu\) is an average of the finitely many \(Vb(s)\), Carathéodory's theorem selects at most \(e+1\) of these prefixes with convex weights giving \(Vu\). Their weighted sum is a fractional vector with at most \(e+2\) consecutive constant pieces.
2. On a piece with constant value \(\lambda\), arrange its sites consecutively as equal unit cells on a circle. For each of the \(e\) rows use its positive and negative parts as densities on these cells. Each nonzero measure is positive and nonatomic and can be normalized to a probability measure. If necessary duplicate a measure so that the family has at least two members. There are at most \(2e\) measures. The proportional splitting theorem of Stromquist and Woodall gives a union of at most \(2e-1\) arcs with the prescribed fraction \(\lambda\) of every measure. The empty and full sets handle \(\lambda=0,1\). When all rows vanish on the piece use the empty set. Subtracting each row's negative measure from its positive one shows that the vector integral on the selected region is exactly \(\lambda\) times the vector integral on the piece. [Stromquist and Woodall, *Sets on which several measures agree*, J. Math. Anal. Appl. 108 (1985), 241–248](https://www.sciencedirect.com/science/article/pii/0022247X85900216)
3. Open the circle at its first site boundary. This gives at most \(2e\) ordinary intervals per piece. Set each site's fraction to the length of its intersection with the selected region. Fully selected cells form at most \(2e\) runs per piece, and at most \(4e\) cells per piece are partially selected since each such cell contains an endpoint. The resulting vector still satisfies \(Vb=Vu\).
4. Keep all full and empty cells fixed and let the partially selected cells vary in \([0,1]\) subject to \(Vb=Vu\). The remaining right hand side is integral. At a vertex of this nonempty bounded polytope the \(k\) strictly fractional columns are linearly independent, since a dependence permits a small perturbation in both directions. Hence \(k\le e\). Choosing \(k\) independent rows and using Cramer's rule gives a common denominator bounded by \((\sqrt{k}\,\Delta)^k\), by Hadamard's inequality. For \(k=0\) use denominator one. Cells rounded up at this step add at most \(4e\) runs per piece.

Consequently \(b\) can be written as at most \(I=6e(e+2)\) intervals of full sites, together with at most \(e\) fractional sites and one positive denominator
\[
                     D\le D_*=\left\lfloor \sqrt{(e\Delta^2)^e}\right\rfloor .
\]
When \(p>D_*\), the resulting \(d=D(u-b)\) has the required nonzero native character. Since \(Vd=0\), the word \(f\) belongs to \(L_d\).

## Preparing the menu and pricing its leaves

Enumerate padded lists of \(I\) intervals by their endpoints among the \(n+1\) site boundaries, then up to \(e\) fractional positions, denominators through \(D_*\), and numerators between zero and the denominator. Reject inconsistent encodings. The following upper bound includes unused slots and duplicates:
\[
       M=(n+1)^{2I+e}\,D_*(D_*+1)^e.
\]
All data depend only on \(p,\omega,t,e,\Delta\). The rounding argument proves existence and the enumeration visits its answer without solving the mass partition problem for an unknown \(f\). Each integer row entry has absolute value at most \(pD_*\). Construction and integer kernel computation take \(M\operatorname{poly}(n,\log p,\log(2\Delta))\) bit operations with polynomial-size arithmetic per trial. Equivalently the menu size is \((n+1)^{O(e^2)}(2e\Delta)^{O(e^2)}\). A uniform choice of padded trial covers any chosen bounded native word with probability at least \(1/M\).

Thus on the digit box the native condition equals membership in the union of these actual integral kernels. At cap \(B\), if \(\mu(P)\le B\) and \(\Delta=\lfloor\sqrt B\rfloor\), the smallest nonzero original-metric energy found by solving all kernels through the cap is \(\mu(P)\). Empty nonzero sublevels must also be priced. With a bound \(T\) on the cost of one exact residual solve, the total is \(M(T+\operatorname{poly}(n,\log p,\log(2\Delta)))\). A uniform trial followed by that solve has ground probability at least \(1/M\) whenever a minimum is covered and the solves are exact. Matrix construction alone prices only the trial.

For polylogarithmic \(e\) and polynomial \(\Delta\), acquisition is quasipolynomial. If \(p\le D_*\), direct dynamic programming over the \(p\) native residues, the \(n\) digits, integer energies \(0,\ldots,B\), and a nonzero flag costs \(O(np(B+1)(2\Delta+1))\) updates. This handles small primes in the same quasipolynomial regime. At a large prime the residual \(S\)-rank \(n/e-1\) can grow with \(n\). A uniform quasipolynomial price for those residual lattices would be needed for the corresponding full-input optimization bound. [Field-valued native cuts](NATIVE_SYNDROME_SPECTRAL_CUT.md)
