# One dyadic address in the original marked lattice

For every fixed module rank, one projective direction and one conjugate ratio at the unique dyadic place suffice to recover an original shortest word. The decoder is deterministic and polynomial in the original bit size per address at dyadic depth \(O_r(n^2)\). A second implementation using the existing fixed-rank canonical filtration reduces the required ordinary integer modulus to \(O_r(n)\). Both procedures use the original metric and charge every incorrect address. A quasipolynomial bank covering one shortest word would therefore give a quasipolynomial algorithm. Conversely, an original shortest word supplies its own address. The prime-compiler version uses a folded local equation and a fixed-field determinant; the direct construction uses integral saturation at the single ramified place. [Folded local determinants](CLASSICAL_FOLDED_WINDOW_SEARCH_AT_COMPILER_PRECISION.md) · [Opposite-place hyperplanes](LOCAL_HYPERPLANES_AND_HERMITIAN_ISOTROPY_ON_THE_SMALLER_DUAL.md) · [Unary reduction on a known plane](UNARY_SVP_ON_A_KNOWN_FOUR_LANE_PLANE.md)

## The finite input

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), with dyadic \(n\ge4\), \(\pi=1-\zeta_{2n}\), and \(\gamma(\zeta)=\zeta^5\). Its fixed field is \(E=\mathbb Q(i)\). Let \(L\subset K^r\) be the written marked lattice with invariant positive rational Gram, ordinary dimension \(N=rn\), and squared minimum \(\mu\). Smaller degrees have fixed ordinary dimension for fixed \(r\). For an integral power of two \(M=2^c\) the ideals \(MR\) and \(\pi^{nc}R\) coincide. All local coordinates below use the discrete valuation ring \(R_{(\pi)}\); its reduction modulo \(M\) is the finite ring \(R/MR\).

Compute an actual local basis of \(L\). For example, among independent \(r\)-tuples of written ordinary basis columns in a field chart, take one of least dyadic determinant valuation, breaking ties by the written ordering. They generate \(L_{(\pi)}\) since their determinant generates its localized determinant ideal. Denote their global field coordinate maps by \(\lambda_i\). In particular every \(\lambda_i(x)\) for \(x\in L\) is integral at \(\pi\). A marked input can first obtain a field chart by taking independent rational mark orbits. These steps have polynomial bit cost at fixed \(r\).

For a nonzero word \(x\), choose any pivot \(j\) of minimum valuation among the \(\lambda_i(x)\). Its address consists of
\[
   a_i=\lambda_i(x)/\lambda_j(x)\bmod M\quad(1\le i\le r),\qquad
   a_j=1,\qquad t=\gamma(\lambda_j(x))/\lambda_j(x)\bmod M .
\]
All these quotients are locally integral and \(t\) is a unit, since \(\gamma\) fixes the prime. The projective direction is primitive after division by the pivot. The raw coordinates of a shortest word need not be primitive. The lattice tests use the linear congruences obtained by multiplication, so the word is retained even when its raw pivot vanishes modulo \(M\). The degree and original Gram suffice to set the precision.

## Two ordinary LLL calls

Take \(c=\lceil(N+1)/2\rceil+\lceil\log_2(8n)\rceil\). First impose \(\lambda_i(y)-a_i\lambda_j(y)=0\bmod M\) on \(L\), and take the first ordinary \(3/4\)-LLL vector \(y\) in this full-rank sublattice. Suppose a shortest \(x\) supplies the address. Then \(\|y\|\le 2^{(N-1)/2}\sqrt\mu\). If \(x,y\) were independent over \(K\), their marked span \(A=Rx+Ry\) would have finite index in \(V=L\cap(Kx+Ky)\). Since \(V\) is saturated, \(V/MV\) injects into \(L/ML\). Its order is \(M^{2n}\), whereas the image of \(A\) lies in one cyclic local direction of order \(M^n\). Hence \([V:A]\ge M^n\). Ordinary Hermite and Hadamard give
\[
   M^n(\mu/\gamma_{2n})^n\le [V:A]\det V=\det A
        \le(\|x\|\|y\|)^n\le(2^{(N-1)/2}\mu)^n .
\]
Here determinants are ordinary covolumes and \(\gamma_j\le j\) denotes the Hermite constant. For Hadamard take all power-basis rotations of the two words, which have unchanged lengths. The chosen \(M\) contradicts this bound. At \(r=1\) the unique field line is already known.

Normalize \(v=y/\lambda_j(y)\). Reject a zero pivot or a nonintegral local coordinate of \(v\). Compute the full section \(vI=L\cap Kv\), including its induced rational weight \(\alpha\) through \(\|vz\|^2=q_\alpha(z)=\operatorname{Tr}(\alpha z\bar z)/n\). Check \(I_{(\pi)}=R_{(\pi)}\). These conditions hold on a hit: \(Kv=Kx\), all local coordinates of \(v\) are integral, and \(\lambda_j(v)=1\). Localizing the saturated section then gives exactly \(R_{(\pi)}v\). In this normalization \(z=\lambda_j(vz)\), so the original conjugate ratio applies to the new scalar without changing its value.

In \(I\) impose \(\gamma z-tz=0\bmod M\) and compute the first ordinary LLL vector \(z_0\) in its physical metric. For any two members \(u,v'\) of this kernel,
\[
       W=u\gamma v'-v'\gamma u\in M I\gamma I,\qquad
       \operatorname{GM}(\alpha)|N_K W|^{1/n}
                 \le 2\|u\|_\alpha\|v'\|_\alpha .
\]
The ideal condition uses \(I_{(\pi)}=(\gamma I)_{(\pi)}=R_{(\pi)}\). At each embedding apply two-column Hadamard to the columns with entries \(\sqrt\alpha\,u,\sqrt{\gamma\alpha}\,\gamma u\) and the corresponding entries for \(v'\); take the geometric mean and apply arithmetic–geometric mean. If \(W\ne0\), the left side is at least \(Mg\), where \(g=\operatorname{GM}(\alpha)(NI)^{2/n}\). A captured scalar \(z\) of an original minimum minimizes the full section, so \(\|z\|_\alpha^2=\mu_\alpha(I)\le\gamma_n g\). Putting \(u=z,v'=z_0\) would give \(M\le2^{(n+1)/2}\gamma_n\). Therefore \(z/z_0\in E\).

Intersect the original section with \(v z_0 E\) by integer normal form and solve its induced ordinary lattice of rank at most two exactly. This gives an original shortest word on every hit. On any false address, return only an actual original competitor, or discard a failed chart. Taking the least original grade across the bank suffices. To recover all ties one needs a bank covering all winning Gaussian lines, or all of them up to a separately verified symmetry; enumerate the planar ties and reprice directly. An arbitrary single hit guarantees one optimizer.

The modulus uses \(nc=O_r(n^2)\) dyadic uniformizer digits, or \(O_r(n)\) bits per power-basis coefficient. Every congruence is ordinary integer linear algebra modulo \(M\). For a field fraction integral at \(\pi\), a multiplier in its denominator ideal congruent to one modulo \(M\) is obtained by HNF, giving an integral residue representative. The local and section charts, induced Grams and their ideals have polynomial bit length by the ordinary minor bounds. There are only two successive reductions and a planar solve, so no iterative height estimate is required.

## Linear numerical modulus via canonical filtration

Choose instead the least power of two \(M>\max(r,2)n\). The following decoder has bounded-error expected quasipolynomial bit cost per trial in the fixed-rank quantum filtration model. Write \(s\) for the first squared canonical slope of \(L\); Hermite on the first marked term gives \(\mu\le Ns\). Compute the marked canonical prefix of the first projective kernel through squared slope \(Ns\). Every member of this kernel through that grade belongs to its prefix, by the first slope of the quotient.

If the prefix has field rank \(u\ge2\), let \(V\) be its saturation in \(L\). Reduction modulo \(M\) as above shows that its index in \(V\) is at least \(M^{n(u-1)}\). The squared determinant scale of \(V\) is at least \(s\). The prefix scale is therefore at least \(M^{2(u-1)/u}s\ge Ms>Ns\), contrary to its last slope. An empty prefix gives no hit; for a line use the same normalization and checks as above. [Canonical filtration computation](HN_DECODING_INDEX.md) · [Canonical prefixes and affine sections](LOCAL_HYPERPLANES_AND_HERMITIAN_ISOTROPY_ON_THE_SMALLER_DUAL.md#quasipolynomial-construction-at-the-sharper-scale)

For the conjugate relation use the genuine rank-two marked lattice
\[
 \Omega=\{(u,w)\in I\oplus\gamma I:w-tu=0\bmod M\}
\]
with the direct-sum weights \(\alpha,\gamma\alpha\). Its local equation is onto \(R/MR\). The index \(M^n\) gives squared determinant scale \(Mg\), since each summand has scale \(g\). A hit supplies \((z,\gamma z)\) of squared norm \(2\mu_\alpha(I)\le2ng\). The canonical prefix of \(\Omega\) through \(2ng\) is proper because its full scale is larger. A nonzero prefix is one \(K\)-line. Intersect it with \(\{(z,\gamma z):z\in I\}\) by rational linear algebra and normal forms. A vertical line gives only zero; on any other line the equation is \(\gamma z=cz\) for a known field scalar. Its solutions have dimension at most one over \(E\). The final exact planar readout and rejection costs are as before. Only the lifted pair module needs the rank-two canonical algorithm. The congruence on a single scalar by itself need not preserve the full mark. The fixed-rank canonical calls and their usual error amplification retain the stated quasipolynomial cost for a quasipolynomial bank.

## One augmented module and a nonprimitive example

The same address permits a single lifted calculation. Use the local basis of \(L\) and its \(\gamma\)-image as the basis of \(\gamma L\). The point \((a_1,\ldots,a_r,t\gamma a_1,\ldots,t\gamma a_r)\bmod M\) supplies one primitive projective direction on \(L\oplus\gamma L\), since \(\gamma\) acts on the fixed dyadic quotient. The point is computed from the stated inputs and contains the reduction of \((x,\gamma x)\) even for a nonunit pivot. Equip the second summand with the conjugate transported metric, making its squared minimum and first slope the same as for \(L\).

The first slope of this orthogonal sum is \(s_1(L)\): project a marked sublattice to one summand and use the covolume of its intersection with the other; orthogonal projection can only decrease the quotient volume. The smaller of the two first slopes therefore bounds every squared scale below, and a first summand attains it. At \(M>2rn\) the marked prefix of the projective kernel through \(2rn s_1(L)\) has rank at most one by the same saturation argument. It contains the captured pair of squared norm \(2\mu\). Intersect its field line with the rational graph \(\{(z,\gamma z):z\in L\}\). For a line generated by \((v,w)\), nonzero solutions satisfy \(\gamma(c)\gamma v=cw\); if either vector is zero or \(\gamma v,w\) are not proportional there is no nonzero solution. Otherwise a single Gaussian equation specifies all solutions. Exact planar minimization completes the trial. The classical version uses the same lifted lattice and its first ordinary LLL vector: \(M>2^{(2N-1)/2}\,2\gamma_{2n}\) suffices by the rank-\(2n\) Hermite argument, as the pair costs \(2\mu\) and the ambient direct sum has minimum \(\mu\).

For an exact small check take \(n=8\), \(L=R^2\) and
\[
     q(x,y)=q_0(x/\pi)+3q_0\big(y-(1+\zeta)x\big).
\]
The sixteen first words are the rotations of \((\pi,1-\zeta^2)\) at grade one. Indeed \(\pi^{-1}=(1+\zeta+\cdots+\zeta^7)/2\), so the nonintegral coset in \(\pi^{-1}R/R\) is half-odd in all eight coefficients and has grade at least two. Take the field coordinate chart \((x,y)\), the first pivot, \(a_2=1+\zeta\), \(t=1+\zeta+\cdots+\zeta^4\), and the classical \(M=32768\). The raw pivot \(\pi\) is not a unit. In an independent PARI replay, exact Gram LLL in dimension sixteen yielded a grade-one vector on \(y=(1+\zeta)x\), and the scalar LLL yielded \(x=\pi\). One can form the first basis as \((u,(1+\zeta)u+Mv)\) and the second via the integer kernel of \(\gamma z-tz-Mv=0\); multiplying the physical Gram by four makes it integral. This single address prices one Gaussian line, while the verified rotations recover the entire shell here.

## Why local data alone cannot select the address

This last statement concerns selectors given the localized ideal and the canonical metric, without information about its global embedding as an integral module. Start with any canonical unitary unary ideal \(I\bar I=R\), even one with linear normalized minimum. Its localization at \(\pi\) is the unit ideal. Use the fixed ambient coordinate there. For \(a\in1+4R\), the phase \(d=a/\bar a\) generates an isometry \(I\to dI\) and preserves the local lattice. Every winning address is multiplied by \(\gamma d/d\bmod M\). These local shifts form a group: every residue in \(1+4R\bmod M\) has a multiplicative inverse there and admits a global representative of the same form. [Canonical unitary classes with large minima](CONTINUOUS_TENSOR_SECTORS_ON_UNITARY_IDEALS.md)

For \(n\ge8\) and \(M=2^c\ge4\), the shift group has at least \((M/4)^{n/2-\log_2 n}\) elements. Indeed vary \(a=1+2^j h\) at each level \(2\le j<c\). The new bit of \(\gamma d/d\) is \((\gamma-1)(1-\mathrm{bar})h\bmod2\), with all previous bits fixed. In the power basis modulo two the image of \(1-\mathrm{bar}\) has the \(n/2-1\) independent pair sums at positions \(v,-v\bmod n\), excluding \(v=0,n/2\). Multiplication of indices by five permutes these pairs in exactly \(\log_2 n-1\) cycles, one per possible two-adic order of \(v\), because \(5\) and \(-1\) generate the units modulo each dyadic conductor. The displayed rank follows. The images at successive levels multiply, proving the count.

A first shell has at most \(3^n\) words by reduction modulo \(3I\). From the translates of its address set one can greedily take at least the shift-group order divided by \(3^{2n}\) pairwise disjoint sets. At the linear numerical modulus above this is \(n^{\Omega(n)}\). The twists can be written with polynomially many bits: lift the coefficient residues of \(a\bmod M\) to bounded integers. The original lattices can even be globally isometric. The lower bound distinguishes a local-only rule from one which reads the entire original lattice or changes the local gauge using that global data. Obtaining a globally informed list that hits one original minimum on every input remains open.
