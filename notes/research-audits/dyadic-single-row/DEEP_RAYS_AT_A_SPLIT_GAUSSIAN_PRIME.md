# Deep rays at a split Gaussian prime

Let \(L\) be an integral positive unimodular lattice in the ordinary cubic or even unimodular genus, of dimension \(8\mid D\). An integral isometry \(i\) with \(i^2=-1\) gives the Gaussian action of \(O=\mathbb Z[i]\). Put \(\lambda=2+i\), and write \(q(x)=\langle x,x\rangle\). Given \(k\ge1\), prescribe any \(v\in L/\lambda^{k+1}L\) nonzero modulo \(\lambda\). Its oriented ray is
\[
       \mathcal A_v=\{x\in L : x\equiv a v\pmod{\lambda^{k+1}L}
                           \text{ for some }a\in O,\ a\equiv1\pmod\lambda\}.
\]
There are \(5^k\) distinct addresses here. The scalars are those of the *local Gaussian base*, \(O/\lambda^{k+1}\cong\mathbb Z/5^{k+1}\), even when the cyclotomic residue field at the selected place is much larger.

Let \(w=D/2\). If \(v_2(G)\ge1+\lceil\log_2(3w/2-2)\rceil\), the raw number of original words at grade \(5^k G\) on \(\mathcal A_v\) is odd exactly when the integer obtained from \(G\) by removing all factors of two and five is a square. The calculation has polynomial bit cost in the input, \(k\) and \(\log G\). The proof is an exact grade-dividing bijection. It uses the full first-place comparison on a new unimodular lattice. [Gaussian prime of norm five](PRESCRIBED_SHELLS_AT_A_GAUSSIAN_PRIME_OF_NORM_FIVE.md) · [Rational-prime isotropic ray construction](OCCUPIED_PROJECTIVE_RAYS_AT_POWERS_OF_THREE.md)

## Constructing and reversing the map

Use the Gaussian Hermitian form
\[
 H(x,y)=\langle x,y\rangle+i\langle x,iy\rangle .
\]
It is linear in its first variable and \(H(x,x)=q(x)\). The Hermitian dual is the original lattice by ordinary unimodularity and stability under \(i\). Lift the input to \(L\). By the Gaussian Euclidean algorithm find a scalar congruent to one modulo \(\lambda^{k+1}\) and zero modulo \(\bar\lambda^k\), then multiply the lift by it to get \(v_0\). This leaves the given address unchanged and makes \(v_0\in\bar\lambda^kL\), so \(5^k\mid q(v_0)\). Define
\[
 M=\{z\in L:H(v_0,z)\in\lambda^kO\},\qquad
 T=M+O d,\qquad d=v_0/\lambda^k .
\]
The functional defining \(M\) surjects locally because \(v_0\) is primitive in the \(\lambda\)-factor and unimodularity pairs that factor perfectly with the reciprocal factor. Equivalently, if all values were in \(\lambda O\), Hermitian self-duality would give \(v_0/\lambda\in L\). Thus \([L:M]=5^k\). Pairings of \(d\) with \(M\) and \(q(d)=q(v_0)/5^k\) are integral. The annihilator of \(d\bmod M\) in \(O\) is \(\lambda^k O\), since \(v_0\in M\) and \(v_0\) is a unit vector at the selected factor in the sense of primitivity. Consequently \([T:M]=5^k\) and \(T\) is integral unimodular. It agrees with \(L\) away from five. At five it has the same ordinary unimodular genus by rank and determinant square class. Also \(d\notin\lambda T\), since expressing \(d/\lambda\) in \(T\) would give a denominator of order \(k+1\) on the primitive line.

For every positive integer \(G\), multiplication by \(\lambda^k\) gives the bijection
\[
 \{y\in d+\lambda T:q(y)=G\}
      \ \longleftrightarrow\
 \{x\in\mathcal A_v:q(x)=5^kG\}.                                   \tag{1}
\]
Indeed \(\lambda^kT\subset L\) and \(\lambda^{k+1}T=\lambda^{k+1}M+\lambda O v_0\). Conversely, express an original ray word as \(x=a v_0+\lambda^{k+1}z\) with \(a\equiv1\bmod\lambda\), \(z\in L\). Modulo \(\lambda^k\), its norm is \(a\bar\lambda^{k+1}H(v_0,z)\), since \(5^k\mid q(v_0)\). Both scalar factors are units there. The original grade is divisible by \(5^k\), so \(z\in M\). Thus \(x/\lambda^k=a d+\lambda z\in d+\lambda T\). The divisibility of the physical norm supplies exactly the missing constraint at the reciprocal factor. The new address is nonzero, so the stated bit follows from the first-place theorem.

The construction uses the supplied ordinary basis, Gram, isometry and residue lift. Powers of a Gaussian scalar have \(O(k)\) bits; division by \(\lambda^k\) is multiplication by \(\bar\lambda^k/5^k\). The one congruence on \(H\) and adjoining \(d,id\) are integer linear systems and HNF after denominator clearing. The residues of Gaussian scalars can be computed by Gaussian division or by lifting the simple root of \(X^2+1\bmod5\). All intermediate bases have polynomial bit length. No prime-ideal generator or enumeration of the \(5^k\) scalars is needed. If a supplied oriented ray contains an original shortest word and \(5^k\) divides its grade, the same norm argument gives \(\mu(T)=\mu(L)/5^k\). A shortest word of \(T\) then scales to an original shortest word. The occupied grades in (1) do not identify such a ray for an arbitrary minimum.

## A primitive second digit at unchanged grade

Fix any dyadic \(n=4e\ge8\), \(R=\mathbb Z[\zeta_{2n}]\), \(\eta=\zeta_{2n}^e\), and \(S=\sum_{j=0}^{e-1}\zeta_{2n}^j\). Now \(i=\eta^2\). On the cubic canonical ideal compare the two oriented rays modulo \(\lambda^2\) through
\[
                W=(1+\eta)S,\qquad W'=(1+6\eta)S .
\]
Their first-place residues agree. They are locally marked-isometric as affine ray systems: \(1+\eta\) is a unit at five. Choose \(b\equiv(1+6\eta)/(1+\eta)\bmod\lambda^2\) and \(b\equiv1\bmod\bar\lambda^2\) by CRT, then \(s=b/\bar b\) gives the needed isometry at five and identity works elsewhere. A small explicit choice, up to an irrelevant common rational factor, is
\[
 b=2-5\bar\lambda(1+\eta-\eta^2+\eta^3).
\]
Indeed \(2\eta/(1+\eta)=1+\eta-\eta^2+\eta^3\), the value of \(b\) at the reciprocal site is \(2\bmod\bar\lambda^2\), and \(-\bar\lambda\equiv1\bmod\lambda\). In either construction \(s\equiv1\bmod5\). Using the identical physical target \(W\) on \(R\) and \(s^{-1}R\) gives globally marked-isometric canonical inputs with **every** named full mod-five theta series identical.

Write \(A_r(t)=\sum_{z\in O,\ z\equiv r\ (\lambda^2)}t^{|z|^2}\), and identify \(O/\lambda^2\) with \(\mathbb Z/25\) by \(i\mapsto18\). The scalar residues \(1+5j\), \(0\le j<5\), form a set \(P\). For each scalar in \(P\) the theta series is an \(e\)-th power of the corresponding two-coordinate Gaussian theta series: the \(e\) quartic packets are orthogonal. Hence its parity is the lower series evaluated at \(t^e\). At original grade \(e2^t\), \(t\ge1\), the lower two Gaussian words satisfy \(|z_1|^2+|z_2|^2=2^t\). Both are nonzero modulo \(\lambda\). If the sum of four ordinary squares is divisible by eight, all four coordinates are even, by their residues modulo four and eight. Repeated division reduces to total two or four. At total two, both Gaussian coordinates are units. At total four, both are \(1+i\) times units, since a single norm-four coordinate would leave a zero coordinate. Thus the two Gaussian values lie in one common orbit of the four units, after the common dyadic scale.

The four units map bijectively onto \(\mathbb F_5^\times\). Of their four residues modulo \(\lambda^2\), exactly one orientation of the scaled value lies in \(P\). For \(W\) both coordinates then have the same specified orientation and the raw parity is one. For \(W'\) their prescribed ratio is \(6\bmod25\), of order five, so none of the possibilities with unit ratio contributes. The parity is zero. This holds at every \(e2^t\) including \(2n\), of arbitrarily high dyadic valuation. Summing all five scalar lifts is already part of the comparison.

In particular, take \(n=8\). The difference of the two projective series is an integral weight-four cusp form of trivial character on \(\Gamma_0(100)\). The doubled lattice \(\lambda^2R\) has level dividing 100, each address is isotropic in its discriminant form, and the full unit group modulo 25 is the product of \(P\) with the four Gaussian units. Thus diamonds permute the scalar components up to actual isometries. Matching all local affine genera gives equality of constants at each cusp by the finite Weil representation. One \(U_2\) lowers to level 50 and its coefficients at every sufficiently large power of two remain odd. This explicitly exhibits an ordinary mod-two contribution on the arising level-50 cusp space. Its persistence rules out a universal unchanged-grade genus comparison for these named second-digit rays. It does not exclude an algorithm using the full original ideal.

## Empty children of every first-place point

Actual emptiness through the common grade \(2n\) can also be forced on the cubic source. Write \(m=n/2\) for the number of Gaussian coordinates. For \(m\ge8\) consider the ray through \((1,5,\ldots,5)\bmod\lambda^2\). Its last \(m-1\) coordinates are fixed by every scalar in \(P\). Each has least norm five: the target is divisible by \(\lambda\) and nonzero modulo \(\lambda^2\), and \(-\lambda\equiv5\bmod\lambda^2\). Thus the exact least grade of this ray is \(1+5(m-1)>2n\).

For \(m\ge32\), **every** nonzero full first-place point has such an empty child. For the five second-place lifts \(1+5j\) of 1, in order \(j=0,1,2,3,4\), the least Gaussian norms are \((1,2,4,5,9)\). This finite table follows by checking \(x+18y\bmod25\) for all \(x^2+y^2\le9\). Gaussian units transport it to any other nonzero first-place coordinate. A common scalar from \(P\) acts on the list indices by cyclic shift. Lift all zero coordinates to 5. Group the \(w\) nonzero coordinates in fives, using all five indices in each group, at a cost of 21 for every scalar. For \(r=w\bmod5\) remaining coordinates take index sets \(\varnothing,\{0\},\{2,4\},\{1,3,4\},\{1,2,3,4\}\) respectively. Their five cyclic shifts all cost at least \(0,1,5,8,12\) respectively. The resulting ray has least grade at least
\[
  4m+(m-w)+\lfloor w/5\rfloor-4>4m=2n .
\]
For \(w\ge25\) the floor term exceeds four, and for \(w<25\) the zero-coordinate contribution exceeds four. This construction takes linear time in the number of coordinates and applies to dense first-place points as well.

## Finite checks in degree eight

For \(L=O^4\), \(v=(1,1,0,0)\), \(G=8\), direct original-coordinate counts on the full oriented rays at \((k,5^kG)=(1,40),(2,200),(3,1000)\) give **17 in all three cases**. To independently check the preimages put \(\rho=(\bar\lambda/\lambda)^k\). A Gaussian unitary change of the first two coordinates scales their sum by \(\rho\) and leaves their difference unchanged. The image of \(O^4\) is the constructed neighbor, as follows from the two local conditions at five and \(\rho\equiv1\bmod2\). Pulling back the address requires both first coordinates to equal \(\bar\lambda^{-k}\bmod\lambda\) and the last two to be zero there. Enumerating this ordinary grade-eight shell also yields 17 each time.

For the second-digit counterpair, independent Gaussian polynomial convolution on the two quartic coordinates gave the pairs \((1,0)\) at global grades \(4,8,16,32,64,128,256,512,1024,2048\), after the indicated Frobenius reduction. The replay enumerates each Gaussian integer in the disk by its real and imaginary parts and convolves squared norms only among the requested residues.
