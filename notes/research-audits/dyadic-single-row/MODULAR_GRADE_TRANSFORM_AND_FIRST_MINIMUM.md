# Exact Fourier coefficients of a modular physical grade

Alexander Kolpakov

Let \(Q=2^k\ge2\) and \(Q\mathbb Z^D\subseteq L\subseteq\mathbb Z^D\). For a label \(x\in C=L/Q\mathbb Z^D\) let \(F(x)\) be the squared Euclidean length of its centered coefficient representative. Given a grade \(a\bmod 2Q\) and an additive character \(\chi\) of \(C\), the unnormalized Fourier coefficient
\[
                       \sum_{x\in C:F(x)=a\bmod 2Q}\chi(x)
\]
is computable at polynomial bit cost. Its exact representation uses \(O(\log Q)\) rational multiples of roots of unity and admits polynomial-bit zero and equality tests. All grades including zero are permitted, and the contribution of the zero label can be removed explicitly. The result supplies the full modular grade class at binary precision. Two unary native graphs below have the same modular grade at every free input but different physical minima. [Untwisted local fiber counts](JOINT_MODULAR_FIBER_COUNTS.md) · [Full-group physical score and first-shell readout](FULL_GROUP_FINITE_DIFFERENCE_MINIMUM.md)

## Pull back to a quadratic form

Write \(2^K=2Q\) and \(e_b(z)=\exp(2\pi i z/b)\). Let \(T\) have \(m\) integral columns generating \(C\bmod Q\); a lattice basis or Smith generators suffice. The map \(\Psi:z\mapsto Tz\bmod Q\) from \((\mathbb Z/2^K)^m\) is onto, with kernel size \(2^{Km}/|C|\) computable by Smith form. The character is specified by its values as root exponents on generators; compute \(\ell\) with \(\chi(\Psi(z))=e_{2^K}(\ell^{\mathsf T}z)\). Changing a physical coordinate by a multiple of \(Q\) leaves its square unchanged modulo \(2Q\). Thus with \(A=T^{\mathsf T}T\), the requested coefficient is
\[
 \frac{1}{|\ker\Psi|\,2^K}\sum_{t\bmod2^K} e_{2^K}(-at)
       \sum_{z\bmod2^K}e_{2^K}(t z^{\mathsf T}Az+\ell^{\mathsf T}z).       \tag{1}
\]
Cai, Chen, Lipton and Lu give polynomial-bit evaluation for each fixed multiplier in the inner quadratic sum. Here the remaining sum over all multipliers is evaluated at polynomial bit cost as well. [On Tractable Exponential Sums](https://arxiv.org/abs/1005.2632)

This last calculation works for any integral symmetric \(A\). Make a single invertible change of variables modulo \(2^K\) to an orthogonal sum of blocks \(2^eB\) of dimension one or two, plus zero coordinates. At the smallest valuation \(e<K\) among remaining entries, pivot on a diagonal attaining it if possible. Otherwise the ends of an off-diagonal entry attaining it give a \(2\)-by-\(2\) block whose divided diagonals are even and divided off-diagonal is odd. In both cases \(B\) is invertible modulo \(2^{K-e}\). Every cross column is divisible by \(2^e\), so an integral shear clears it by solving with \(B\) modulo \(2^{K-e}\). Repeat and carry along the transformed covector \(\ell\). All operations have polynomial bit cost.

## Local Gauss sums

The \(t=0\) term before division is \(2^{Km}\) if \(\ell=0\), zero otherwise. For \(t=2^s u\ne0\), \(u\) is odd modulo \(2^l,\ l=K-s\). On a block \(2^eB\) of dimension \(d\), write \(\ell_b\) for the local covector and \(l_b=l-e\). Zero coordinates or \(l_b\le0\) contribute \(2^{Kd}\) if \(\ell_b=0\bmod2^K\), and zero otherwise. For \(l_b>0\), orthogonality under translations by \(2^{l_b}\) requires \(2^{s+e}\mid\ell_b\) and supplies a factor \(2^{(s+e)d}\). Set \(c=\ell_b/2^{s+e}\bmod2^{l_b}\).

At \(l_b=1\) the reduced sum is \(2^d\) if \(c=\operatorname{diag}(B)\bmod2\), zero otherwise, because a binary quadratic form evaluates by its diagonal. At \(l_b\ge2\), translation by \(2^{l_b-1}\) times a coordinate vector forces \(c\) even. Otherwise the sum vanishes. For even \(c\), solve \(Bv=c/2\bmod2^{l_b}\), set \(b_b=(c/2)^{\mathsf T}v\bmod2^{l_b}\), and complete the square. Either lift of \(c/2\bmod2^{l_b-1}\) gives the same \(b_b\). The reduced sum is
\[
  e_{2^{l_b}}(-b_b/u)\,G_{l_b}(uB),\qquad
  G_j(uB)=\sum_{x\bmod2^j}e_{2^j}(u x^{\mathsf T}Bx).
\]
For \(j=2,3\) evaluate at most \(8^2\) terms directly. For \(j\ge4\), translation by \(2^{j-2}\) times a coordinate vector cancels the terms where that coordinate of \(Bx\) is odd. Nonsingularity leaves only even \(x\), giving \(G_j(uB)=2^dG_{j-2}(uB)\). The amplitude therefore depends only on \(u\bmod 2^{\min(l,3)}\). Multiply the block amplitudes in the fixed-degree ring \(\mathbb Z[e_8(1)]\), requiring \(O(Km)\)-bit coefficients. Their remaining inverse phases combine to \(e_{2^l}(-b/u)\), where \(b=\sum_{l_b\ge2}2^e b_b\bmod2^l\).

## At most eight surviving residues in each long sum

For each of the at most four odd classes \(u=r\bmod 2^{\min(3,l)}\), it remains to sum \(e_{2^l}(-au-b/u)\). Put \(v=\min(v_2(a),v_2(b),l)\), with infinite valuation for zero. At \(v=l\) all phases are one. Otherwise set \(h=l-v,\ A'=a/2^v,\ B'=b/2^v\). The reduced phases are \(e_{2^h}(-A'u-B'/u)\). For \(h\le5\) enumerate the at most 32 residues modulo \(2^h\); each compatible residue has \(2^{l-\max(h,\min(3,l))}\) original lifts in the fixed class.

For \(h\ge6\) reduction contributes a factor \(2^v\). Write \(j=\lceil h/2\rceil,\ u=u_0+2^jz\). The inverse modulo \(2^h\) is exactly \(u_0^{-1}-2^j z u_0^{-2}\). Summing in \(z\) leaves only
\[
                   A'u_0^2=B'\pmod{2^{h-j}},\qquad u_0=r\bmod8 .
\]
At least one of \(A',B'\) is odd, so opposite parities give no solution. When both are odd there are at most four roots modulo \(2^{h-j}\), obtained by successive bit lifting and retaining only roots at each stage. They have at most eight lifts in total modulo \(2^j\). Each surviving \(u_0\) contributes \(2^{h-j}e_{2^h}(-A'u_0-B'/u_0)\) before the factor \(2^v\). Inversions and root tests have polynomial bit cost.

Formula (1) now has \(O(K)\) terms, each a rational multiple of a power of \(e_{2^K}(1)\). At scales \(l<3\), the directly computed local amplitudes use only roots of order dividing \(2^l\). Collecting coefficients costs polynomially many bits. Reduce exponents using \(Z^{2^{K-1}}=-1\), merge equal exponents, and drop zeros. The remaining monomials have distinct exponents below \(2^{K-1}\), so they are rationally independent by the cyclotomic polynomial. This gives exact zero and equality tests without materializing a table of length \(Q\).

## Identical residue functions and different first grades

Let the physical ring be \(R=\mathbb Z[X]/(X^n+1)\) with dyadic \(n\ge2\). Write \(J\) for its signed shift and \(U=I+(Q/2)J^{n/2}\), with \(Q\ge8\). Since \(J^{n/2}\) is skew orthogonal, \(U^{\mathsf T}U=I+(Q/2)^2I=I\bmod 2Q\). For any negacyclic multiplier \(H\), compare \(H\) and \(HU\bmod Q\). Under the free-input identification \(x\mapsto (x,Hx)\), their scalar grade functions agree modulo \(2Q\) pointwise, including after coefficient centering. Consequently every coefficient in (1) agrees for corresponding input characters. An ambient character \((a,b)\) restricts to \(a+H^{\mathsf T}b\); its input character must be identified using the given multiplier.

The graphs themselves agree modulo every proper dyadic divisor of \(Q\). At the top modulus the two within-arm Hermitian tables on any input pair \(x,z\) also agree: the input product is \(\bar xz\), and the output product modulo \(Q\) is \(\bar H H\bar xz\) for both graphs by \(\bar U U=1\bmod Q\). This gives all signed correlation lags and all pure-arm pairings at every level. Mixed input/output products can see the change.

* With \(H=I\), the first grade is 2. For \(HU=U\), any input outside \(2R\) forces some \(y_i-x_i=Q/2\bmod Q\), and that pair of coordinates has squared cost at least \(Q^2/8\). For \(x=2z\), necessarily \(y=2w\) with \(w=z\bmod Q/2\), and conversely. Thus the second graph has first grade 8. At \(n=2,Q=16\) this is the Gaussian pair \(1\) and \(1+8i\). For every integral lane combination \(a x+b y\), the physical squared grade modulo \(2Q\) and the entire autocorrelation modulo \(Q\) still agree, since \((aI+bU)^{\mathsf T}(aI+bU)=((a+b)^2+b^2Q^2/4)I\). Thus sum and difference energies are included. The mixed ring product \(\bar x y\) already distinguishes the pair at \(x=1\).
* For \(Q\ge32\) and the prescribed common prefix \(I+2J\bmod4\), take \(H=I+2J\). Its first grade at every modulus at least 16 is 6. A coordinate unit attains 6; through this cost, \(|y_i-(Hx)_i|\le\sqrt6\sqrt6=6\), so the output equals the integral \(Hx\). The grade is \(6\|x\|^2+4\langle x,Jx\rangle>2\|x\|^2\) for nonzero \(x\) because \(J\) has no eigenvalue \(-1\). A squared input length of 2 gives \(\langle x,Jx\rangle\ge-1\) by the same strict inequality and integrality. These bounds rule out a cheaper word. For the multiplier \(HU\), an odd input forces some \(y_i-(Hx)_i=Q/2\bmod Q\), since \(HJ^{n/2}\) is invertible modulo 2. This costs at least \(Q^2/24>24\). Even inputs give exactly twice the graph at \(Q/2\) with multiplier \(H\); hence the new first grade is 24.

## Alias count within one graph

For \(H=I\bmod2\), the normalized physical grade on free inputs is \(x^{\mathsf T}D_0x\bmod Q\), where \(D_0=(I+H^{\mathsf T}H)/2\) is integral. Put \(j=\lceil k/2\rceil,\ m_0=2^{k-j}\). The inputs \(x_0+2^jz,\ z\bmod m_0\), share the low \(j\) input bits. Since \(2^{2j}=0\bmod Q\), their normalized grades agree with that of \(x_0\bmod Q\) exactly when \(2(D_0x_0)^{\mathsf T}z=0\bmod m_0\). At least \(m_0^{n-1}\) labels pass. More generally, \(t\) integer-polynomial readings modulo \(Q\) leave at least \(m_0^{n-t}\) such labels agreeing with \(x_0\), by simultaneous linearization using the first derivatives. Count the grade among the \(t\) readings if it too is imposed. The same estimate holds on a fixed adaptive transcript because identical answers induce the same subsequent readings. Smith form computes the exact common kernel size. Their modular grades and readings can be compared without computing their remaining ordinary physical energies.
