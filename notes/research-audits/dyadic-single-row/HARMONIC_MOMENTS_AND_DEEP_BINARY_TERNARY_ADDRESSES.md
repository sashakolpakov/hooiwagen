# Harmonic moments and binary refinements of a ternary address

Alexander Kolpakov

Let \(L\) be a positive integral unimodular lattice, \(4\mid D=\operatorname{rank}_{\mathbb Z}L\), \(D\ge4\), \(w=D/2\), and \(q(x)=\langle x,x\rangle\). Fix any affine ternary system, with inverse image \(C\) in \(L\). Impose independently an affine system \(A\) modulo \(2^a\) in the same integral coordinates, \(a\ge1\). Write \(c_{A,C}(g)\) for the ordinary number of solutions of grade \(g>0\), and \(c_C(g)\) for the count with just the ternary conditions. Set
\[
  k=2a+2,\quad K=k-1+\lceil\log_2(3w+1)\rceil,\qquad
  l_a=
  \begin{cases}1&a=1,\\2&a=2,\\2^{a-2}+1&a\ge3.\end{cases}
\]
For \(h\ge1\),
\[
 v_2(g)\ge h l_a K
 \quad\Longrightarrow\quad
 c_{A,C}(g)\equiv {\bf1}_{\{0\in A\}}\,c_C(g)\pmod{2^h}.                 \tag{1}
\]
There is no restriction on the odd part of \(g\) or the number of rows. For the standard genus with \(8\mid D\) the known ternary comparator computes \(c_C(2^s m)\bmod2^h\) in time polynomial in \(D,h,m,\log(2+s)\) and the input bits (\(m\) odd, of numerical cost). For a nonzero full binary point (1) gives zero directly. Testing \(0\in A\) and the threshold requires polynomial input-bit time; comparisons with \(2^{a-2}\) can use binary lengths. For fixed \(a,h\) the first eligible pure power is polynomial in \(D\). For a normalized orbit count with free stabilizer order \(t\), use raw precision \(h+v_2(t)\) and divide, inverting the odd part of \(t\) modulo \(2^h\). [Ternary comparator and local cubic prices](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md)

## Signed harmonic moments at the actual ternary address

For a homogeneous rational harmonic polynomial \(P\) of positive degree \(d\), 2-integral on \(C\), the series \(\theta_{C,P}=\sum_{x\in C} P(x)z^{q(x)}\) is a cusp form of weight \(w+d\). Indeed, for \(C=c+M\), \(3L\subseteq M\), use the doubled Gram on \(M\). Its discriminant form has level dividing 36 and square determinant, and \(c\) gives an isotropic discriminant class killed by three. The spherical theta transformation uses the same finite Weil representation at weight \(w+d\). Every discriminant component has zero constant because \(P(0)=0\), so every scalar cusp constant vanishes. On \(\Gamma_0(36)\) the lower-right unit acts on \(c\) by \(+1\) or \(-1\) modulo three. Its scalar character is therefore trivial when \(d\) is even and \(\chi_{-3}\) when \(d\) is odd. The latter sign follows from negating the actual word. [Klöcker, Theorem 3.19, vector-valued spherical theta](https://publications.rwth-aachen.de/record/60733/files/Kloecker_Ingo.pdf#page=81) · [Scheithauer, Proposition 4.5, scalar action on the component](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14)

One \(U=U_2\) lowers 36 to 18, preserving the character since it has conductor dividing three. For odd \(d\), multiply a level-18 form by the theta of the hexagonal lattice of Gram \(\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\). This weight-one, level-three, character-\(\chi_{-3}\) series is \(1\bmod2\) because each nonzero shell is paired by sign. The product is an even-weight trivial-character cusp form with the original reduced expansion. Thus if \(W=w+d+(d\bmod2)\) and \(K_W=\lceil\log_2(3W-6)\rceil\), then \(U^{K_W}\) kills the reduced level-18 form. Division by two is performed **in the original character space** with its integral-at-infinity coefficients. Iteration gives
\[
 2^h\mid [z^g]\theta_{C,P}\qquad(v_2(g)\ge1+hK_W).
\]
All resulting weights \(W\) are at least four, even when \(D=4\). The assertion is over \(\mathbb Z_{(2)}\); odd denominators are units. Even-denominator insertions require the corresponding extra precision unless the polynomial is already 2-integral on that coset. For a linear integral reading, dividing by \(2^e\) on a **ternary-only** coset requires \(2^e\mid \ell(L)\), since its differences contain \(3L\). For \(\ell(x)\equiv r\bmod3\) on \(C\), the signed sum of \((\ell(x)-r)/3\) is \(-r\,c_C(g)/3\bmod2^h\) at the same cutoff. [Level-18 cusp contraction and level lowering](LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md)

## Why each nonzero binary point eventually disappears at every precision

First take one full binary point different from zero. In integral coordinates \(x_i\), the digit at position \(j\) has parity \(\binom{x_i}{2^j}\) by the binary binomial identity, valid for negative coordinates as well by the formal expansion of \((1+z)^{x_i}\). Choose this polynomial or one minus it to test the requested bit. Their product \(P_0\) over the \(aD\) digits is integer-valued and has the desired indicator modulo two. As the point is nonzero, \(P_0(0)=0\) exactly. Then \(P=P_0^{\,2^h}\) is its indicator modulo \(2^h\) at *every* integral input, by the exponent of the odd units modulo \(2^h\) and divisibility of high even powers. Its degree \(d_*=2^h D(2^a-1)\) and the 2-valuation \(b\) of a common coefficient denominator satisfy \(b\le d_*\), since \(v_2((2^j)!)\le2^j\). This deliberately expensive polynomial is used only to prove eventual annihilation.

Here is an explicit denominator verification. For a homogeneous component \(P_d\) of degree \(1\le d\le d_*\), let \(\Delta\) be the Laplacian with inverse Gram (integral by unimodularity). Its homogeneous harmonic projection is
\[
 H_d=P_d+\sum_{j=1}^{\lfloor d/2\rfloor}
 \frac{(-1)^j q^j\Delta^jP_d}{4^j j!\,(D/2+d-2)_{\underline j}} .
\]
This follows by differentiating each \(q^j\Delta^jP_d\), whose preceding-order coefficient is \(2j(D+2d-2j-2)\). For \(A=D/2+d-2\), \(v_2(A_{\underline j})\le j+\lceil\log_2(A+1)\rceil\) by counting multiples of successive powers of two. The denominators of \(H_d\) and of every unscaled correction are therefore cleared at two by \(2^{b_*}\), where \(b_*=b+2d_*+\lceil\log_2(D+2d_*+1)\rceil\). For \(s=v_2(g)\ge h+b_*\) each \(q^j\)-correction in a shell sum vanishes modulo \(2^h\). For \(s\ge1+(h+b_*)\lceil\log_2(3(w+d_*+1))\rceil\), the preceding harmonic result applied to \(2^{b_*}H_d\) also kills each \(H_d\) sum modulo \(2^h\). There is no degree-zero component. This proves simultaneous eventual divisibility at **all** indices divisible by \(2^s\), for every fixed \(h\). The same applies to every scalar unit translate of the mixed coset since its binary point is still nonzero.

## Uniform contraction with no character denominators

Consider the mixed theta series for this one binary point and \(C\). Its corresponding difference lattice contains \(mL\), \(m=3\cdot2^a\). The doubled Gram has level dividing \(N=4m^2=9\cdot2^k\) and square determinant. The distinguished discriminant class is isotropic and killed by \(m\). Thus the series has weight \(w\) on the subgroup of \(\Gamma_0(N)\) with lower-right unit \(\pm1\bmod m\). Its diamond translates are genuine theta series for unit multiples of the physical address, integral at infinity. The quotient diamond group is
\[
 G=(\mathbb Z/m)^\times/\{\pm1\}\simeq(\mathbb Z/2^a)^\times .
\]
Here one chooses the sign giving residue one modulo three. All scalar forms used next are holomorphic; a mixed address series can have nonzero constants at other cusps.

Let \(\mathcal V\) consist of forms on this subgroup whose expansions at infinity at **all diamond translates** are rational and 2-integral and which, for every \(b\), satisfy \(U^j(f|\gamma)\equiv0\bmod2^b\) coefficientwise for all sufficiently large \(j\) and all diamonds \(\gamma\). The preceding shell proof puts the actual mixed series in \(\mathcal V\). This \(\mathbb Z_{(2)}\)-module is diamond- and \(U\)-stable (the usual \(U\) on \(\Gamma_1(N)\) commutes with diamonds). Moreover, if \(f\in\mathcal V\) and all those expansions are even, then \(f/2\in\mathcal V\) by using precision \(b+1\). This saturation is the reason to include every translate and every precision in the definition.

We need the whole trivial-character space at level 18. With the eta quotients \(A,X\) of the level-18 note, \(A^{W/2}X^j\), \(0\le j\le3W\), are an integral unit-leading basis of \(M_W(18)\) for every even \(W\ge2\). Indeed \(A\) has a zero of order six at the only pole of \(X\); the valence at weight \(W\) is \(3W\). Modulo two, \(A=1\) and \(X=zE_9^3/E_3\) with \(E_b=\prod_{i\ge1}(1-z^{bi})\). Up to order 12 the only odd coefficients of \(X\) are those at 1 and 4. Hence \(U(AX)\) and \(AX^2\) agree modulo two through degree six; the weight-two basis proves \(UX=X^2\bmod2\). It follows that \(U\) takes \(X^{2i}\) to \(X^i\), and \(X^{2i+1}\) to \(X^{i+2}\). For an exponent \(j>3\) the excess \(j-3\) is at least halved at each step, while \(U\) permutes \(1,X,X^2,X^3\). After \(\lceil\log_2(3W+1)\rceil\) steps every eventually vanishing reduced series in the full space is therefore zero. [Eta-quotient data and integral triangularity](LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md)

If \(\bar f\in\mathcal V/2\mathcal V\) is diamond-fixed, let \(e=|G|\), a power of two. The product over all diamond translates of an arbitrary lift \(f\) is an integral form of weight \(ew\) and **trivial** character on \(\Gamma_0(N)\). At infinity its reduction equals \(\bar f^{\,e}=\bar f(z^e)\). This last series is eventually killed by \(U\) modulo two. The product itself need not belong to \(\mathcal V\). Lower it from \(N\) to 18 by \(k-1\) applications of \(U\) using the elementary level-halving calculation. The preceding full-space bound shows that \(U^{k-1+\lceil\log_2(3ew+1)\rceil}\) kills its reduction. Removing the \(\log_2 e\) initial steps for the Frobenius substitution proves \(U^K\bar f=0\) at infinity. Diamond invariance gives the same at every translate, hence zero in \(\mathcal V/2\mathcal V\).

For the augmentation ideal \(J\) of \(\mathbb F_2[G]\), \(J^{l_a}=0\). In fact the group is trivial at \(a=1\), cyclic of order two at \(a=2\), and \(C_2\times C_{2^{a-2}}\) for \(a\ge3\); generators \(\gamma_i-1\) have nilpotence orders dividing their respective cyclic orders. If \(J^j v=0\), then \(J^{j-1}v\) is fixed and killed by \(U^K\). Commutation gives \(J^{j-1}U^Kv=0\). Induction proves \(U^{l_aK}\mathcal V\subseteq2\mathcal V\). Iterating establishes (1) for each nonzero full binary point. Partitioning an arbitrary binary affine system into full points and subtracting the nonzero cases gives (1) in general; the algorithm does not enumerate this partition.

Formula (1) computes the deeper binary refinement, with the surviving ternary count acquired by the previously priced arithmetic when its hypotheses hold. It leaves both signed moments at unrestricted precision and individual words unresolved. In particular two actual canonical inputs have identical scalar counts at every corresponding ternary point yet opposite modulo-nine child parity at \(g=4n\,64^j\) for every \(j\ge0\). On those same inputs every fixed positive-degree integral harmonic insertion is zero at every fixed binary precision for sufficiently large \(j\). [Explicit modulo-nine counterpair and finite verification](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md#the-same-marked-affine-genus-at-the-prescribed-grade)
