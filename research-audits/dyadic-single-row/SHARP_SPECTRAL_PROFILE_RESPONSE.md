# How much spectral degree can a shortest profile require?

Alexander Kolpakov

Let \(n\ge64\) be dyadic, \(\zeta\) primitive of order \(2n\), \(\theta=\zeta+\zeta^{-1}\), \(F=\mathbb Q(\theta)\), \(m=n/2\), and \(\phi_j=\zeta^j+\zeta^{-j}\). A unary metric on \(R=\mathbb Z[\zeta]\) has physical coefficient \(\alpha\in F_{>0}\) and squared energy \(\operatorname{av}(\alpha x\bar x)\). From the anchor \(1\), the desired relative profile is \(x\bar x\). Even with the complete written metric, choosing a rational function of \(\alpha\) can require the largest degree permitted by elementary interpolation. A three-lag search in the same basis finds the improvement. [Exact affine-profile search](AFFINE_HERMITIAN_PROFILE_SEARCH.md)

## The improving profile

Use the integral band symbol \(P(\theta)=67+\sum_{j=1}^{10}c_j\phi_j\), where
\[
 (c_1,\ldots,c_{10})=(34,9,-26,-33,-30,-8,4,12,8,4).
\]
Write \(\alpha_M=(4M-1)+(2M+1)P(\theta)\) for integer \(M\ge2\). The only strict improvements over a root have relative profile
\[
 U=3-\phi_1-\phi_2+\phi_3=\theta^3-\theta^2-4\theta+5.
\]
Indeed the root costs \(138M+66\); the roots times \(1-\zeta+\zeta^3\) and its conjugate cost \(138M+60\). The spectral floor \(\alpha_M\ge(118M+47)/4\) implies an affordable word has integral coefficient energy \(q_0\le4\). If \(q_0=2\), the band energy is at least 66, giving total cost at least \(140M+64\). If \(q_0=3\), the stated two orbits are the only band winners of energy 63 and all others cost at least 66 for the band. If \(q_0=4\), even band energy 63 gives \(142M+59>138M+66\). At \(q_0=1\) there are exactly the signed roots. Their whole independent frame satisfies the published approximation bound, with relative error tending to zero as \(M\) grows. This is a valid choice of frame, independently of which one a particular implementation returns. [Band energy and complete first two shells](../../FULL_DEGREE_PHASE_PAIR.md) · [Spectral floor and frame guarantee](PHASE_PROFILE_SELECTION_AUDIT.md#an-arbitrarily-accurate-anchor-can-still-miss-every-proper-phase-field)

Both \(\alpha_M\) and \(U\) generate \(F\). Its cyclic Galois group of order \(m\) has a unique involution, \(\theta\mapsto-\theta\), so every proper subfield is contained in its fixed field \(E=\mathbb Q(\phi_2)\). The two displayed elements have nonzero odd polynomial parts, of degrees below \(m\). On the original family, rational polynomials \(A,D\) of degrees at most \(k\), with \(D(\alpha_M)\ne0\), can represent \(U=A(\alpha_M)/D(\alpha_M)\) only if \(10k+3\ge m\). Indeed the two polynomials \(U(T)D(\alpha_M(T))\) and \(A(\alpha_M(T))\) have leading degrees \(3\bmod10\) and \(0\bmod10\). Their nonzero difference cannot vanish at \(\theta\) below degree \(m\). There is no denominator in the written metric that accounts for this obstruction.

## Exact worst-case degrees

Allow the coefficients, numerator and denominator of the rational response to depend arbitrarily on the Gram. The optimal uniform degree threshold for \(\max(\deg A,\deg D)\) is **\(m/2\)**. The upper bound holds for every primitive \(\alpha\) and every \(U\in F\): at degree \(m/2\), the \(2(m/2+1)\) rational coefficients of \(A,D\) satisfy only \(m\) homogeneous linear equations. A nonzero solution has \(D(\alpha)\ne0\) because \(m/2<m\) and \(\alpha\) has degree \(m\).

For the lower bound put \(k=m/2-1\) and take \(\alpha_s=s\alpha_M+\phi_2\). In a fixed rational basis form
\[
 D_k(s)=\det[1,\alpha_s,\ldots,\alpha_s^k,\ U,U\alpha_s,\ldots,U\alpha_s^k].
\]
Its degree in \(s\) is at most \(k(k+1)\). At \(s=0\) the first block is a basis of \(E\); the second spans \(UE\), and \(F=E\oplus UE\). Thus one of \(k(k+1)+1\) consecutive positive integers \(s\) starting at 100 has a nonzero determinant. For that metric no such degree-\(k\) response equals the improving \(U\).

For the proposal \(\operatorname{span}_{\mathbb Q}\{1,\alpha^{-1},\ldots,\alpha^{-k}\}\), the optimal threshold is instead **\(m-1\)**. The upper bound follows from the power basis of \(\alpha^{-1}\). For \(k=m-2\) use \(\alpha_s=s\alpha_M+U\) and the determinant of \([1,\alpha_s,\ldots,\alpha_s^k,U\alpha_s^k]\). At \(s=0\) this is the power basis of \(U\). Its degree is at most \(k(k+1)/2+k\). Testing one more than this many consecutive integers starting at 100 gives a nonzero determinant. Multiplication by \(\alpha_s^k\) proves \(U\) lies outside the proposed inverse powers.

In both constructions the extra spectral term has absolute value at most 9 everywhere. For \(s\ge100\) and \(q_0\ge5\), the lower bound \(5[s(118M+47)/4-9]\) exceeds the new root cost, which is at most \(s(138M+66)+9\). For \(q_0\le4\), the perturbation of any difference against a root is at most 45. Thus every original nonroot, nonwinner stays strictly above the root (old costs differ by positive integers), and the two winning orbits still have the common profile \(U\) and remain strictly below it. Every \(\alpha_s\) constructed here has a nonzero odd degree-nine term and is primitive. All determinants are ordinary exact field-coordinate calculations of dimension \(m\) and have polynomial written bit complexity, including the unsuccessful tests. Taking \(M=2\) suffices in all degrees. Taking \(M\) large keeps the anchor arbitrarily close in relative energy. The proof establishes worst-case **representation degree**; the upper bounds do not select \(U\) from the metric alone.

For an exact control with \(n=64,M=2\), both searches pass at their first trial \(s=100\). Modulo \(65537\) put \(r=3^{512}=13987\), of order 128. Form the two matrices in the indicated column orders by evaluating their entries at \(\zeta=r^j\) for \(j=1,3,\ldots,63\) in that order. Modular elimination gives determinant \(30452\) for the degree-15 rational test and \(65207\) for the degree-30 inverse test. Nonvanishing certifies independence in characteristic zero; the all-degree argument above does not assume the first trial passes.

## Even sparse arbitrary powers have a cost

On the original, unperturbed family \(\alpha_M\), allow a real scalar response \(A(x)/D(x)\) in which each summand of \(A\) or \(D\) has the form \(a x^\lambda\) with any real \(a,\lambda\). All coefficients and exponents may depend on the input. Assume \(D\) is nonzero at each physical eigenvalue. Uniform error less than one on the improving profile requires \(\Omega(n)\) terms for all sufficiently large dyadic \(n\), independently of the sizes of the exponents.

The band has two regular inverse branches giving different values of \(U\). In fact
\[
 P(0)=P(2)=15,\qquad P'(0)=6,\quad P'(2)=282,\qquad
 U(0)=5,\quad U(2)=1 .
\]
These identities follow from \(\phi_0(T)=2,\ \phi_1(T)=T,\ \phi_{j+1}(T)=T\phi_j(T)-\phi_{j-1}(T)\). On a common interval immediately below 15, one inverse branch for \(P\) has \(U>4\), the other \(U<2\). Fix a closed subinterval of positive length strictly inside it. The primitive sampling angles in \((0,\pi)\) have spacing \(2\pi/n\). The derivative of \(P(2\cos\vartheta)\) is bounded by a fixed constant, so each branch's eigenvalues are \(O(1/n)\)-dense throughout that subinterval for all sufficiently large \(n\). Partition it into disjoint open bins of width a sufficiently large constant multiple of \(1/n\) and select a sample from alternating branches in successive bins. The positive eigenvalues of \(\alpha_M\) have the same order, by the increasing affine transformation of \(P\). The target values at the selected samples alternate above 4 and below 2 at \(\Omega(n)\) sites.

A nonzero real combination of \(h\) distinct powers of \(x>0\) has at most \(h-1\) distinct positive zeros. Divide by its least power, differentiate, and apply Rolle's theorem inductively. If the response approximates \(U\) within one, \(A/D-3\) alternates in sign at the selected sites. Each intervening gap contains a zero of \(A-3D\) or a zero of \(D\). If the numerator and denominator have \(r\) and \(t\) terms, their combined root count is at most \(r+2t-2\). The identically zero case \(A-3D=0\) cannot approximate the selected sites. This proves the claimed bound, and equally excludes any response with \(o(n)\) crossings and poles at level 3. Functions with other representations can exhibit many crossings at low description cost. The argument also permits the three-lag acquisition above, which uses the physical marking as well as the spectrum.
