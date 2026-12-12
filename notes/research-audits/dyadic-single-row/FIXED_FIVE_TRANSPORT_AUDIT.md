# What the fixed-five transport supplies for descent

Alexander Kolpakov

The [fixed-five transport](FIXED_FIVE_UNITARY_TRANSPORT.md) is an exact change of the full input, not a shortest-word supplier. This audit checks its algebra and separates local symmetries from a symmetry preserving the entire physical lattice. No numerical experiments are used here.

## Transport and precision accounting

The displayed denominator-five gates have determinant one and are exactly unitary at every embedding. Their first nonzero dyadic digits span the integral skew-Hermitian trace-zero matrices. The two bracket identities express twice each such matrix as a bounded number of brackets at fixed track rank, with a whole field entry handled in one bracket. With the stated \(t,s,l\), the commutator error exponent \(t+s-2\) is at least the requested precision. Recursive subtargets still lie in the identity-mod-four subgroup. These facts support the claimed polynomial-bit word construction with degree-dependent cost explicit; no search through a residue field is hidden in this step.

Let \(V\) be the resulting exact unitary, \(d=5^h\), \(A=dV\), and let \(L_0\) be the sitewise reference graph. Localizing at two, at five, and elsewhere proves
\[
 A L_H=L_0\cap AR^m,\qquad
 A^*A=d^2I,\qquad d^2L_0\subseteq AL_H,\qquad
 [L_0:AL_H]=d^{mn}.
\]
The norm scale and source decoder must accompany the new congruences. In the two-track case, minimality of the common denominator together with the \(\mathrm{SU}_2\) entry pattern ensures first Smith exponent zero at **both** primes over five. The other exponent is \(2h\). The three-choice shear and isotropic-line description in the primary therefore apply.

## One pair of primes does not imply the half-field fixed condition

Let \(n\ge4\), \(K=\mathbb Q(\zeta_{2n})\), \(F=\mathbb Q(\zeta_{2n}^2)\), and \(\tau(\zeta)=-\zeta\). There are two primes of \(K\) over five. Both extend Gaussian primes, and \(\tau\) fixes each: \(\operatorname{ord}_{2n}(5)=n/2\) and \(5^{n/4}=1+n\pmod{2n}\). Locally \(K/F\) is an unramified quadratic extension at these primes.

Choose an integer Hensel lift \(c^2=-1\pmod{5^e}\), and put \(t=c\zeta\). The graph
\[
 C_t=\{(x,y)\in R^2:y=tx\pmod{5^eR}\}
\]
is maximal isotropic modulo \(5^e\) in the usual Hermitian metric because \(t\bar t=-1\). Nevertheless \(\tau t=-t\), and \(2t\) is a unit. Consequently
\[
 C_t\cap\tau C_t=5^eR^2,\qquad
 [C_t:C_t\cap\tau C_t]=5^{en}. \tag{1}
\]
Changes of track basis over the lower field commute with \(\tau\), so cannot turn a nonfixed line into a fixed one. Arbitrary upper-field changes are different: the monomial example itself untwists by multiplying the second track by \(\zeta^{-1}\). Equation (1) is not an obstruction to adaptive upper-field charts.

The failure of literal descent also occurs for an actual allowed gate. Set
\[
 V=\begin{pmatrix}-3/5&4\zeta/5\\-4\bar\zeta/5&-3/5\end{pmatrix},
 \qquad A=5V.
\]
Its image modulo five has slope \((4/3)\bar\zeta\), which is not \(\tau\)-fixed. Since \(\det A=25\) and \(\operatorname{tr}A=-6\),
\[
                       A^\ell=(-6)^{\ell-1}A\pmod5
                       \quad(\ell\ge1).
\]
Taking \(\ell=2^s\) gives \(V^\ell=I\pmod{2^{s+2}}\), while its minimal denominator is still \(5^\ell\) and its nonfixed residue line persists. The inverse image of the reference graph at two defines a systematic source graph for this transport. This example does not assert that a particular synthesis implementation must choose this gate word.

There is a polynomial-bit positive test: HNF can decide \(\tau C=C\) for a written \(5\)-primary module \(C\subset R^m\). If it holds, put \(U=C\cap F^m\). Then \(C=U\oplus\zeta U\) as an ordinary lattice. Indeed the even and odd coefficient projections are integral, their doubles lie in \(C\), and multiplication by two is invertible on \(R^m/C\). For the constant site metric the two summands are orthogonal and isometric. The reference \(L_0\) also preserves these coefficient projections, so the same argument applies to its intersection with such a stable \(C\). For an arbitrary transported metric the required isometry must be checked separately. [Semilinear descent](../../SEMILINEAR_DESCENT.md)

Without this condition, writing \(t=t_0+\zeta t_1\), \(Y=\zeta^2\), gives the exact lower-field slope matrix
\[
                         \begin{pmatrix}t_0&Yt_1\\t_1&t_0\end{pmatrix}.
\]
Restriction halves the degree but doubles the number of tracks; it does not preserve the original fixed-rank budget automatically.

The maximal real subfield is a different cut. Five is inert there, and either individual residue factor at a prime of \(K\) is isomorphic to a real-field quotient. This local isomorphism does not identify the two lines: isotropy makes them Hermitian complements. A literal scalar extension would require matching lines under the identification. Restriction of scalars retains both coupled systems, as well as the integral structure at two.

## The conjugate-prime symmetry does not preserve the reference

For two tracks, the antiunitary
\[
                         S(x,y)=(-\bar y,\bar x)
\]
commutes with every \(\mathrm{SU}_2\) gate, so it preserves \(AR^2\). But with \(L_0=\{y=x\pmod Q\}\), \(Q=2^t\ge2\), and \(N=L_0\cap AR^2\),
\[
                         [N:N\cap SN]=(Q/2)^n. \tag{2}
\]
At every odd prime the transported module is \(S\)-stable. At two it is \(L_0\); intersecting its conditions \(y=x\) and \(y=-x\) modulo \(Q\) forces \(x\in(Q/2)R\), proving (2). Also \(S^2=-I\), so this map is not an involution with a nonzero fixed child.

## A Gaussian one-prime control and its joint completion

In \(R=\mathbb Z[i]\), put \(\pi=2+i\), \(L_0=\{y=x\pmod4\}\), and \(A=\left(\begin{smallmatrix}-3&4\\-4&-3\end{smallmatrix}\right)\). Retain just \(y=ix\pmod{\pi^j}\), for \(j=0,1,2\), leaving the conjugate prime free. Write \(x=z-2u,\ y=z+2u\). The exact problem is
\[
 \min_{(z,u)\ne0}\bigl(2|z|^2+8|u|^2\bigr),
 \qquad z=-2iu\pmod{\pi^j}.
\]
The successive squared minima are \(2,10,16\). At \(j=1\), the minima are the Gaussian unit multiples of \((z,u)=(\pi,0)\) and \((-1,1)\); their original slopes are \(1\) and \(-1/3\). At \(j=2\), a unit \(u\) has unique closest representative \(z=-2iu\), because \(2i/\pi^2=(8+6i)/25\) is strictly inside the Gaussian rounding square. This gives grade sixteen and original slope \(i\). Nonunit nonzero \(u\) costs at least sixteen before \(z\); equality would require \(z=0\) and then \(\pi^2\mid u\), which is impossible at that grade. The two earlier field lines each have minimum fifty at this stage.

The two prime-square constraints are \(y=ix\pmod{\pi^2}\) and \(y=-ix\pmod{\bar\pi^2}\); together they describe \(AR^2\). Since \(A=I\pmod4\), their intersection with \(L_0\) is exactly \(AL_0\). Applying \(A^*/25\) therefore gives a genuine joint operation on this control: its squared minimum is fifty and its entire first shell is the Gaussian unit orbit of \(A(1,1)=(1,-7)\). No scalar-divisibility branch search is required. For a general transport the same inverse returns the original unknown \(L_H\), rather than the easy reference, so this calculation does not supply the unrestricted optimizer.

## Simultaneous prefixes and the all-transport reading bound

The [joint tower](FIVE_ADIC_JOINT_TOWER.md) computes normalized similarity matrices for the symmetric levels \(AR^2+5^jR^2\), using norm-five factors and cancellation of backtracking prefixes. This is an equal-precision statement at the two primes. Primitive local Smith exponents \((0,j)\) and \((0,k)\) of a matrix satisfying \(P^*P=\lambda I\) must have \(j=k\): the conjugate exponents are complementary with respect to \(v_5(\lambda)\). Arbitrary asymmetric levels \(C_{j,k}\) still have the separately priced HNF and Gaussian-fiber description; they are not all these scalar-similarity prefixes.

The joint tower's final-target all-transport reading bound passes in its stated scope. A good nonprincipal unary saturated minimum line keeps its ideal class under every allowed rank-two transport. The reference diagonal kernel is a principal Gaussian ideal times \((1,1)\). Therefore the onto reading \(z=(y-x)/(Qh_{\rm diff})\) cannot vanish on the winning line. The integral-reading bound from [the ideal-class theorem, part 2](../../IDEAL_CLASS_MINIMUM.md) applies uniformly, giving \(q_0(z)>c^2n^{3/2}\) for every final winner. The coefficient box supplies \(n^{n/4}e^{-O(n)}\) distinct attained labels of smaller norm.

For this particular difference reading the real Schur floor is \((Q^2|h_{\rm diff}|^2/2)q_0(z)\), so these labels also pass the real cap at the final minimum. Their Gaussian-rounded integral completions need not pass it. At coarse \(C_{j,k}\), the same argument concerns the final target's winners, not the coarse lattice's own first shell. An arbitrary integral reading retains the norm-order statement but can have an anisotropic Schur weight; the additional real-floor conclusion does not follow automatically.

The normal form leaves a common selection problem involving the congruences, the reference lattice and the metric. These counts price explicit norm-ordered enumeration, not an optimizer of the exact joint fiber score or a filter using the proper image ideal of the winning line. Neither one conjugate prime pair nor its separate symmetries supplies a bounded-cost minimum-bearing lower-field problem on every input. This audit does not rule out an input-generated chart or another implicit joint optimizer.
