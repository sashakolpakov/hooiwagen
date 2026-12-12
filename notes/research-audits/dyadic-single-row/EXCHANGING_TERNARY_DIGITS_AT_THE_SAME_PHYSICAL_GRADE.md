# Exchanging ternary digits at the same physical grade

Let \(L\) be a positive integral unimodular lattice of ordinary dimension \(D\), in the genus of the cubic lattice, with \(8\mid D\). Write \(B\) for its integral inner product and \(q(x)=B(x,x)\). This includes the original coefficient metric on every canonical unary dyadic ideal. For a field degree \(n=D\) that is a power of two, fix \(g=4n\). One can prescribe \(t\) genuine second ternary digits of **original words of grade \(g\)** while fixing their first ternary point modulo a \(t\)-dimensional subspace. Every choice of the new digits has an odd number of words. The subspace, all conditions and this bit are computable in deterministic polynomial bit time from the written input. One can take \(t=n/2-1\).

The result uses the established comparison of ternary affine theta series with the cubic genus at levels 36 and 18. It computes ordinary word counts modulo two. The neighbor below can change the mark. [Ternary sections in the standard unimodular genus](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md) · [Level-eighteen contraction](LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md)

## Constructing the conditions

Work in \(V=L/3L\). Choose \(a\in V\) with \(q(a)=g\bmod 3\), and a totally isotropic subspace \(H\subset a^\perp\) of dimension \(t\). The value \(q(a)\) is nonzero for \(g=4n\). Such an \(a\) can be obtained from one or two unit vectors after diagonalizing \(V\) to the standard form. Its orthogonal complement is a nondegenerate space of dimension \(n-1\). A diagonal ternary form in at least three variables has a nonzero isotropic vector, using two opposite diagonal entries or three equal entries. Pair this vector with a dual partner and subtract half the partner's norm times the isotropic vector to split off a hyperbolic plane. Iteration gives \(n/2-1\) mutually orthogonal isotropic directions. A supplied admissible \(a,H\) works as well.

Lift a basis of \(H\) to \(h_i\in L\), and choose \(f_i\in L\) with \(B(h_i,f_j)\equiv\delta_{ij}\pmod3\). Correct each \(h_i\) by \(3\sum_j A_{ij}f_j\), where \(A+A^t=-[B(h_i,h_j)/3]\bmod3\). One half of the right hand matrix suffices. Write \(h_i'\) for the resulting lifts. Every \(B(h_i',h_j')\) is divisible by nine. Form
\[
 M=\{x\in L:B(x,H)=0\bmod3\},\qquad T=M+\sum_i\mathbb Z h_i'/3 .
\]
The pairings against \(M\) and the corrected pairings show that \(T\) is integral. The indices \([L:M]=[T:M]=3^t\) follow from independence of the \(h_i\bmod3\). Thus \(T\) is unimodular. It has the original local lattice away from three. At three its determinant is a square unit and its unimodular form is isometric to the cubic one by finite-field diagonalization and integral lifting. In particular \(T\) is in the required ordinary genus. Its metric is the original positive inner product in the same physical space.

Fix a lift \(c_0\in L\) of \(a\). For each \(u\in\mathbb F_3^t\), impose the physical conditions
\[
 x\bmod3L\in a+H,\qquad
 B(x,h_i')\equiv B(c_0,h_i')+3u_i\pmod9\quad(1\le i\le t).
\]
Put \(c=c_0+3\sum u_i f_i\in M\). The indicated set is exactly \(c+3T\subset L\). Indeed its differences from \(c\) reduce into \(H\). Subtract a suitable integral sum of \(h_i'\) from any such difference. The result is \(3z\in3L\), and the prescribed pairings are precisely \(B(z,H)=0\bmod3\). Conversely \(3M\) and all \(h_i'\) satisfy the homogeneous conditions. Distinct choices of \(u\) give disjoint cosets, all over the same original affine subspace \(a+H\) modulo three.

On \(T\) this is a **full ternary point** of nonzero norm \(q(a)\bmod3\). At \(g=2^s\), \(s\ge1+\lceil\log_2(3D/2-6)\rceil\), its count has odd parity. For clarity, in the cubic comparison a point of norm one is taken to a single unit coordinate and a point of norm two to two unit coordinates. The zero-coordinate theta series reduces to one. If \(A=\sum_{z\equiv1\ (3)}q^{z^2}\), the two comparators reduce to \(A(q)\) and \(A(q^2)\). The norm of the point is \(2^s\bmod3\); when this norm is one, \(s\) is even, and when it is two, \(s-1\) is even. In each case exactly one sign of the appropriate power of two is allowed. For \(D=n\) dyadic and \(g=4n\), the stated valuation inequality holds for every \(n\ge8\). Thus the assertion prices **every individual choice** of second digits without scanning the \(3^t\) possibilities.

There is also an isotropic version at \(g=3\cdot2^s\) with the same valuation bound. Use \(q(a)\equiv0\bmod3\) and retain every nonzero point \(c\bmod3T\). Its cubic comparator is three unit coordinates. Modulo two its series is \(A(q)A(q^2)\). The equation \(x^2+2y^2=3\cdot2^s\) has one solution in positive integers. At positive \(s\), \(x\) is even and \((x,y)\mapsto(y,x/2)\) reduces \(s\) by one, with terminal solution \((1,1)\). The required signs exist uniquely. If \(a\notin H\), all the points are nonzero. If \(a\in H\), exactly one choice gives \(3T\) and its raw count at every positive grade is even by negation.

All admissibility, lifting and basis computations use finite ternary linear algebra and rational or integral basis arithmetic in dimension \(D\). The correction matrices have entries of bounded numerical size. HNF and Gram operations take polynomial time in the original binary input with a fixed exponent. The parity assertion for a requested \(u\) requires no enumeration of the physical shell. It establishes occupancy of the named exchanged conditions and leaves \(t\) original first digits free. Multiple such counts do not by themselves give counts for intersections of their conditions.

For an exact check take \(L=\mathbb Z^8\), \(g=32\), \(h'=(4,1,1,0,0,0,0,0)\) and \(a=(0,0,0,1,1,0,0,0)\). A direct sum over the first three coordinates in \([-5,5]\), joined to the five remaining cubic coordinate counts by their grade, gives **321, 273 and 273** words at the three second digits \(B(x,h')=0,3,6\bmod9\), respectively.

## A fully marked choice and the two-digit limit

For \(n\ge8\) dyadic write \(R=\mathbb Z[\zeta_{2n}]\), \(\eta=\zeta_{2n}^{n/4}\) and \(b=1+\eta-\eta^2\). Then \(b\bar b=3\). The two reciprocal prime ideals over three are \(bR,\bar bR\), as follows from the two quadratic factors of \(X^4+1\bmod3\) at the eighth root and the residue degree \(\operatorname{ord}_{2n}(3)=n/2\). For a canonical unitary \(I\), use \(T=(b/\bar b)I\). This marked neighbor is globally isometric to \(I\), and \(3T=b^2 I\subset I\). Each requested \(c\in bI\setminus b^2I\) gives a nonzero full ternary point on \(T\) of norm zero modulo three. Thus each of the \(3^{n/2}-1\) second digits in the original \(bI/b^2I\) has an odd physical count at, for example, \(g=12n\), with the conjugate place unrestricted. Division by \(b\) also identifies this example with a one-place reading in \(I\) at grade \(4n\).

If any other unimodular \(T\) in the same physical space supplies a full ternary coset contained in the unimodular \(L\), differences give \(3T\subset L\). Duality gives \(L\subset T/3\), hence \(9L\subset3T\). Therefore each such cell is a union of full modulo-nine residue classes of \(L\). This remains true of any Boolean combination of these cells. A third ternary digit would require additional information.

## Binary and ternary readings together at fixed precision

Continue with the standard cubic genus, \(8\mid D\). Let \(B_2\subset L/2L\) and \(C_3\subset L/3L\) be any written affine systems, allowing empty sets and the full zero point. Let \(N_L(g;B_2,C_3)\) count their simultaneous physical words of positive grade \(g\), and let \(N_L(g;C_3)\) omit the binary test. Put \(K=\lceil\log_2(3D/2-6)\rceil\). For
\[
  1\le h\le D-4,\qquad v_2(g)\ge 3+hK,
\]
one has
\[
 N_L(g;B_2,C_3)\equiv
 \boldsymbol1_{\{0\in B_2\}}\ N_L\bigl(g/4;\{z\bmod3L:2z\in C_3\}\bigr)
 \pmod {2^h}.
\]
In particular every nonzero full binary point gives zero to this precision, even after prescribing an arbitrary full ternary point.

To see this first fix a pair of points \(b_2,c_3\) with \(b_2\ne0\). At two identify the source with its local cubic model. As long as the support of the nonzero binary point has at least five unused coordinates, let \(v\) have six unit entries meeting the support in exactly one coordinate. The rational orthogonal reflection \(I-vv^t/3\) is integral at two because \(v^tv=6\). On the binary point it toggles all six coordinates, raising its Hamming weight by four. Iteration gives a locally equivalent point of weight at least \(D-4\). Independently at three, a cubic comparator for \(c_3\) uses at most three unit coordinates. This includes the zero point with empty support. Place those coordinates in unused binary positions first. At least \(D-4\) coordinates of the joint cubic comparator are then odd and zero modulo three. On each of these coordinates the unary series for \(z\equiv3\bmod6\) has every coefficient divisible by two, by pairing its distinct signed lifts. The complete cubic series is coefficientwise divisible by \(2^{D-4}\).

For both original and cubic grids the double Gram on \(6L\) has dual \(L/12\), level dividing 144, and square determinant. The joint point is integral in the source lattice, isotropic in this discriminant form, and has order dividing six. Unit multiplication sends the point to itself or its negative, so its scalar theta series has trivial character on \(\Gamma_0(144)\). The independently chosen local isometries at two and three match the entire finite discriminant forms with the distinguished points; their two scalar theta series therefore have equal constants at all cusps. The integral difference lowers under three applications of \(U_2\) through levels \(72,36,18\). Each further block of \(K\) lowers its coefficients by a factor of two. It follows that the original coefficient for this full pair is zero modulo \(2^h\) at the stated grades. [All-cusp comparison for affine sections](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md) · [Level lowering with trivial character](BINARY_PRECISION_AT_ARBITRARY_DYADIC_ADDRESSES.md) · [Integral cusp contraction at level eighteen](LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md)

Sum the congruence over the nonzero binary points in the given system and all its ternary points. For \(b_2=0\), the exact substitution \(x=2y\) gives the displayed ternary count at \(g/4\), including when \(C_3=\{0\}\). This argument proves the formula without having to enumerate either finite grid. Emptiness and membership of the zero binary point are computed by finite linear algebra. In the surviving case \(v_2(g/4)\ge1+hK\), exactly the hypothesis of the ternary comparator. For parity the square test and ternary linear algebra give deterministic polynomial time at any binary \(g\), with no factorization; at precision \(h\) the general comparator costs polynomial time in \(D,h\), the numerical odd part of \(g\), the bit length of its two-adic valuation, and the written input length. When the binary system excludes zero the returned zero only needs the bit-length and threshold tests. [Ternary parity at arbitrary binary grade](PRESCRIBED_SHELLS_AT_EVERY_TERNARY_ADDRESS.md#a-bit-polynomial-formula-at-arbitrary-odd-part)

If a group of order \(u\) preserves the specified joint conditions and acts freely on the positive-grade words, to compute its orbit count modulo \(2^\ell\) take \(h=\ell+v_2(u)\) in the hypothesis, including \(h\le D-4\). Divide the raw residue by \(2^{v_2(u)}\) and invert the odd part of \(u\) modulo \(2^\ell\). The divisibility statements here concern counts at the given fixed grade. They permit actual primitive binary words in even-sized or larger divisible populations.

## A projective modulo-nine counterpair at unbounded dyadic valuations

Even averaging over all scalar lifts of a nonzero ternary point can leave a source-dependent parity at the next layer. Take any dyadic \(n=4e\ge8\), write \(\eta=\zeta_{2n}^e\), and put
\[
 h=1+\eta+\eta^2,\quad d=(1-\eta^2)/h,\quad s=(2+3d)/(2-3d),\quad V=\sum_{i<e,\ i\ge0}\zeta_{2n}^i .
\]
The element \(h=(1-\eta^3)/(1-\eta)\) is a unit, and \(\bar d=-d\) follows by multiplying numerator and denominator by \(\eta^2\) after conjugation. Thus \(s\bar s=1\), \(s\equiv1\bmod3\), and \(s\equiv1+3d\bmod9\) at three. In particular the two points
\[
 W=hV,\qquad W'=(4+\eta-2\eta^2)V
\]
satisfy \(sW\equiv W'\bmod9\). Multiplication by \(s\) at three and the identity at every other prime identify their marked affine genera on the cubic ideal \(R\). Equivalently use the identical physical point \(W\bmod9R_3\) on \(R\) and \(s^{-1}R\), using \(s\) to pull the latter lattice back to \(R\). The homogeneous inputs are then globally marked-isometric, and the global isometry transports every named ternary coset to the identical physical ternary coset.

Use one representative from each opposite pair of scalar units modulo nine by summing the three theta components indexed by \(k=1,4,7\). This is the word count on all six unit translates divided by two. On each individual cubic component the \(e\) copies of each of three coordinate types give Frobenius substitution \(q\mapsto q^e\) modulo two. The other \(e\) coordinates have residue zero and contribute the series one modulo two. At any of the infinitely many grades \(g_j=3e\,4^j\), \(j\ge0\), the remaining equation is
\[
                         x^2+y^2+z^2=3\cdot4^j.
\]
Reduction modulo four forces evenness of all three coordinates at \(j>0\). At \(j=0\) all three magnitudes are one. Thus every magnitude equals \(2^j\), and each unit coordinate fixes its sign uniquely if its residue matches. In the components \(kW\) exactly one of \(k=1,4,7\) matches \(\pm2^j\bmod9\). In every \(kW'\) the three required signed residue classes \(4k,k,-2k\) are distinct modulo nine up to sign. No component matches. The projective parities are therefore **one and zero at every \(g_j\)**, with unbounded \(v_2(g_j)\).

Equivalently the difference of these two scalar projective series is an integral cusp form of weight \(n/2\) at \(\Gamma_0(324)\) whose coefficients retain odd parity on this sequence. The doubled Gram on \(9R\) has level 324. The distinguished address is isotropic, and the diamonds permute its unit translates. Negation identifies the two signs of each translate, so the three-component sums themselves have trivial character. The local affine identification gives equal constant terms at all cusps by the discriminant-form argument in the ternary comparison. This proves a limitation on extracting the projective second-layer parity from the genus and the first-layer theta data alone. A forward calculation that uses the written global ideals can distinguish the inputs. [First-layer cusp comparison and the fixed-grade individual counterpair](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md)
