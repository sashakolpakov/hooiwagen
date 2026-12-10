# Acquired primitive suspension tags

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT.** This chapter proves an acquired tag-bank theorem for every ordinary positive integral unimodular lattice. It also proves a complete original-word reader, conditional on acquiring an integral positive metric that makes a protected tag a unit. The first statement is unconditional apart from the quantified quantum preprocessing error. The second metric-supply condition remains open on unrestricted inputs.

The quantum results used here are already proved in [the short-dual bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md): acquisition of independent short dual vectors and complete ordinary integral unit listing. The tag arithmetic, anchor bank, source intersections and final rank-two reader below are classical. No cyclotomic mark, supplied shortest word or finite-shell oracle is assumed.

## 1. The theorem and the reason for using a suspension

Write the original lattice as \(L=\mathbb Z^N\), with positive symmetric integral Gram \(G\), determinant one and \(N\ge5\). Put
\[
 \langle x,z\rangle=x^tGz,\qquad q(x)=\langle x,x\rangle.
\]
The minimum \(\mu(L)\) means the least positive value of \(q\) on integer words. An integral lattice is **even** if every \(q(x)\) is even, and **odd** otherwise. This parity is read from the diagonal of \(G\). A primitive word is not a proper integer multiple of another integer word.

**Primitive suspension-bank theorem.** Given \(G\) and a failure budget \(0<\varepsilon<1\), there is a quasipolynomial procedure that, on its verified preprocessing-success event, acquires a bank \(\mathcal U\) of primitive integer anchors. Its size is \(\exp(O(\log^2(2N)))\). For every primitive \(x\) with \(q(x)\le N\), some anchor has \(\langle u,x\rangle=1\); on an odd lattice that anchor also has odd norm. For each anchor define
\[
 \Psi_u(x)=2\langle u,x\rangle x-q(x)u,
 \qquad M_u=\operatorname{span}_{\mathbb Z}\{\Psi_u(x):x\in L\}.
 \tag{1}
\]
The actual value lattice is acquired exactly:
\[
 M_u=\mathbb Zu+2L\quad\hbox{on an odd lattice},
 \qquad M_u=2L\quad\hbox{on an even lattice}.
 \tag{2}
\]
In the odd case every bank anchor is chosen with odd norm. Every protected tag \(\Psi_u(x)\) with \(\langle u,x\rangle=1\) is primitive **in \(M_u\)**. All original minima are covered by these assertions. Heights have a fixed polynomial exponent on the original bit length; no scan over the unknown minimum occurs.

Here “actual value lattice” means the integer span of evaluations on the whole integer source. It is neither a rational saturation nor the span of an unknown first shell. Primitivity is the necessary arithmetic prerequisite for making a tag a unit in an integral positive metric. The theorem supplies that prerequisite without supplying the unknown tag itself.

The map (1) has only \(N\) output coordinates. If \(a=q(u)\) and \(b=\langle u,x\rangle\), direct expansion gives
\[
 q(\Psi_u(x))=4b^2q(x)-4b^2q(x)+a q(x)^2=a q(x)^2.
 \tag{3}
\]
Thus it preserves the norm up to the displayed scale. More importantly for readout, when \(b=1\) and \(c=q(x)\),
\[
 x=(\Psi_u(x)+cu)/2\in\operatorname{span}_{\mathbb Q}\{u,\Psi_u(x)\}.
 \tag{4}
\]
The final reader will use this plane without knowing \(c\).

## 2. Acquiring anchors without knowing a minimum

Unimodularity gives \(L^\#=L\). The proved short-dual algorithm supplies \(N\) verified independent vectors \(v_i\in L\) of Euclidean norm at most \(12N\); this conservative bound suffices. Membership, independence and norms are checked exactly. Allocate at most \(\varepsilon/2\) to failure of this preprocessing, and report a failure if the required verified advice was not produced.

Independent advice need not be a basis of the whole lattice. In the rational frame \((v_i)\), the actual lattice contains \(\mathbb Z^N\). Clear a common denominator \(D\), obtaining an integer lattice between \(D\mathbb Z^N\) and \(\mathbb Z^N\). A reduced Hermite basis has all entries of absolute value at most \(D\). Dividing by \(D\) therefore gives an actual basis \(w_i\) with frame coefficients at most one, and hence
\[
 \|w_i\|\le\sum_j\|v_j\|\le12N^2.
 \tag{5}
\]
The rational inversion, denominator, normal forms and original-coordinate transport have polynomial bit cost. Verify that the resulting vectors are an actual basis, not merely another independent frame.

Minkowski's elementary volume bound gives \(\mu(L)\le N\): a cube in orthonormal coordinates with side just greater than two has volume greater than \(2^N\), so contains a nonzero lattice point; decrease the side to two. For any primitive \(x\) with \(q(x)\le N\), its labels
\[
 a_i=\langle w_i,x\rangle\in\mathbb Z,
 \qquad |a_i|\le M:=12N^3
 \tag{6}
\]
form a primitive tuple. Indeed evaluation on a dual basis identifies \(L\) with \(\mathbb Z^N\), and \((w_i)\) is also a dual-lattice basis because \(L=L^\#\).

A primitive tuple bounded by \(M\) has a gcd-one subtuple of size at most
\[
 k=\min\{N,1+\lfloor\log_2 M\rfloor\}.
\]
Start at a nonzero coordinate. Whenever the current gcd exceeds one, some unused coordinate strictly lowers it; a proper positive divisor is at most half its predecessor. This proves the bound.

Enumerate all subsets of at most \(k\) labels and all integer tuples in \([-M,M]\) on them. Retain those with gcd one. Extended gcd produces integers \(\beta_i\) with \(\sum_i\beta_i a_i=1\), and the corresponding anchor is
\[
 u=\sum_i\beta_i w_i.
 \tag{7}
\]
Discard zero or nonprimitive anchors. A genuine label branch has \(\langle u,x\rangle=1\), so it is never discarded. The number of trials is at most \((1+N(2M+1))^{k+1}\), and coefficients bounded conservatively by \(M^k\) suffice. Thus both bank size and anchor norms are numerically quasipolynomial, while original-coordinate bit heights retain a fixed polynomial exponent on original input height.

If \(L\) is odd, some acquired basis vector \(w_j\) has odd norm: reduction of \(q\) modulo two is a nonzero linear functional. Keep odd-norm anchors. For each even-norm anchor try every integer \(t\in[-M,M]\) and form
\[
 u'=w_j+(1-t)u.
 \tag{8}
\]
Keep primitive nonzero odd-norm results. On a protected word the choice \(t=\langle w_j,x\rangle\) gives \(\langle u',x\rangle=1\), and its norm is odd. The additional factor \(2M+1\) is polynomial. All minimum words are primitive, so this one acquired bank covers every original minimum, without learning any of them.

## 3. The exact value lattice

First, polarization of (1) gives
\[
 \Psi_u(x+z)-\Psi_u(x)-\Psi_u(z)
 =2(\langle u,x\rangle z+\langle u,z\rangle x-\langle x,z\rangle u).
 \tag{9}
\]
At \(z=u\), the right side is \(2a x\), while \(\Psi_u(u)=a u\). In particular \(M_u\) has full rank.

We use a finite-field fact whose proof is included to avoid an arithmetic oracle. If \(p\) is odd, a nonsingular quadratic form \(q\) of rank at least five over \(\mathbb F_p\) divides every polynomial of degree at most two vanishing at all nonzero points of \(q=0\). To prove this, a nonsingular ternary form is isotropic because its two square-value sets of size \((p+1)/2\) intersect. Split a hyperbolic plane and repeat in the nonsingular complement. In suitable coordinates write \(q=\det X+q'(z)\), with \(X\) a two-by-two matrix. For fixed \(z\), elementary left multiplication by \(\mathrm{SL}_2\) covers a nonzero determinant fibre, and left/right multiplication covers the nonzero rank-one part of the zero fibre. Give every elementary unipotent in a word its own parameter. Substitution has degree at most two in each parameter, strictly less than \(p\), so vanishing at all residue parameters implies a polynomial identity. Over the algebraic closure the same elementary operations are transitive; taking closure covers the zero matrix. Thus \(\det X+q'(z)\) divides the polynomial on each fixed fibre. Divide using its diagonal-product leading term. The remainder coefficients have degree at most two in \(z\), so a second grid interpolation makes them zero. This proves the fact.

At any odd prime, \(G\) remains nonsingular and the primitive anchor makes \(b=\langle u,\cdot\rangle\) nonzero. Null vectors with \(b(x)\ne0\) span the residue space. Otherwise a nonzero linear form \(\ell\) would make \(b\ell\) vanish on every nonzero null vector, including those with \(b=0\). The preceding fact would give \(q\mid b\ell\), impossible because a nonsingular quadratic of rank at least three is irreducible. On these null vectors, \(\Psi_u(x)=2b(x)x\). Therefore the image of \(M_u\) in \(L/pL\) spans all of it, and \(p\) does not divide \([L:M_u]\).

For an odd lattice with odd \(a\), every value modulo two lies in the line generated by \(u\). Conversely (9) and \(\Psi_u(u)=a u\) show, locally at two, that the values contain \(2L\) and \(u\), because \(a\) is a unit there. Together with the odd-prime equality this proves \(M_u=\mathbb Zu+2L\). Its index is \(2^{N-1}\).

For an even lattice write \(q=2Q\). Then \(\Psi_u=2F\), where
\[
 F(x)=b(x)x-Q(x)u.
\]
On \(L/2L\), \(Q\) has nonsingular alternating polar form \(\langle\cdot,\cdot\rangle\). There is a vector \(w\in u^\perp\) with \(Q(w)=1\). If \(Q(u)=1\), use \(w=u\); otherwise split a hyperbolic plane containing \(u\), and use its nonsingular complement, whose dimension is at least two. That complement cannot have identically zero quadratic form because its polar form is nonzero. Hence \(F(w)=u\) modulo two. Modulo the line generated by \(u\), the images of the affine hyperplane \(b(x)=1\) agree with \(x\). That hyperplane spans the residue vector space, so the \(F\)-images span it too. The odd-prime calculation and this dyadic calculation give \(M_u=2L\), of index \(2^N\).

These formulas acquire actual bases by Hermite reduction of \([u,2I]\), or directly by \(2I\). The residue arguments prove equality; the algorithm does not enumerate finite-field points or factor a large index.

## 4. Why the protected tag is primitive in that lattice

Fix a protected word \(x\), with \(b(x)=1\), and put \(c=q(x)\), \(y=2x-cu\). At an odd prime, if \(y\) vanished modulo \(p\), then \(2x=cu\). Pairing with \(u\) gives \(ac=2\), and taking norms gives \(ac^2=4c\). These equations force \(c=0\), contradicting \(ac=2\). Thus no odd prime divides \(y\) in \(M_u\).

For odd \(L\), the anchor has odd \(a\). If \(c\) is odd, \(y\equiv u\ne0\pmod2\), so \(y\notin2M_u\). If \(c\) is even, \(y/2=x-(c/2)u\) lies in the original lattice. Its membership in \(M_u=\mathbb Zu+2L\) would put \(x\bmod2\) in the span of \(u\). The zero case contradicts \(b(x)=1\); the other case contradicts the different parities of \(q(x)\) and \(q(u)\). Thus \(\!y\notin2M_u\) here as well.

For even \(L\), use its actual basis \(2L\). The corresponding coordinate vector is \(y/2=x-(c/2)u\). If it vanished modulo two, pairing with \(u\) would give \(1=(c/2)a=0\pmod2\). It is therefore primitive. Combining all primes proves the asserted actual-module primitivity. In particular, an ambient factor of two in \(y\) is harmless when the whole value lattice is \(2L\).

## 5. A complete original reader and its elementary cost

Suppose a positive rational bilinear form \(H\) on the output space has integral pairings on an actual basis of \(M_u\). This integrality is an exact matrix-entry condition. Suppose further that a protected tag \(y=\Psi_u(x_*)\), for an original minimum \(x_*\), has \(H[y]=1\). The proved ordinary integral algorithm lists all units on its completeness event. Every output is valid even off that event. An integral positive lattice of rank \(N\) has at most \(2N\) units: distinct unit lines are orthogonal, because their integral inner products have absolute value strictly less than one.

For every nonzero unit output \(z\), compute
\[
 L_z=L\cap\operatorname{span}_{\mathbb Q}\{u,z\}.
 \tag{10}
\]
Clearing denominators and integer normal forms acquire this saturated original sublattice, of rank one or two. No assertion that \(z\) is a genuine suspension value is needed. Restrict the ORIGINAL Gram \(G\) and return a shortest nonzero word of \(L_z\). Every such output is a valid original word. For the protected output \(z=y\), equation (4) puts \(x_*\) in \(L_z\), so its shortest word has exactly the original minimum energy.

Here is a complete rank-two algorithm, including its bit bound. Given a rational positive Gram on an integer basis \((r,s)\), order the basis so that \(U=\|r\|^2\le\|s\|^2\). Replace \(s\) by \(s-kr\), where \(k\) is a nearest integer to \(\langle r,s\rangle/U\). If its new squared norm is less than \(U\), swap the two basis vectors and repeat; otherwise stop. All operations are rational and unimodular. At termination,
\[
 \|r\|\le\|s\|,\qquad |\langle r,s\rangle|\le\|r\|^2/2.
 \tag{11}
\]
To see that \(r\) is shortest, write a word as \(ar+bs\). For \(|b|\ge2\), its component perpendicular to \(r\) alone has squared norm at least \(4(\|s\|^2-\|r\|^2/4)\ge3\|r\|^2\). For \(b=\pm1\), the nearest integer \(a\) is zero, with possible ties at the endpoints of (11), so its norm is at least \(\|s\|\). For \(b=0\), a nonzero word has norm at least \(\|r\|\). This proves exact shortest-word recovery.

For termination, consider a swap after size reduction, and write \(V<U\) for the new shorter squared norm. The old/new pairing has absolute value at most \(U/2\). If \(V>U/2\), the next reduction coefficient is zero or \(\pm1\). In the latter case the reduced old vector has squared norm at least \(U+V-U=V\); in the former it remains longer. Hence there is no next swap. Every swap followed by another therefore at least halves the shorter squared norm. Clear the input Gram denominator to an integral positive Gram. Every nonzero squared norm is then at least one, so the number of swaps is logarithmic in the initial squared-norm bound, apart from a final swap. Size reduction never increases either basis norm. Coordinate bounds from the fixed inverse input Gram therefore keep every intermediate basis vector at polynomial bit height. Nearest-integer arithmetic has polynomial bit cost, giving a polynomial-time exact rank-two algorithm. Rank one is immediate.

The same bounds, together with exact integer normal forms, charge (10), every false unit output, and the final comparison of original energies. No nonlinear inversion, unknown grade or special-function root computation appears in this reader.

## 6. The exact remaining metric condition

Primitivity implies that each protected \(y\) can be completed to an integer basis of \(M_u\). Declaring that basis orthonormal would give an integral unimodular metric making \(y\) a unit. This is target-dependent existence: the construction knows neither \(y\) nor that completion.

A sufficient effective condition is the following. From the original input and acquired anchors, construct a finite portfolio of positive metrics \(H_{u,j}\), each verified integral on the exact \(M_u\). Charge their number, construction and written heights within the desired quasipolynomial budget. Prove that for at least one original minimum \(x_*\), some portfolio member satisfies
\[
 \langle u,x_*\rangle=1,\qquad H_{u,j}[\Psi_u(x_*)]=1.
 \tag{12}
\]
Then run unit listing for the entire portfolio, allocate the remaining failure budget across all calls, apply (10) to every output, and compare original energies. On the joint completeness event the least result is the original minimum. An empty or unsuccessful portfolio does not certify that the input has no short words. The anchor theorem proves the first part of (12) simultaneously for all minima; it does not prove the metric part.

The ordinary quantum dimension is \(N\), rather than the number of all quadratic monomials. Its dependence is \(N^{O(\log N+\log\log(4N))}\), with polynomial dependence on the written metric/advice heights and failure logarithms. The bank size is \(\exp(O(\log^2(2N)))\); multiplying these costs remains quasipolynomial. An additional metric portfolio must be paid separately, with a fixed polynomial exponent on original input height. The canonical norm identity (3) alone does not verify bilinear integrality or condition (12).

There is a precise limitation on one tempting portfolio. For an original minimum of grade \(c\ge2\), let \(a=q(u)\ge c\), and consider only axial forms \(H=sG+t(Gu)(Gu)^t\). Positivity requires \(s>0\) and \(\delta=s+ta>0\). On a protected tag,
\[
 H[y]=Xs+Y\delta,\quad X=4(c-1/a),\quad Y=(ac-2)^2/a.
\]
Under \(H[y]\le1\), maximization of \(s^{N-1}\delta\) gives a determinant at most \(((N-1)/N)^{N-1}/(NX^{N-1}Y)\). Multiplying by the square of the exact index in (2), the actual-basis determinant is at most
\[
 \frac{4}{N(c-1/a)^{N-1}Y}<1,
\]
because \(c-1/a\ge3/2\) and \(Y\ge ac^2/4\ge2\). A positive integral Gram has positive integer determinant. Thus this particular axial family cannot supply (12) at those grades. General anisotropic metrics and other acquired families remain outside this calculation.

## 7. Higher-degree relatives and source scope

The [Chebyshev suspension companion](../../research-audits/global-unconditional-audit-2026-12-06/CHEBYSHEV_SUSPENSION_VALUES_AND_ORIGINAL_TWO_PLANE_READOUT.md) defines \(\Psi_1=x\), \(\Psi_2=2bx-qu\), and \(\Psi_{h+1}=2b\Psi_h-aq\Psi_{h-1}\). It proves \(q(\Psi_h)=a^{h-1}q(x)^h\), acquires the whole actual module using only \(O(Nh^2)\) special quadratic-argument features, and gives a two-plane reader for odd \(h\) not divisible by three. Numerical degree and coefficient heights are explicitly charged. The [even-unimodular companion](../../research-audits/global-unconditional-audit-2026-12-06/EVEN_UNIMODULAR_CHEBYSHEV_SUSPENSION_VALUE_LATTICES.md) proves its exact value lattice \(2^{h-1}L\) and the corresponding primitive-tag criterion. These higher-degree results are additional companions; the complete quadratic bank proof above does not depend on them.

The [sparse-anchor theorem](../../research-audits/global-unconditional-audit-2026-12-06/SPARSE_BEZOUT_ANCHORS_AND_PRIMITIVE_QUADRATIC_SUSPENSION_TAGS.md) records the same uniform bank and module result. The manuscript's earlier chapters prove the quantum short-dual and unit-listing operations used here. Exact rational arithmetic and integer normal forms are the standard classical foundations. The chapter proves a uniform primitive tag supplier and a paid original reader on ordinary integral unimodular inputs; unrestricted successful metric supply, and therefore unrestricted exact SVP, remains unproved.
