# Reading a relation in several Frobenius powers by nonsingular lifting

Alexander Kolpakov

A relation in two independent Frobenius directions admits an unconditional finite-field readout in \(2^{O(\sqrt n\log n)}\operatorname{poly}(\beta)\) time for fixed directions and degree. It recovers **all** possible residue roots. An average over directions, nonsingularity promise and a zero-dimensionality promise on the translated equations are unnecessary. More generally the bound is \(2^{O(n^{1-1/r}\log n)}\operatorname{poly}(\beta)\) for a fixed box in \(r\ge2\) fixed rational prime directions in the same cyclic half of the dyadic Galois group. The exponent follows from elementary simultaneous approximation. This sharpens the common-prime readout in the earlier affine-ball theorem; acquisition of the vanishing equation and lifting its roots to individual physical words retain their own hypotheses and costs. [Affine-ball interpolation and original word recovery](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md) · [Physical conjugate relations](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md)

## The finite-field calculation

Let \(k=\mathbb F_{\ell^m}\) for a prime \(\ell\), \(\phi(y)=y^\ell\), and let \(F\) be a nonzero polynomial over \(k\) of total degree \(D<\ell\). A Laurent equation on units may first be multiplied by a monomial to clear all negative exponents, charging the resulting degree. The desired readout is all \(y\in k\) satisfying
\[
                  F(\phi^{a_1}y,\ldots,\phi^{a_s}y)=0.
\]
Remove inactive slots and combine any *identical* automorphism slots first; if the resulting polynomial is zero it supplies no information. Given \(m=hM\), suppose the active positions admit
\[
        a_i\equiv c_iM+w_i\pmod m,\qquad c_i\in\mathbb Z/h,\qquad
        \max w_i-\min w_i=W ,
\]
where the \(w_i\) are distinct **modulo \(M\)**. It suffices to know the positions, the signed lifts \(w_i\), and \(h\). The algorithm has bounded-error or expected time
\[
    (2+D\ell^W)^{O(h)}\operatorname{poly}(m,s,D,\log\ell,\text{written size of }F).
                                                        \tag{1}
\]
Finite-field univariate factorization is the randomized part. The implicit exponent on the original input height is absolute.

At each stage choose the active slot \(i_0\) with least \(w_i\) and put \(v_i=w_i-w_{i_0}\), \(Y_j=\phi^{w_{i_0}+jM} y\) for \(j\in\mathbb Z/h\). Frobenius exponents, including negative ones, are read modulo \(m\). Form the \(h\) equations
\[
 G_j(Y)=F^{\phi^{jM}}\big( Y_{j+c_1}^{\ell^{v_1}},
               \ldots,Y_{j+c_s}^{\ell^{v_s}}\big)=0 .
\]
Here the superscript acts on coefficients. Their degrees are at most \(d'=D\ell^W\). In row \(j\) of the Jacobian, the only possible nonzero entry is in column \(j+c_{i_0}\). The reason is that every other occurrence is an \(\ell\)-th power in characteristic \(\ell\). On a physical tuple these entries are exactly the \(h\) Frobenius translates of the evaluated partial \(F_{i_0}\). If it is nonzero, that tuple is a simple isolated solution, including in a system that has positive-dimensional components elsewhere. The next paragraph extracts every such \(Y_0\). Undo \(\phi^{w_{i_0}}\) to obtain \(y\).

If the partial evaluates to zero, the same \(y\) satisfies the new polynomial \(F_{i_0}\). This is a nonzero formal polynomial because that slot was active and its degree is below \(\ell\). Repeat the simple-root extraction on the partial, removing inactive variables and resetting the least offset. Stop on a nonzero constant. Total degree drops strictly along this single deterministic chain. Every original physical residue appears in at least one extraction, and all candidates are verified against the original equation. No factor choice, singular-locus decomposition or guess about the input word is involved.

For completeness, the substitution above preserves distinct monomials of any one row: exponents in a common \(Y_j\) occupy distinct base-\(\ell\) digit positions and each digit is \(<\ell\). Distinct offsets at the minimum ensure the Jacobian assertion, even when other slots use the same variable. If two different slots have equal offsets modulo \(M\), the separated-offset theorem need not apply to that choice of \(h\). The choice \(h=1\) always separates genuinely distinct original positions, at the cost of its full measured width.

## Extracting simple points even in a positive-dimensional special fiber

Over \(k(t)\) deform the equations to \(G_j+tY_j^{L}\) with \(L=d'+1\). In a total-degree monomial order the leading monomials are \(Y_j^L\). Since they are pairwise coprime, the deformed equations form a Gröbner basis after division by \(t\), with quotient basis \(Y^a,\ 0\le a_j<L\). Form the multiplication matrix of \(Y_0\) and its characteristic polynomial \(C(t,Z)\). Its entries and characteristic coefficients are polynomials in \(t^{-1}\). Let \(b\) be the largest exponent of \(t^{-1}\) present in \(C\); then \(P(Z)=(t^b C(t,Z))|_{t=0}\) is nonzero and has degree at most \(L^h\).

Every simple solution of the undeformed equations over \(k\) lifts to a formal tuple in \(k[[t]]\). At each order the same invertible Jacobian determines the next coefficient. Cayley–Hamilton on the generic quotient gives \(C(t,Y_0(t))=0\) in \(k((t))\). Multiplication by \(t^b\) and specialization prove \(P(Y_0(0))=0\). A constant \(P\) is allowed when there are no simple points. Repeated univariate roots, including inseparable factors, pose no problem: compute \(\gcd(P,Z^{\ell^m}-Z)\) by modular powering, factor the squarefree result over \(k\), and verify the returned elements. No computation over an infinite extension is needed.

For the multiplication matrix it suffices to reduce monomials of total degree at most \(h(L-1)+1\). Each replacement of \(Y_j^L\) lowers total degree and contributes one \(t^{-1}\). Dynamic normal-form computation thus visits at most \(\binom{hL+1}{h}=(O(L))^{O(h)}\) monomials, with \(t^{-1}\)-degrees at most \(hL+1\). Fraction-free determinant or division-free characteristic polynomial arithmetic in the \(L^h\times L^h\) matrix is polynomial in that size and in the resulting univariate degrees. This proves (1) without invoking a regularity bound for an arbitrary undisturbed ideal.

## Reading two or more fixed rational directions

For concreteness take \(K=\mathbb Q(\zeta_{2n})\), \(n\) dyadic, \(m=n/2\), and a fixed box of products of \(r\) distinct primes \(p_i\equiv1\bmod4\) to fixed nonnegative powers. Write \(\sigma_0:\zeta\mapsto\zeta^5\), which generates the order-\(m\) subgroup. Compute \(p_i=5^{b_i}\bmod 2n\) by listing its powers. Distinct fixed rational products label distinct slots for sufficiently large \(n\). A common fixed factor \(c=\gcd(m,b_1,\ldots,b_r)\) is bounded independently of \(n\), since \(v_2(5^b-1)=2+v_2(b)\) and each \(p_i\ne1\) is fixed. Replace the full cyclic generator by an odd power so that, after division by \(c\), the first direction has exponent \(1\) modulo \(m'=m/c\). Reorder directions to choose one of least valuation. Write the normalized exponents as \(1,b'_2,\ldots,b'_r\).

Choose \(L_0=\lceil (m')^{1/r}\rceil\). Partition the \((r-1)\)-dimensional residue box for \((b'_2,\ldots,b'_r)\) into \(L_0^{r-1}\) boxes of side \(\lceil m'/L_0\rceil\). Among the first \(L_0^{r-1}+1\) multiples, two occupy one box. Subtracting them gives \(1\le t\le L_0^{r-1}\) and signed lifts \(r_i\equiv t b'_i\bmod m'\) of size \(O((m')^{1-1/r})\), including \(r_1=t\). At fixed \(r\), for large enough \(m\) this \(t\) is below \(m'\). Put \(h=\gcd(t,m')\) and \(u=t/h\), an odd integer. Then \(h\le O(m^{1-1/r})\). In the full group, with its chosen generator \(\sigma\), prescribe a readout prime \(\ell\) acting as \(\sigma^{u^{-1}\bmod m}\); it has residue degree \(m\). It may be chosen larger than \(D\) and the fixed physical lifting threshold, of polynomial numerical size in \(n\), by a lifted progression and Linnik's theorem. [Choice of readout prime and local generators](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md#a-common-prime-for-reading-all-the-conjugates)

For a prime direction \(i\) the Frobenius position is \(u c b'_i\bmod m\). Modulo \(M=m/h\) it has the signed representative \(c r_i/h\). Add these representatives with the fixed box multiplicities to obtain the \(w_i\) for each slot. The result satisfies \(hW=O(m^{1-1/r})\). For two distinct slots their exponent difference in the full group has bounded 2-adic valuation, independently of \(n\): the corresponding fixed unequal positive rational products \(P,Q\) satisfy \(v_2(P/Q-1)=2+v_2(b_P-b_Q)\). Multiplying by the odd \(u\) preserves this valuation. As \(M\gg m^{1/r}\), the positions are distinct modulo \(M\) in all sufficiently large degrees. Finitely many smaller fields may be charged to the fixed-parameter bound. The same argument works in any specified cyclic Frobenius group with the displayed separated-position and bounded-index hypotheses. Formula (1) now gives the stated \(2^{O(n^{1-1/r}\log n)}\) time.

Take the actual annihilator for the affine ball at a fixed cap-to-determinant ratio from the previous interpolation theorem. At the reading prime use a local generator and its conjugates, and normalize the polynomial by a coefficient of least local valuation; this gives the required nonzero residue polynomial. Its roots yield the actual cosets modulo the reading prime ideal, which has norm \(\ell^{n/2}\). The existing degree-one interpolation on each such coset returns at most one candidate or rejects, with the exact original membership and metric check. All rejected branches are included in the price. The same substitution can be used for a known cofactor-box or projective relation when its separate last-step readout is available. A general word problem self-supplies such a relation only within the relevant acquisition theorem. [Rank-one physical coset readout](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md#a-single-chain-for-the-affine-3gi2-ball)

## Quasipolynomial range and its arithmetic limit

For arbitrary measured slots, (1) is strict quasipolynomial in \(n\) when
\[
   h\log(2D)+hW\log\ell=O(\log^2 n)
\]
and the input, the residue field operations and the remaining physical lift have the stated costs. One may try every divisor \(h\mid m\) and any prescribed or polynomially enumerable odd Frobenius gauge, using only cases that meet the measured budget. A genuine rank-one set of rational directions, such as bounded powers of one fixed full-order Frobenius up to bounded index, has a constant-width readout on the whole dyadic tower.

For two fixed multiplicatively independent rational directions there is **no infinite subsequence of dyadic degrees** with this measured polylogarithmic width for their full two-direction box. To see this, measure the base offsets relative to the identity slot. If a candidate \(h,u\) works, the nonzero pair \(r_1,r_2\) of signed offsets multiplied by \(h\) has \(|r_i|\le hW\) and \(r_i\equiv hu b_i\bmod m\), with \(u\) a unit and \(b_i\) exponents of the two directions. They cannot both vanish when the slots separate modulo \(m/h\). Eliminating \(hu\) yields \(p_1^{r_2}p_2^{-r_1}=1\bmod 2n\). The rational number on the left is not literally one by multiplicative independence. The fixed rational two-logarithm bound of Yu therefore gives \(hW\ge c_1 n^{c_2}\) for positive constants depending on the primes. The statement concerns the displayed dense-deformation cost certificate. It does not lower-bound all readouts or rule out smaller costs after discovering extra algebraic relations. [Yu, linear forms in \(p\)-adic logarithms II](https://www.numdam.org/item/CM_1990__74_1_15_0.pdf) · [Application to the dyadic exponents](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md#a-common-prime-for-reading-all-the-conjugates)

## Two small checks

Take \(h=M=2\), \(\ell=3\), and slots \(0,3\). For \(F(X,Z)=(X-1)(Z-1)\) the folded equations are \((Y_0-1)(Y_1^3-1)=0\) and \((Y_1-1)(Y_0^3-1)=0\). Their entire common zero set contains both coordinate lines \(Y_0=1\), \(Y_1=1\); the only physical residue in \(\mathbb F_{3^4}\) is \(1\). Differentiation first gives \(Z-1\), which returns that residue after the least active offset is reset.

For a longer list take \(m=8,h=2,\ell=3\), slots \(0,1,6\), and \(F=(X+Y+Z)^2\). Every physical solution is singular at the first stage. In \(\mathbb F_{3^8}\) the next stage is the linearized equation \(y+y^3+y^{3^6}=0\). In a normal basis the kernel dimension is the degree of \(\gcd(1+T+T^6,T^8-1)=T^3+T^2+1\) over \(\mathbb F_3\), giving exactly 27 residues. Here the folded differential is already invertible after the one derivative. These examples check distinct projections on a singular locus and the rebasing of a surviving slot.

## A polynomial readout on distant slots with small-field coefficients

Here \(\ell\equiv5\bmod8\) acts as a generator of the standard cyclic half. Take a fixed set of distinct positive rational slot labels \(P_i\equiv1\bmod4\) that are odd units at 2, interpreted modulo \(2n\). Fractions are allowed with odd denominators. Their Frobenius positions \(a_i\bmod m\) are defined by \(P_i\equiv\ell^{a_i}\bmod 2n\); all the large-degree arguments below also apply to the resulting measured positions. Let \(k_e=\mathbb F_{\ell^e}\subseteq k\), \(e\mid m\). Start with an acquired affine additive relation
\[
                  c+\sum_i b_i\phi^{a_i}y=0,\qquad b_i\in k_e .
\]
The constant \(c\) may be anywhere in \(k\). Linear algebra over \(\mathbb F_\ell\) directly gives an empty fiber or one solution and a basis of the kernel. The following estimate bounds the number of actual candidates, even when the dense folded width is large.

For \(e=1\), in a normal basis its kernel dimension is the degree of \(\gcd(\sum_i b_i T^{a_i},T^m-1)\). Put \(v=\max_{i\ne j}v_2(a_i-a_j)\) on the active distinct slots; a single active term is invertible. For \(j>2\), the minimal polynomial over \(\mathbb F_\ell\) of a primitive \(2^j\)-th root is \(T^{2^{j-2}}-\xi\) with \(\xi\) of order four. The order of \(\ell\) modulo \(2^j\) is \(2^{j-2}\). When \(j>v+2\), the monomials have distinct residues modulo this degree, precluding divisibility. Hence the kernel dimension is at most \(2^{v+2}\). For fixed distinct rational labels, \(v\) is bounded independently of \(n\) by the valuations of their ratios minus one.

Here is the extension to \(k_e\). Choose representatives \(0\le a_i<m\), put \(\psi=\phi^e\), and apply \(\phi^j\), \(0\le j<e\), to the homogeneous equation. In the variables \(Z_r=\phi^r y,\ r<e\), the resulting matrix \(A(T)\) over \(k_e[T]\) has a contribution
\[
       (\phi^j b_i)\,T^{\lfloor(j+a_i)/e\rfloor}
            \quad\text{in column }(j+a_i)\bmod e\text{ of row }j .
\]
Substitution \(T=\psi\) commutes with every coefficient. Consequently \(P(\psi)y=0\) for \(P=\det A\), by the ordinary adjugate identity. From the normal basis of \(k/k_e\) it follows that
\[
 \dim_{\mathbb F_\ell}\ker\Big(\sum b_i\phi^{a_i}\Big)
     \le e\,\deg\gcd(P(T),T^{m/e}-1).
\]
One may use this exact upper bound, or compute the actual kernel size directly in the original \(m\)-dimensional linear system.

For a uniform estimate assume \(e\) fixed and choose the numerically largest active rational label \(P_*\). The determinant term selecting this slot in every row is a permutation term with nonzero coefficient and exponent \(a_*\). Every other term has exponent \(\sum_{j<e}a_{i_j}/e\), since the column indices permute \(0,\ldots,e-1\). Its corresponding rational product \(\prod_jP_{i_j}\) is strictly smaller than \(P_*^e\). For sufficiently large \(m\), every difference \(e a_*-\sum_j a_{i_j}\) at a competing term has 2-adic valuation bounded by a constant \(v_e\) independent of \(n,\ell\): apply \(v_2(\ell^s-1)=2+v_2(s)\) to the congruence with \(P_*^e/\prod P_{i_j}\). Include among the comparisons all tuples except the repeated largest slot, even tuples absent from the determinant. With one active term no comparison is necessary. In particular the extreme term survives.

The coefficient field contains all \(2^{2+v_2(e)}\)-th roots of unity. At order \(2^j\) above that threshold the minimal polynomial is a binomial of degree \(2^{j-2-v_2(e)}\). For \(j>2+v_e\) the extremal determinant exponent is distinct from every competing exponent modulo that degree, since division of the exponent difference by \(e\) subtracts \(v_2(e)\). To cover also the smaller root orders, the resulting kernel dimension bound is
\[
                e\,2^{\,2+\max(v_e,v_2(e))}.
\]
Thus fixed \(e\), fixed rational slots and polynomial numerical \(\ell\) give a polynomial-size *complete* list, regardless of the separation in the full Frobenius gauge. The algorithm for the list is ordinary linear algebra and enumeration of the resulting affine fiber. The determinant proof gives a sufficient reason for that operation to be affordable. If \(e\) grows, the measured nullity \(t\) always gives cost \(\ell^t\operatorname{poly}(\beta,n)\). At fixed rational prime directions Yu's bound on the nontrivial rational products further gives \(v_e=O(\log(2e))\) whenever \(m\) exceeds the resulting power of \(e\); the constants depend on the fixed rational labels. This covers sufficiently small fixed powers of \(\log n\) for \(e\) in strict quasipolynomial time.

There is also a nonlinear case on the **same** distant slots. Let \(A(y),B(y)\) be affine additive forms with coefficients in \(k_e\), linearly independent as formal affine polynomials in the slots. Let \(\Phi=\phi^a\), \(g=\gcd(m,a)\), and suppose the normalized residue relation has the form
\[
       \Phi(A)(c_0 A+d_0 B)-\Phi(B)(a_0 A+b_0 B)=0,\qquad
       M_0=\begin{pmatrix}a_0&b_0\\c_0&d_0\end{pmatrix}\in\mathrm{GL}_2(k_e).
\]
Include the conjugated slots occurring on the left in the original input equation. At a common zero of \(A,B\), price the fiber of one nonconstant form, or discard it if one of the forms is a nonzero constant. Away from those zeros the projective point \(z=[A:B]\) satisfies \(\Phi z=M_0 z\). Iterating the equality \(j\le m/g\) times with \(ja\equiv g\bmod m\) gives \(\phi^g z=M_j z\) with explicitly multiplied conjugate matrices. Its homogeneous equation on \(\mathbb P^1\) has at most \(\ell^g+1\) roots. They can be listed by one univariate factorization and the separate infinity test, then checked against the original equation. When \(\Phi\) is the identity use \(j=1,\ g=m\), with the same deliberately numerical bound.

Every true \(z\) lies in \(k_{\gcd(m,4eg)}\) or is infinity. Indeed set \(e_0=\gcd(a,e)\), \(u=e/e_0\). Then \(\Phi^u z=N z\) for the product \(N\) of \(u\) conjugate matrices over \(k_e\). Put \(s=\operatorname{ord}(\Phi^u|_k)\), a power of two. If \(N^s\) is nonidentity in the projective group, its fixed points have degree at most two over \(k_e\). Otherwise \(N\) has 2-power order in the projective group. The relation \(\Phi(N)=M_0NM_0^{-1}\) places the projective invariant \(\operatorname{tr}(N)^2/\det N\) in \(k_{e_0}\). For nonidentity \(N\) the two eigenvalues are distinct in odd characteristic, and their ratio and its inverse sum to this invariant minus two. Their ratio therefore has order dividing \(\ell^{e_0}-1\) or \(\ell^{e_0}+1\), whose 2-parts are at most \(4e_0\). This gives \(\Phi^{4e}z=z\), proving the subfield assertion in all cases. For finite \(z\) solve \(A-zB=0\) by the additive reader over that subfield; at infinity solve \(B=0\). Remove false and duplicate words at the end. Formal independence rules out an identically zero slope equation. With bounded \(e,g\), fixed rational slots and polynomial numerical \(\ell\), this is a full polynomial residue readout with genuine quadratic cross terms on two independent directions.

The hypotheses here concern the **actual acquired residue equation**. A matching written global relation suffices if, after local generator normalization and reduction, the displayed coefficients descend to the stated finite subfield. A named decomposition into the two forms and matrix is checked by polynomial multiplication. For the bounded-\(e\), fixed-slot assertion it is also discoverable without advice by enumerating all their coefficients in \(k_e\) and comparing polynomials up to a scalar in \(k\); the coefficient count is constant and any nonzero slot fixes that scalar. If a growing coefficient field is used, charge this enumeration or supply the decomposition. These results do not guarantee that an unrestricted interpolation module contains a linear or fractional-linear relation of this kind. When it does, the finite lists feed exactly the original affine physical lift described above.

For a physical residue-field check use \(k=\mathbb F_{5^4}\), \(\Phi(y)=y^5,\ A=y,\ B=\phi^2 y,\ M_0=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\). All four slots occur. Off zero, \(z=y/\phi^2 y\) ranges over the group of order \(26\), with \(24\) preimages per value. The gcd of \(Z^{26}-1\) and \((Z+2)Z^5-(2Z+1)\) over \(\mathbb F_5\) equals the latter monic degree-six polynomial. Thus all six slopes are attained, giving 144 nonzero solutions and the common-zero solution \(y=0\). In the earlier degree-eight singular check, direct elimination over \(\mathbb F_3\) from the differentiated folded equations gives \(Z^{81}-Z^9+Z^3-Z\), whose gcd with \(Z^{3^8}-Z\) has degree 27 as predicted.

## An arbitrary-coefficient four-slot exception

The most direct four-slot test requires **no coefficient descent**. Let \(\Phi=\phi^a,\ \Psi=\phi^b\), \(g_a=\gcd(a,m),\ g_b=\gcd(b,m)\). Given any nonzero \(2\times2\) coefficient matrix \(C\) over the full residue field \(k\), consider
\[
             (y,\Psi y)\, C\,(\Phi y,\Phi\Psi y)^t=0 .
\]
For \(y\ne0\) set \(z=y/\Psi y\). Division by \(\Psi y\,\Phi\Psi y\) gives \((z,1)C(\Phi z,1)^t=0\). If \(C\) is invertible this is the graph of a projective linear transformation over \(k\); the previous iteration lists at most \(\ell^{g_a}+1\) possible slopes. If \(C\) has rank one the equation factors into two ordinary linear equations in \(z\) or \(\Phi z\), giving at most two slopes. For each nonzero finite slope, \(y-z\Psi y=0\) is an ordinary \(\mathbb F_\ell\)-linear system. Its nonzero solutions, when present, are one multiple of \(k_{g_b}^{\times}\), since any two have \(\Psi\)-fixed ratio. Thus the entire physical residue set has size at most
\[
                    1+(\ell^{g_a}+1)(\ell^{g_b}-1).
\]
It is recovered in time polynomial in this bound and the original input. For two fixed independent rational directions of bounded index this is polynomial in \(n\). This remains true under arbitrary nonzero local scalings of the slots, which only change \(C\). The four occupied monomials are read directly from a given polynomial. On nonzero residues a common monomial factor can be discarded; if the polynomial splits into several supported factors, solve each and take the verified union. An arbitrary residue form is not asserted to have this support.

## Multihomogeneous forms and the choice of reading prime

The four-slot argument extends to arbitrary bidegrees when the reading prime is chosen for \(\Phi\). In a cyclic half of order \(m\), choose a generator \(\sigma\) for which the desired fixed rational direction \(\Phi\) is \(\sigma^c\), \(c\) its index in that cyclic half. Indeed write its exponent as \(c u\) in the original generator and change that generator by the odd unit \(u\). For a fixed nonidentity rational direction of bounded 2-adic valuation, \(c\) is bounded on the tower. Pick a reading prime acting as \(\sigma\), large enough for the degrees and the physical lift. A lifted progression has numerical size polynomial in \(n\) and a polynomial numerical degree bound. Write \(\Psi=\phi^b\) at this place and \(g_b=\gcd(b,m)\).

Suppose the nonzero normalized residue polynomial is homogeneous of degree \(d_j\) in each separate pair \((\Phi^j y,\Phi^j\Psi y)\) for \(0\le j<s\). For \(y\ne0\) divide by \(\prod_{j<s}(\Phi^j\Psi y)^{d_j}\). This gives
\[
                  f(z,z^{\ell^c},\ldots,z^{\ell^{(s-1)c}})=0,
                      \qquad z=y/\Psi y .
\]
In every block the exponent on the first variable uniquely determines that on the second, so the dehomogenized formal polynomial \(f\) is still nonzero. If \(\ell^c>\max d_j\) and \((s-1)c<m\), base-\(\ell^c\) digits keep its monomials distinct on univariate substitution. The resulting degree is at most \(D_*=\sum_{j<s}d_j\ell^{jc}\). Factor it over \(k\), try its nonzero field roots and solve \(y-z\Psi y=0\) by ordinary linear algebra. Each slope has at most \(\ell^{g_b}-1\) nonzero preimages. The original polynomial is checked on every result and at zero separately. All coefficients may be arbitrary field elements. At bounded \(s,c,g_b\) and polynomial numerical \(\ell,d_j\), this prices the complete physical residue list in polynomial time. The measured bounds \(D_*\) and \(\ell^{g_b}\) give the cost when the parameters grow. Candidate discovery, physical reconstruction and their original-height costs remain the separate steps described above.

The two-prime interpolation module on a full degree box need not have such an annihilator. In particular its gain at the vertical Frobenius prime \(p\) is lost on a fixed ordinary multidegree if one uses just the known local edge \(Y_j=X_j^p\) in each pair. Over its residue field the homogeneous basis monomials restrict injectively:
\[
 \prod_j X_j^{i_j}Y_j^{d_j-i_j}
     \ \longmapsto\ \prod_j X_j^{p d_j-(p-1)i_j}.
\]
There is no nonzero divided column using these polynomial identities within this multidegree. At the horizontal prime the projective Frobenius congruence between pairs can still be used. An acquired span may be intersected with the desired support by linear algebra; projection onto that support does not preserve vanishing.

For two fixed multiplicatively independent rational directions, the same vertical loss holds even if all actual unit residues at one common primitive cyclic place are used instead of formal independent variables. Suppose the vertical Frobenius is \(p\) with residue degree \(m\), and the bounded horizontal labels are \(\Phi^j\). The resulting exponents of a ratio monomial are \((1-p)\sum_j i_jp^{a_j}\) modulo \(p^m-1\). Distinct horizontal Frobenius positions have circular separation greater than \(\kappa\log n\) for every fixed \(\kappa\) eventually: a short separation \(t\) would yield \(p^t/\Phi^{j-j'}=1\bmod 2n\), excluded for these heights by Yu's bound. Rotate the positions around the circle so the last one has a gap of this size to the end. For polynomial numerical \(d_j\), the digit blocks for the coefficients \((p-1)i_j\) are now disjoint; all resulting exponents lie in an interval shorter than \(p^m-1\). Their characters on the units are linearly independent. For the norm-one subgroup of order \(p^{m/2}+1\) use positions modulo \(m/2\) and reverse the sign on wrapping, since \(p^{m/2}=-1\) on that subgroup. Separation still holds: a short separation modulo \(m/2\) gives the preceding congruence after squaring the rational ratio. After adding a common shift to make the signed digits nonnegative, the same digit bound applies. This statement prices the universal unit-residue information at the specified place, without assuming it describes the smaller set of globally attained words.

A different grading makes explicit the tradeoff. Under weights \((1,p)\) on \((X_j,Y_j)\), terms of common weight \(k_j\) become \(X_j^{k_j}(Y_j/X_j^p)^{i_j}\). The ratio is now \(z=\Psi y/y^p\). At the vertical prime it is one on locally normalized units, so a genuine vertical divided column survives. At a separate reading prime the residue fiber for this ratio can have \(\gcd(\ell^b-p,\ell^m-1)\) elements. For a prescribed-value phase \(u=x/\tau x\) one can instead reconstruct the actual \(z=\Psi u/u^p\) first. With \((u)/A=T/\tau T,\ T\mid\mathfrak D\), the new center is \(A_z=\Psi A/A^p\), the prescribed square is \(h_z=\Psi h_u/h_u^p\), and the denominator norm of \((z)/A_z\) is at most \((N\mathfrak D)^{p+1}\). At a large enough half-degree reading prime, the previous two-coefficient interpolation for a prescribed residue applies with this enlarged denominator bound (the constant in the prime threshold must be enlarged as well). Having the actual \(z\), the existing binomial algorithm for \(u^{p-\Psi}=1/z\) recovers all candidates; the exponent operator is invertible over \(\mathbb Q\) because \(p>1\) and \(\Psi\) has finite order. This retains a vertical congruence at the cost of raising the generic cofactor bound to the power \(p+1\). It proves no new general radius at the original cap. [Linear prescribed-value residue recovery](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md#interpolation-and-field-readout) · [Exact binomial and final phase recovery](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md)
