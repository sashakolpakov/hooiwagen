# Deterministic acquisition of complete Galois-character value modules

Alexander Kolpakov · 9 December 2026

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n\ge2$, let $O=\mathbb Z[\zeta_{2n}]$, and give a nonzero fractional ideal $I$ in an ordinary rational basis. Write $G=\operatorname{Gal}(K/\mathbb Q)$. For each of $P$ distinct nonnegative exponent vectors $a$ on $G$, put
\[
 \chi_a(x)=\prod_{\delta\in G}\delta(x)^{a_\delta},\qquad
 C_a=\prod_{\delta\in G}\delta(I)^{a_\delta},\qquad
 m=\max_a\sum_\delta a_\delta.
\]
Use $0^0=1$. In deterministic classical bit time $\operatorname{poly}(n,P,m+1,\beta)$, one obtains ordinary bases of
\[
 C=\bigoplus_a C_a,\qquad V=\operatorname{span}_O\{(\chi_a(x))_a:x\in I\},\qquad
 V^\vee=\{F\in K^P:F\cdot V\subset O\}.
\]
Here $\beta$ is the written input length and its exponent is absolute. The cost charges numerical degree. A constant column alone gives $V=O$. The algorithm gives all integer-valued coefficient combinations on the entire ideal. Acquiring a relation on a shortest word requires a separate argument.

The earlier complete value-module theorem supplies the fractional column ideals, multiplication of value coordinates, local unit filtrations, partial uniformizers and finite-length closure. It proves the same output with zero-error expected quantum polynomial cost. The changes here are a common factored denominator, deterministic local normalization and a direct computation of the residue-unit algebra suggested in the independent dialogue. [Complete value modules for sparse nonnegative multiplicative characters](../global-unconditional-audit-2026-12-06/NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md)

## A denominator independent of the ideal

Take $D=m!n^m$. Then $DC\subset V\subset C$. To see this, fix a rational prime $p$ and take a simultaneous local generator $c$ of $I$ above $p$. For any target place and any integer-valued $F$, substitute
\[
 x=c\sum_{j=0}^{n-1}t_j\zeta^j,\qquad \zeta=\zeta_{2n}.
\]
One may take $c\in I$, so the resulting polynomial takes integral values on every ordinary integer tuple. Its multivariate Newton coefficients are integral by forward differences. The polynomial has total degree at most $m$, so $m!$ clears the denominators of its ordinary coefficients because $\prod_j s_j!\mid m!$ whenever $\sum_j s_j\le m$. The independent variables $Y_\delta=\sum_j t_j\delta(\zeta)^j$ have inverse $t_j=n^{-1}\sum_\delta\delta(\zeta)^{-j}Y_\delta$. The distinct monomials in these variables have coefficients $F_a\chi_a(c)$. Hence $DF_a\chi_a(c)$ is integral locally. This proves $V^\vee\subset D^{-1}C^\vee$ at all places. Distinct monomials give full $K$-rank by the same invertible substitution and density of the ordinary integer grid. Biduality gives the asserted inclusion.

Only $p=2$ and primes $p\le m$ can divide $D$. Their exponents follow by sieving and the factorial formula. The proof uses no expanded multivariate dictionary. Sharper support-dependent denominator bounds can reduce the work for particular banks. [Sparse Galois monomial local denominators](SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md)

## Normalization and the residue-unit algebra

For \(p\mid D\), use the factorization of \(X^n+1\) over \(\mathbb F_p\) to identify all places. Deterministic Berlekamp factorization over a prime field costs polynomial in \(n,p\), and the odd \(p\) here are at most \(m\). At two the only place has uniformizer \(1-\zeta\), ramification index \(n\), and residue field \(\mathbb F_2\). The odd places are unramified with common residue degree \(f=\operatorname{ord}_{2n}(p)\) and uniformizer \(p\). For each place \(\mathfrak q\mid p\) choose an ordinary basis vector of \(I\) outside \(\mathfrak q I\), testing by HNF. Combine them by CRT coefficients in \(O\) equal to one at their designated place modulo the maximal ideal and zero at the others. The sum \(c\in I\) generates at every place above \(p\). Consequently \(\chi_a(c)\) generates \(C_a\) at each target place above \(p\).

Set \(b=e(p)v_p(D)\), with \(e(p)\) the common ramification index. In the normalized source use the finite product \(S=\prod_{\mathfrak q\mid p}O/\mathfrak q^b\). For target \(\mathfrak p\mid p\) write \(A=O/\mathfrak p^b\) and \(v(u)=(\chi_a(u)\bmod\mathfrak p^b)_a\). The \(A\)-span of all \(v(u)\) is a unital algebra under coordinatewise multiplication, since \(v(uv')=v(u)v(v')\). Every finite input tuple is attained by the local normalization of some \(x\in I\), by CRT on \(I\). The same global \(x\) supplies all its conjugated entries.

In each source factor consider its Teichmüller units, the canonical lifts of the residue multiplicative group. Partition the columns by equality of their characters on the product of the residue unit groups. At odd \(p\), for every source \(\mathfrak q\) choose one \(\delta_0\) carrying it to \(\mathfrak p\). The component of a column's character on that source is indexed by
\[
 \sum_{j=0}^{f-1} a_{\operatorname{Frob}_p^{j}\delta_0}p^j
       \pmod{p^f-1}.
\]
Indeed the decomposition group acts by the indicated Frobenius powers. Compute this tuple using the action on the cyclotomic power basis. Its modulus has \(O(n\log p)\) bits. If \(f=1\), the formula is a single exponent modulo \(p-1\). At two every column is in one class.

The algebra spanned by the Teichmüller values is exactly the space of vectors constant on each computed class. Equal residue characters have exactly equal Teichmüller values because their products are again canonical lifts. Fix a class \(i\). For every other class \(j\) there exists a Teichmüller tuple \(t\) with values \(v_i(t),v_j(t)\) distinct modulo \(\mathfrak p\). The algebra then contains
\[
       (v(t)-v_j(t)\mathbf 1)/(v_i(t)-v_j(t)).
\]
This vector is one on \(i\) and zero on \(j\). Multiplying such vectors over the other classes gives the indicator of \(i\). The algorithm inserts these literal zero-one vectors using the computed partition. It needs neither witnesses \(t\) nor a primitive residue-field generator. For a single class its indicator is \(\mathbf 1\).

## The remaining local generators and the bit bound

For each source factor use its partial uniformizer, with unit entry one in every other factor. For \(1\le j<b\) also use the units \(1+\pi^j b_i\) in that factor, again with ones elsewhere, where the \(b_i\) lift an ordinary \(\mathbb F_p\)-basis of its residue field. In each layer the quotient of consecutive principal-unit groups is the additive residue field. This holds also for \(p=2,j=1\). These generators and the Teichmüller units therefore generate the full multiplicative monoid, including zero entries, since the \(b\)-th power of a partial uniformizer vanishes in its chosen factor. When \(b=1\) the list of principal-unit generators is empty.

Start with the \(A\)-span of the class indicators. Close it under multiplication by the indicators and by all \(v(u)\) for the listed principal units and partial uniformizers. Every generated vector lies in the complete value span, by the indicator calculation and multiplicativity. Conversely the resulting module contains \(\mathbf1\) and is stable under all the monoid generator values, including every Teichmüller value since it is a linear combination of indicators. Ordinary additive normal forms, with multiplication by an \(O\)-basis included, implement the \(A\)-module operations. The ambient additive group has order \(p^{fbP}\), so there are at most \(fbP\) strict enlargements at a target. CRT or ideal normal forms perform all calculations at precision \(b\). At two use \(f=1\).

Restore the diagonal factors \(\chi_a(c)\) and take the inverse image of these local submodules inside \(C\). The normalization of a column is division inside its fractional ideal before reduction, valid even when the generator is a nonunit. For example, one can intersect the graph of multiplication by \(\chi_a(c)\) with the congruence modulo \(\mathfrak p^b C_a\) to obtain the normalized residue. The preimage is \(V\) since \(DC\subset V\) and the distinct target components are the CRT factors of \(C/DC\). Compute its bilinear dual by ordinary rational linear algebra and HNF.

The integer \(D\) has \(O(m\log(2nm))\) bits and \(b\le n\log_2 D\). The written heights of the ideal products, simultaneous generators and character values are polynomial in \(n,P,m+1,\beta\) using ordinary ideal multiplication, reduction and modular power products. Finite-ring linear algebra uses rank at most \(nP\) with polynomial bit heights throughout. This bounds all scans, including unsuccessful closure tests, by the stated deterministic polynomial. In particular the method retains strict quasipolynomial bit cost times \(\operatorname{poly}(\beta)\) whenever both \(P\) and \(m\) are bounded by \(2^{O(\log^2 n)}\).

## A second deterministic residue-unit implementation

An explicit short list of field elements also works. For \(k=\mathbb F_p[T]/(F)\) with \(F\) irreducible of degree \(f\), let \(j\) be the least integer with \(p^{j/2}\ge2f+2\). Enumerate all monic polynomials of degree at most \(j\) with nonzero residue. There are fewer than \(2p(2f+2)^2\) before removing zeros. If their residues generated a proper subgroup, a nontrivial multiplicative character \(\chi\) would be one on every retained element. Its degree-\(j\) von Mangoldt sum would then equal \(p^j-f\mathbf 1_{f\mid j}\), by the polynomial Euler product and the omitted powers of \(F\). This exceeds \((f-1)p^{j/2}\), contrary to the finite-field Dirichlet character estimate. The trivial group \(\mathbb F_2^\times\) needs no generators. The proof covers \(f=1\) as well. Any lifts of the retained generators work together with the principal-unit layers. This provides a second algorithm at the same polynomial cost because \(p\le\max(2,m)\). [Daqing Wan, *Generators and irreducible polynomials over finite fields*, Theorem 2.1(i)](https://doi.org/10.1090/S0025-5718-97-00835-1)

## Actual words generating the entire module

One can also output a polynomial-size list of actual \(x\in I\) whose value vectors generate \(V\). This supplies original inputs for the generators, with the same deterministic bit bound. The following calibration keeps all possible exceptional primes small.

Number an ordinary basis of \(I\) as \(b_0,\ldots,b_{n-1}\), and put \(c(s)=\sum_i s^i b_i\). Form the values on the written words
\[
 c(s)(t+\zeta)^j,\qquad 0\le s\le n^2,\qquad
 0\le t\le m\binom{P}{2},\qquad 0\le j<P .
\]
Call their \(O\)-span \(E_0\). At a given rational prime \(p>n^2\), divide the coefficients of \(c(s)\) by a local generator of \(I\) at each place above \(p\). Each residue polynomial is nonzero since the \(b_i\) generate \(I\) there. Together they rule out at most \(n(n-1)\) elements of \(\mathbb F_p\). One of the listed \(s\) therefore gives a simultaneous local generator.

Fix any target place over odd \(p\). The \(n\) conjugates \(\delta(\zeta)\) have distinct reductions since \(X^n+1\) is separable there. Consequently the residue polynomials \(\prod_{\delta}(T+\delta(\zeta))^{a_\delta}\) are distinct by unique factorization, even when their degrees differ. At most \(m\binom P2\) values of \(t\) give a collision. If \(p>m\binom P2\), one listed \(t\) yields distinct nodes at this target. For these \(s,t\), the powers indexed by \(j\) form a Vandermonde matrix with unit determinant after scaling columns by \(\chi_a(c(s))\). Thus
\[
 E_{0,\mathfrak p}=C_{\mathfrak p}\quad\text{above every }
 p>\max(2,n^2,m\binom P2).
\]
The \(t\) may differ between target places. The entire displayed bank is included once.

Compute \(M=[C:E_0]\) by HNF. The preceding local equality proves full rank and makes trial division through the displayed bound a complete factorization. At each \(p\mid M\), use the finite source modulo \(p^{v_p(M)}\) and process every target factor. This precision suffices since \(M C\subset E_0\). Use actual residue-unit generators from the preceding section together with principal units and partial uniformizers. Start with the source tuple \(1\). Multiply each retained tuple by each source generator and retain the resulting tuple if its value is outside the current \(A\)-span. Each tuple is kept as a reduced finite-ring element. Processing all outgoing products of every retained tuple gives the entire span, since at termination the module contains \(\mathbf 1\) and is stable under all generator multiplications. The number of retained tuples is at most one plus the additive composition length. This also bounds the number of unsuccessful tests by the product of that bound and the polynomial generator count.

For each retained tuple, CRT gives an ordinary integral \(u\) with those residues at all source factors. Return the actual word \(cu\), using the simultaneous generator \(c\in I\) for this prime. Its value has the recorded normalized reduction. Together with the calibration words these global values span \(V\) at every target above \(M\), since their span contains \(MC\). At all remaining primes the calibration already spans \(C\). Local equality proves global equality.

All sample indices have polynomial size in the numerical parameters. The exponent \(j<P\) bounds the written coefficient lengths of \((t+\zeta)^j\) by \(O(P\log(2+t))\) via its coefficient \(1\)-norm. Forming \(c(s)\) adds \(O(n\log(2n))\) bits to the common-denominator basis description. Evaluating the characters multiplies these height bounds by at most a polynomial in \(m,n\). Hadamard applied to the resulting calibration matrix bounds \(\log M\) polynomially in \(n,P,m+1,\beta\). A representative modulo \(p^{v_p(M)}O\) may be centered in the ordinary power basis, so its coefficients have at most \(1+\log_2 M\) bits. This accounts for the actual output heights even when a retained tuple was reached by a long product. When \(M=1\) the calibration list suffices.
