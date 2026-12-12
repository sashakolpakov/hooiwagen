# Selecting both factors from a positive signed product price

Let \(O_t\) be the unramified degree-\(f\) extension of \(\mathbb Z/3^t\), let \(k=\mathbb F_Q\), \(Q=3^f\), and put \(M=3^t\). Write \(\psi_j(z)=\exp(2\pi i\operatorname{Tr}(z)/3^j)\). The input to the selection step is a real signed sum on physical fibers, written as
\[
 F(u,v)=\sum_{i=1}^L c_i\psi_t(a_i u+b_i v).
\]
The affine translation phases belong in the coefficients. The character inventory can be constructed from the original lattice, its box and its polynomial mark. Each \(F(u,v)\) is the total of that mark on the records with those two readings. For example, on integral energies \(E\) the mark \((1-(E-e)^2)P^2\) can be positive only on grade \(e\). [Construction and bit cost of the character inventory](TERNARY_PRODUCT_FIBERS.md)

**Selection theorem.** In the following circumstances one can find \(u,v\) with \(F(u,v)>0\).

* The signed total is positive on the full unit-by-unit chart. Neither \(uv\bmod3\) nor \(u\bmod3\) is supplied.
* A nonzero \(h_0\in k\) and an arbitrary unit lift \(H\) of \(h_0\) are supplied. The signed total is positive on \(uv=Hw^2\) with \(w\) in a specified additive affine coset inside \(1+3O_t\). The same conclusion holds for a written window for which additive-character sums on every ternary prefix intersection can be priced, with these costs charged.

* A unit \(H\) and an affine additive coset \(W\subset O_t\) are supplied. The positive signed total is on the distinct products \(H(W\cap O_t^\times)^2\). The cost also depends polynomially on the index \(I=[k:(\bar W-\bar W)]\) of the directions of its residue-field projection. This case permits an unknown first product digit under a proper higher-digit condition.

The selection is Las Vegas on a positive chart. In the first two cases, for \(Q\ge256(L+1)^2\), the expected number of tests of named residue-field values is \(O(L+1)\). A scan of the smaller fields uses \(O((L+1)^2)\) tests. There are \(O(ft)\) subsequent ternary refinements. Each test or refinement uses polynomially many operations in the written inventory, \(f,t\) and its exact coefficient representation. In particular, exact cyclotomic arithmetic of degree \(O(3^t)\) is affordable for polylogarithmic \(t\). There is no enumeration with cost \(3^f\) on large residue fields. Each starting chart's signed total can also be calculated by the formulas below before selection. A nonpositive total supplies no conclusion about occupancy. The zero-product chart has different geometry.

In the native lattice, \(u=x\bmod\mathfrak q^t\) and \(v=\bar x\bmod\mathfrak q^t\) together determine \(x\bmod MR\). For \(M>2\sqrt B\), every physical coefficient of a word through energy \(B\) is recovered by centered reduction after CRT. Positivity of the indicated mark at the terminal pair therefore returns a candidate at \(e\le B\), whose energy and original prime congruence are checked directly. The proof never selects a prefix of the original integral basis box.

For a word-only query with a positive price on the full unit-by-unit chart there is a simpler deterministic readout. A trit prefix in either factor is an additive affine coset \(C\); its unit part has indicator \(\mathbf1_C-\mathbf1_{C\cap3O_t}\). Each frequency therefore has a product of two elementary coset sums on a pair of prefixes. Following a positive trit at most \(2ft\) times gives both factors directly. The next argument instead chooses the rotationally invariant product before either factor and extends to the prescribed product windows above.

For the native basis box one can also finish at **any precision** \(t\) when the original polynomial mark remains available. The integral basis matrix \(U\) has determinant \(\pm p\), a unit modulo \(M\). After CRT supplies \(x\bmod M\), invert \(U\bmod M\) to recover every box coordinate \(z_i\bmod M\); subtract the known origin for an affine box. The remaining coordinates vary independently in integer arithmetic progressions. Bisect the index interval of each such progression, price the very same signed mark by products of univariate power sums for each of its written monomials, and retain a positive child. There are at most the sum of the coordinate bound bit lengths in binary splits, plus \(O(n)\) endpoint steps. At a singleton the mark is positive and the original word is verified. This replaces the large-\(M\) centering condition by retaining the physical mark and its written expansion cost. For a more general surjective pair of readings with nontrivial free coordinates, one can instead price the two prescribed linear pins and successive box restrictions with the affine-box method at its stated index and rank cost. [Affine box moments](COMMON_AFFINE_BOX_MOMENTS.md)

## Acquiring a product in the residue field

For \(h_0\ne0\), the high digits of both factors are free under \(uv=h_0\bmod3\). Their independent sums kill every character of conductor above one. After removing the common factor \(Q^{2(t-1)}\), the signed price as a function of \(h_0\) is a constant plus a linear combination of
\[
 K(c h_0)=\sum_{y\in k^\times}\psi_1(y+c h_0/y),\qquad c\in k^\times.
\]
For two nonzero conductor-one frequencies their product gives \(c\), by changing variables in \(y\). A single nonzero frequency contributes \(-1\). Merge equal \(c\). Each named value is an elliptic trace in characteristic three and satisfies \(|K|\le2\sqrt Q\). [Exact base-field evaluation](TERNARY_PRODUCT_FIBERS.md)

For nonzero \(c,d\), orthogonality gives
\[
 \sum_{h\ne0} K(ch)=1,\qquad
 \sum_{h\ne0}K(ch)\overline{K(dh)}
 =\begin{cases}Q(Q-1)-1&c=d,\\-Q-1&c\ne d.\end{cases}
\]
Indeed the sum on \(h\) in the second identity is \(Q\mathbf1_{c/x=d/y}-1\), and the remaining diagonal sum is over \(y=(d/c)x\). Thus for \(Q\ge256(L+1)^2\) the centered \(K(ch)/\sqrt Q\) have Gram matrix with least eigenvalue at least \(1/2\) under uniform \(h\ne0\), by the row-sum bound.

Here and below use the following elementary criterion. If the centered real price \(Z\) has \(\mathbb E Z^2\ge\|d\|_2^2/2\) and \(|Z|\le3\sqrt L\|d\|_2\), then
\[
 \Pr[Z>0]\ \ge\ \frac{\mathbb E|Z|}{2\|Z\|_\infty}
 \ \ge\ \frac{\mathbb E Z^2}{2\|Z\|_\infty^2}\ \ge\ \frac1{36L}
\]
when \(d\ne0\). The vector \(d\) contains the coefficients of the normalized centered functions. If the mean price is positive, every such sample has positive price. With all coefficients zero the positive price is constant. The pointwise Weil bound gives the required supremum estimate for the Kloosterman functions. Sampling therefore acquires \(h_0\); when \(Q<256(L+1)^2\) a complete scan is already polynomial in \(L\). This argument uses unrestricted high digits at the initial unknown \(h_0\).

## Choosing the full product

Fix \(h_0,H\). Every lift \(h\) of \(h_0\) has a unique expression \(h=Hw^2\), \(w\in1+3O_t\), by Hensel lifting. Set \(u=wy, v=wH/y\). The price of a fixed \(w\) is a sum over all unit \(y\). For a character divide its frequencies by their common power \(3^{t-r}\) to primitive \(A,B\) modulo \(3^r\). At \(r=0\) the contribution is constant. At \(r=1\) it is constant in \(w\) since \(w\equiv1\pmod3\). For \(r\ge2\), stationarity requires two units \(A,B\) and a root of \(y^2=BH/A\bmod3\). Each of at most two roots lifts to a unique \(y_*\in O_r\). Its contribution is
\[
 Q^{t-r+\lfloor r/2\rfloor}\psi_r(2wAy_*)\times
 \begin{cases}
 1&r\text{ even},\\
 \sum_{z\in k}\psi_1(\overline{wA/y_*}\,z^2)&r\text{ odd}.
 \end{cases}
\]
The Gaussian factor is constant in \(w\). This follows by expansion about the stationary root and character orthogonality on the remaining lift digits. [Stationary-phase formula](TERNARY_PRODUCT_FIBERS.md)

Thus the entire function of \(w\) is a constant plus at most \(2L\) ordinary additive characters. On an affine coset \(w_0+D\), each character sums to zero unless it is trivial on generators of \(D\); otherwise its sum is \(|D|\chi(w_0)\). Impose successive trits in an integral basis, from least significant trits within each coordinate. Every prefix is an additive coset. Smith form computes its intersection with the given window coset, including its size. Pick a positive child until all components of \(w\), hence \(h\), are known. These steps also allow a fixed product from the outset by using a singleton window.

## A higher product window with unknown residue-field product

There is also a coupled window for which the first product digit can be acquired while all its higher constraints are already in force. Fix a unit \(H\) and an additive affine coset \(W=w_0+D\subset O_t\). Suppose the signed total on the distinct products
\[
                 h\in\{Hw^2:w\in W,\ \bar w\ne0\}
\]
is positive. Put \(V=\bar W\subset k\) and \(I=[k:\bar D]\), the **residue-field index**. The selection cost is polynomial in \(I,L,3^t,f\) and written coefficient lengths, regardless of the higher index \([O_t:D]\). A positive total on the stated window is the hypothesis. For example, fixing one integral basis coordinate to a prescribed value modulo \(3^t\) costs \(I=3\) at the field-selection step. The two factors can have unrestricted individual first digits subject to this product window.

Indeed \(Hw^2=Hw'^2\) for units implies \(w'=\pm w\), since at least one of \(w-w',w+w'\) is a unit unless \(w,w'\) have the same or opposite residues, respectively, and in those two cases the other factor is a unit. Equivalently the only square roots of one in this local ring are \(1,-1\). The cosets \(W,-W\) are equal or disjoint, so a fixed multiplicity, either two or one, relates the sum on units \(w\in W\) to the stated sum on distinct products.

Write \(y=\bar w\) and \(V^\times=V\setminus\{0\}\). For \(r\ge2\) the stationary roots for \(u=ws,\ v=wH/s\) are independent of \(y\). Each even-conductor root contributes an ordinary additive character of \(w\); each odd-conductor root contributes such a character times \(\chi(y)\), where \(\chi\) is the quadratic character of \(k\), by scaling the field Gauss sum. Summing on \(D\cap3O_t\) at a fixed \(y\) kills a character nontrivial there. Every surviving character on this affine fiber descends to a constant times an ordinary additive character on \(V\). The latter is the restriction of \(\psi_1(sy)\) for some \(s\in k\). Trace duality, an additive basis and Smith form compute \(s\) and the constant. Conductor one with two units contributes \(K(cy^2)\), with \(c=\bar A\bar B\bar H\); zero frequencies contribute constants.

After constant rescaling the resulting real field price is in the span of \(1\) and at most \(L'\le 2L\) functions from the three families
\[
       \psi_1(sy),\qquad \chi(y)\psi_1(sy),\qquad
       K(cy^2)/\sqrt Q\quad(c\ne0).
\]
Combine frequencies differing by \(\bar D^\perp\) within either additive family using their constant phase on \(V\). The untwisted trivial frequency goes into the constant. Distinct \(c\) are merged only when equal.

Here are explicit estimates giving the dependence on \(I\). Extend \(\chi(0)=0\). For \(y\ne0\), changing variables in the Kloosterman sum gives
\[
 K(cy^2)=\sum_{u\ne0}\psi_1(y(u+c/u))
        =\sum_{v\in k}\chi(v^2-4c)\psi_1(yv).
\]
The second equality counts preimages of \(u+c/u=v\) and uses \(\sum_v\psi_1(yv)=0\). Extend the last expression to \(y=0\), where it is \(-1\). The estimates below concern sums on the full field, twisted by any additional additive character of frequency \(\ell\).

* For two normalized Kloosterman terms, Fourier orthogonality gives the sum of \(\chi((v^2-4c)((v-\ell)^2-4d))\) over \(v\), with the sign of \(\ell\) determined by the transform convention. The two quadratics each have two distinct roots over the algebraic closure. Their product is a square only when their root sets coincide, which forces \(\ell=0,c=d\). Otherwise the quadratic-character Weil bound gives absolute value at most \(3\sqrt Q\), including the case of one shared root. At the exceptional diagonal the sum is \(Q\) minus at most two zeros.
* Pairing a normalized Kloosterman term with an ordinary additive character gives absolute value at most \(\sqrt Q\) by the same transform. With a quadratically twisted character of total additive frequency \(s\), use the sum on \(u\) first. On \(y\ne0\) the value is a Gauss sum divided by \(\sqrt Q\) times \(\sum_{u\ne0}\chi(u(u^2-su+c))\), up to the sign of \(s\). This cubic has a simple root at zero, so its absolute character sum is at most \(2\sqrt Q\).
* Between the remaining families the sums are ordinary additive or quadratic Gauss sums. For two rows with the same twist, the additive frequencies were merged on \(V\); all surviving off-diagonal additive means on \(V\) vanish before removing zero. A row paired with the constant is covered by the same estimates.

To restrict these estimates to \(V\), expand its indicator into \(I\) additive characters, with coefficients of magnitude \(1/I\). Removing \(y=0\), if present, costs at most one per correlation under the stated extensions. Thus on \(V^\times\) each off-diagonal correlation and each nonconstant mean has magnitude at most \((3\sqrt Q+2)/(|V|-1)\) when \(|V|>1\). A normalized Kloosterman diagonal differs from one by at most \((3\sqrt Q+4)/(|V|-1)\); the other diagonals are exactly one. For \(\sqrt Q\ge128 I(L'+1)\), the row-sum bound followed by centering gives least eigenvalue at least \(1/2\). Since each normalized row has magnitude at most two, its centered sum has supremum at most \(4\sqrt{L'}\|d\|_2\). A positive signed mean therefore gives a positive \(y\) in \(O(L'+1)\) expected exact tests. At smaller \(Q\), scanning the field costs \(O(I^2(L'+1)^2)\). If needed the total mean itself can be tested from the \(I\) frequencies using the displayed transform and Gauss sums.

With this \(y\) fixed, all remaining factors \(\chi(y)\) and \(K(cy^2)\) are constants. The affine coset \(W\cap\{w:\bar w=y\}\) can now be refined by additive characters as in the fixed-product construction. This produces a positive full product, then a factor pair. No arithmetic bound on the first digit or index of a winning window for an arbitrary minimum follows from its acquisition cost.

## Choosing the first digit of a factor

For fixed \(h\), sum on \(u\equiv y\bmod3\), \(v=h/u\). Terms of conductor at least two vanish unless their reduced primitive frequencies satisfy \(\bar A y^2=\bar B\bar h\). Let \(S\) be the union of these roots, so \(|S|\le2L\). Test each member with the stationary formula retaining just the compatible root. Use it immediately if its total is positive. Otherwise the complement has positive total.

On \(k^\times\setminus S\), after removal of \(Q^{t-1}\), the function is a real constant plus at most \(L\) distinct nonconstant functions \(\psi_1(ay+b/y)\) with their coefficients. This pricing formula uses the actual fixed \(h\) in \(b\). A nontrivial frequency or the difference of two distinct frequencies sums to at most \(2\sqrt Q\) in absolute value on \(k^\times\). Removing \(S\) changes the sum by at most \(2L\). Writing \(D=Q-1-|S|\), all these means have absolute value at most \(\epsilon=(2\sqrt Q+2L)/D\). The uncentered Gram has diagonal one and off-diagonal entries of magnitude at most \(\epsilon\). Centering subtracts a rank-one matrix of norm at most \(L\epsilon^2\). Hence its least eigenvalue is at least \(1-(L-1)\epsilon-L\epsilon^2\ge1/2\) at the same threshold \(Q\ge256(L+1)^2\). The centered sum is bounded by \(2\sqrt L\|d\|_2\) pointwise. The real-price criterion selects a positive \(y\) in expected \(O(L+1)\) trials, independently of the size of the positive mean. Small \(Q\) is scanned directly.

## Choosing the remaining factor digits

Maintain \(u=u_0\bmod3^j\), \(j\ge1\), with positive total. The next digit is \(z\in k\), the coefficient of \(3^j\) relative to the chosen representative \(u_0\). The following formulas sum over all future lifts in each child. For each primitive term of conductor \(r\), write \(g(s)=As+C/s\), \(C=Bh\). Divide all child sums by their common cardinality \(Q^{t-j-1}\) when using the next three cases.

* If \(r\le j\), the value is constant.
* If \(j<r\le2j\), the term is zero unless \(3^{r-j-1}\mid g'(u_0)\). Otherwise it is \(\psi_r(g(u_0))\) times \(\psi_1(\overline{g'(u_0)/3^{r-j-1}}z)\).
* If \(r=2j+1\), it is zero unless \(3^j\mid g'(u_0)\). Otherwise it is \(\psi_r(g(u_0))\) times
  \(\psi_1(\overline{g'(u_0)/3^j}z+\overline{C/u_0^3}z^2)\).
* If \(r\ge2j+2\), only the child digits containing a stationary root modulo \(3^{j+1}\) can contribute. Each such child receives the full stationary-root contribution displayed above for fixed \(h\), taking \(w=1, H=h\), with the common normalization applied if used elsewhere.

For the second and third cases, expand at \(u_0\) and sum first on the digits at positions \(j+1\) and above. This forces the indicated divisibility of the derivative. In the third case \(3j\ge2j+1\), and the quadratic coefficient is \(C/u_0^3\). In the fourth case \(j+1\le\lfloor r/2\rfloor\); stationarity on the full ring already assigns every surviving term to a unique child.

On any affine \(\mathbb F_3\)-slice of the digit \(z\), a sum of a linear or quadratic phase is computed by restricting its trace quadratic form to that slice. Diagonalize over \(\mathbb F_3\), retaining the constant, linear and radical terms. Add the contributions of the named stationary children in the slice. The three subprices of the next trit therefore have an exact polynomial-size evaluation. Retain a positive trit. At most \(f(t-1)\) trits finish \(u\), and inversion yields \(v=h/u\).

## Complexity and outstanding hypothesis

For exact rational or cyclotomic coefficients as in the physical mark, summation and sign tests use polynomial bit complexity in \(L,3^t,f\) and the written coefficient lengths. Traces, products, Gaussian factors and multiplicative fiber sizes have bit length polynomial in these parameters. Real cyclotomic signs can be decided by exact real-algebraic arithmetic. Randomized finite-field factoring or square roots can be verified. On large fields the two residue-field sampling stages have geometric tails and can be capped at \(O((L+1)\log(1/\delta))\) tests for error probability \(\delta\). If \(L\le\exp(\mathrm{polylog}(S))\) and \(t=\mathrm{polylog}(S)\), this is quasipolynomial in the original input size \(S\), including locating the initially unknown product and factor digits on the full unit chart.

The finite replay checked all 68 Kloosterman column correlations in \(\mathbb F_3\) and \(\mathbb F_9\), and 7,353 conditional child prices against literal sums in the cyclotomic ring. It also checked 666 additively shifted Kloosterman correlations and twisted transforms, and 30 proper affine-window prices with an unknown first product digit. It uses residue degree one through precision six and degree two through precision four. [Exact replay](../code/experiments/product_digit_selection.py)

This proves an input-priced implication from a positive signed total to a physical word. A uniform exact-minimum algorithm still requires a mark detecting the first occupied grade, and sound prices for all the required lower-grade decisions, within a quasipolynomial total budget.
