# Recovering a lattice word from two signed Hermitian readings

Alexander Kolpakov

A squared Hermitian value loses the phase of a word. Its pairing with a known nonzero word retains that phase. The real and imaginary parts are signed real ideal elements with a common physical bound. They can be searched separately and joined by linear algebra. A single reading can also suffice when the remaining shifted real ideal is affordable.

## Two readings on a marked line

Write \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(m=n/2\), \(R=O_K\), where \(n\ge2\) is dyadic. On a unary lattice \(L=(I,\alpha)\) write \(q(x)=\operatorname{av}(\alpha x\bar x)\), with \(\alpha\) totally positive. The written Gram and mark suffice. The orbit of any nonzero \(y\in L\) gives a rational power basis relative to \(y\) and the ideal \(I/y\) by linear algebra. The power-basis coefficients of \(\alpha\bar yx\) are \(\langle J^j y,x\rangle\), including when \(x=y\). Thus \(h_y=\alpha y\bar y\) is known.

Put \(\nu=(\alpha I\bar I)\cap F\), \(g=(N_F\nu)^{1/m}\). The upstairs ideal equals \(\nu R\) because \(I\bar I=N_{K/F}(I)R\), including at the dyadic prime. Thus \(g=(\det G)^{1/n}\) in written integral coordinates. With \(i=\zeta_{2n}^{n/2}\), set
\[
 C_y(x)=\alpha(\bar yx+y\bar x),\qquad
 S_y(x)=\alpha(\bar yx-y\bar x)/i .
\]
Both are in \(\nu\), and \(C_y=-S_{iy}\). For \(q(x)\le B\), Cauchy–Schwarz bounds each reading's mean absolute value by \(2\sqrt{Bq(y)}\) and its RMS by \(2\sqrt{mBq(y)}\). For two candidates compute
\[
                     x=y\,\frac{C_y(x)+iS_y(x)}{2h_y}.
\]
Check membership, nonzero and energy in the original coordinates. This recovers every word whose two readings occur, including ties, without factorization or norm completion.

For an exact rational line \(\mathbb Q\delta\subset F\), find a primitive generator \(e\) of \(\nu\cap\mathbb Q\delta\) by integer normal form. If \(e\ne0\), \((e)\nu^{-1}\) is integral, so \(\operatorname{av}|e|\ge |N_F e|^{1/m}\ge g\). List \(je\) with \(|j|\le2\sqrt{Bq(y)}/g\), including all fractional multiples of the measured donor that can occur. For example, if \(S_y(x)/S_a(b)=A/D\) is reduced, the same primitive generator gives
\[
 |A|\le 2\sqrt{Bq(y)}/g,\qquad
 D\le 2\sqrt{q(a)q(b)}/g .
\]
Zero is a separate candidate. The primitive-line search itself depends polynomially on the written bit length of an arbitrarily tall donor when its receiver and cutoff have the stated bounds.

More generally, list each signed reading within RMS distance \(c_0 g\) of a named rational affine \(d\)-plane for fixed \(0\le c_0<e^{1/4}\). Grid the projection of the RMS ball about the projection of zero with spacing \(O(g/\sqrt d)\). The shifted real-ideal decoder at a fixed slightly larger radius below \(e^{1/4}g\) covers the entire tube. There are \((1+O(\sqrt{dmBq(y)}/g))^{O(d)}\) centers. Rational Gram–Schmidt, exact distance testing and the physical Gram check account for unsuccessful branches. For \(d=O(\log n)\) and \(q(y)/g,B/g=\operatorname{poly}(n)\), both lists and their product cost expected quantum \(n^{O(\log n)}\operatorname{poly}(\text{written bits})\). The real decoder has recognizable failures. A unary first word from Theorem B(b) has \(q(y)/g\le\Phi_n^2\), with \(\Phi_D=(\sqrt D+7)^2/(2\pi)\), so its own incumbent \(B=q(y)\) has this price on every unary input. Coverage of a shortest word by the chosen planes still requires proof. [Shifted real ideal balls and grid](SHIFTED_REAL_IDEAL_DECODING.md) · [Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423)

## Pricing a single reading at the 97/98 boundary

Given \(h=S_y(x)\), let \(b=h/(2h_y)\). Then \(x/y=a+ib\) with \(a\in F\). Solve \((a+ib)y\in I\) by rational and integer linear algebra. If feasible, the possible \(a\)'s are \(a_0+\mathfrak a\) for \(\mathfrak a=(I/y)\cap F\). The perpendicular contribution is \(E_\perp=\operatorname{av}(h_y b^2)\). For \(B\ge E_\perp\), the remaining search is a shifted ball in \(\mathfrak a\) with metric \(h_y\), center \(-a_0\) and squared radius \(B-E_\perp\). Its parameter is
\[
                 \kappa^2=(N_F\mathfrak a)^{2/m}\operatorname{GM}_F(h_y).
\]
If \(B-E_\perp\le c^2\kappa^2\) for fixed \(c<e^{1/4}\), the real decoder lists the entire physical fiber through \(B\). Test this inequality separately for each named reading. [Earlier determinant fibers and donor reuse](../../NATIVE_EXTERIOR_DONORS.md) · [Shifted real decoder](SHIFTED_REAL_IDEAL_DECODING.md)

Take \(n=16e\), \(\eta=\zeta_{2n}^{e}\), \(I=R\), \(f=1-\eta+\eta^6\), \(\alpha=97/(f\bar f)\) and the available word \(y=1-\eta^5\) of energy 98. The independently certified minimum is 97 with exactly the root orbits of \(f,\bar f\). The integral summands over the degree-16 field are orthogonal, so the description holds for every dyadic \(e\). The reading \(h=\tfrac12 S_y(iy)=h_y\) is available from \(y\) and its marked rotation. Both orbits meet it since
\[
        \operatorname{Im}(\eta^2 f/y)
         =\operatorname{Im}(\eta^3\bar f/y)=\tfrac12 .
\]
Here \(\operatorname{Im}(v)=(v-\bar v)/(2i)\). Both identities follow by multiplying by \(y\bar y\) and reducing with \(\eta^{16}=-1\), \(i=\eta^8\). Primitive-line enumeration includes this half automatically. [Original complete-shell certificate](../../REAL_ORBIT_MINIMUM_THRESHOLD.md#the-norm-bound-and-equality-at-97)

Use the input incumbent \(B=98\). Then \(E_\perp=49/2\) and \(B-E_\perp=147/2\). Upstairs \(y\) has dyadic valuation \(e\), with no other prime factors, so \(\mathfrak a=\mathfrak p_{F,2}^{-\lfloor e/2\rfloor}\). In the base field \(|N y|=2\), \(|N f|=97\). Consequently
\[
 \kappa^2=97^{7/8}\,2^{\,1/8-\lfloor e/2\rfloor/(4e)}
 =\begin{cases}
 97^{7/8}2^{1/8}& e=1,\\
 97^{7/8}& e\ge2.
 \end{cases}
\]
Even the smaller value satisfies \(147/2<(6/5)^2\,97^{7/8}\) by eighth powers. Thus the single half-reading, the shifted decoder with \(c=6/5\), and rotations recover the complete shortest shell from this incumbent. On this example the other reading is acquired by solving the affine fiber.

## What the donor rays can miss

There are inputs with a valid full approximate frame on which none of its determinant rays gives a winning imaginary reading. At base degree 64 take the band metric \(\alpha_0\) with parameter \(M=2\), root cost 342 and minimum 336 at the root multiples of \(f_0=1-\eta+\eta^3,\bar f_0\). Put \(u=1+\eta^{16}+\eta^{-16}=1+\sqrt2\). It is a real unit. With metric \(\alpha'=\alpha_0/u^2\), all winners are rotations of \(u f_0,u\bar f_0\). The root costs 1026 because \(u^{-2}=3-2(\eta^{16}+\eta^{-16})\) and the band uses lags at most ten. These facts persist by orthogonal scalar extension to \(n=64t\), \(\eta=\zeta_{2n}^t\). [Band and complete shell](SHARP_SPECTRAL_PROFILE_RESPONSE.md#the-improving-profile)

Every determinant of two roots has numerator supported at at most two power-basis sites. For a winning word and a receiving root its numerator has the form \(\zeta^s u f_0-\zeta^{-s}u\bar f_0\), up to sign or exchange of \(f_0,\bar f_0\). Modulo \(16t\), the residue sets \(s+\{0,t,3t\}\) and \(-s-\{0,t,3t\}\) differ. Equality would force \(t\mid 2s\) and make \(\{0,1,3\}\) invariant under a reflection in \(\mathbb Z/16\). Each possible fixed element \(0,1,3\) fails the midpoint identity for the other two. An unmatched residue contributes three distinct sites from \(u\). Hence the reading misses every rational multiple of every root-pair determinant. The common physical factor \(\alpha'/i\) cancels. This permits independent Galois relabeling of the root words in the fixed metric. Relabeling a previously weighted measurement can change its metric factor.

The same example occurs at normalized minimum \(\Theta(n/\log n)\) on the visible split overideals with coefficient guard 100. The spectral floor satisfies \(\alpha'\ge(283/4)/(1+\sqrt2)^2>12\), so every word through 1026 is integral. The determinant scale there is \(\Theta(\log n/n)\). The independent root frame obeys the unary B(b) length bound for all sufficiently large \(n\), since \(\Phi_n^2g\) grows faster than 1026. This gives a one-step coverage failure for that legal frame. The real word \(u\) already improves 1026 to 342, so iterating on improvements can change the donor set. [Visible denominator and integrality guard](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor)

## An integral reading chart in any fixed rank

An alternative gives a classical search after approximate primal and dual frame construction. Let \(D=rn\). From the ordinary metric dual \(L^\#\) select \(r\) field-independent vectors \(y_i\) of its B(b) frame, and use the first primal B(b) word for an incumbent \(B\). Every \(x\in L\) gives an ordinary integral vector
\[
           Z(x)=(\langle J^j y_i,x\rangle)_{1\le i\le r,\ 0\le j<n}
                    \in\mathbb Z^D .
\]
Its entries determine \(x\) by rational linear algebra. The largest normalized determinant among the filtration quotients of \(L^\#\) is at most \(\lambda_D(L^\#)\), by projecting a full independent set and applying Hadamard to the last quotient. The smallest one in \(L\) is at most \(\lambda_1(L)\). Transference gives \(\lambda_D(L^\#)\lambda_1(L)\le D\), hence \(Bq(y_i)\le\Phi_D^4D^2\). In particular every word through \(B\) has \(\|Z(x)\|_2\le\sqrt D\,\Phi_D^2D\), independently of the class, metric and written basis. [Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423) · [Banaszczyk's Euclidean transference bound](https://doi.org/10.1007/BF01445125)

For a named rational affine plane of dimension \(d=O(\log D)\), grid this polynomial radius with covering radius one in the plane. If \(\|z-t\|\le w+1\) for an integer \(z\) and grid point \(t\), nearest coordinatewise rounding \(p\) has \(\|p-t\|\le w+1\). Thus \(\|z-p\|_1\le\|z-p\|_2^2\le4(w+1)^2\). List all such integer corrections in \(D^{O((w+1)^2)}\) time per center. Solve for \(x\), check original integrality and cost, and test the exact plane distance. For \(w=O(\sqrt{\log D})\) this lists the entire requested tube through \(B\) in \(2^{O(\log^2 D)}\operatorname{poly}(\text{written bits})\), including all rejected label combinations. Finding a sufficiently small collection of such tubes guaranteed to meet the true first shell remains open.

Sparsity about zero cannot supply this coverage. Sample a class uniformly in \(\mathcal H=\operatorname{im}(1-\mathrm{conj})\operatorname{Cl}(K)\) and represent it by any \(I\bar I=R\) in the canonical metric. Then \(I^\#=I\). For each fixed \(\epsilon>0\), outside a fraction \(n^{-\Omega_\epsilon(n)}\) of these classes, **every** shortest \(x\) and every nonzero unary B(b)-quality dual probe \(y\) have more than \((1/6-\epsilon)n\) nonzero coordinates in \(Z_y(x)\). For two shortest words the threshold is \((1/4-\epsilon)n\).

Indeed \(w=x\bar y\) has these coordinates. Each has absolute value at most \(\sqrt{q(x)q(y)}=O(n^{3/2})\) since \(q(x)\le n\), \(g=1\) and \(q(y)\le\Phi_n^2\). For two shortest words the bound is \(n\). The integral ideal \((x)I^{-1}\) divides \((w)\) because \((w)=((x)I^{-1})\overline{((y)I^{-1})}\). Thus each possible \(w\) accounts for at most the number of integral divisors of \((w)\) classes. This is \(\exp(O(n))\) throughout these coordinate bounds. Indeed \(\log |N_K w|=O(n\log n)\), every odd prime ideal has norm at least \(2n+1\), and there is just one dyadic prime ideal. With at most \(s\) nonzero coordinates of height \(O(n^A)\), there are at most \(2^n(O(n^A))^s\) possible words. Compare with \(|\mathcal H|\ge n^{n/4}\exp(-O(n))\), taking \(A=3/2\) or \(1\). All choices of probes from the full Gram are charged simultaneously. The earlier divisor count also bounds the embedding mean of integral scalar measurements. Neither counting argument gives a lower bound for choosing an input-dependent, nonzero center. [Unitary class size and divisor counts](../../IDEAL_CLASS_MINIMUM.md#which-classes-a-field-element-can-represent)
