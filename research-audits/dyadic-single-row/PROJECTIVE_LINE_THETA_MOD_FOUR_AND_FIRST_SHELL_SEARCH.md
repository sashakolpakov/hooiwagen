# Ordinary theta modulo four on cyclic lines determines first-shell scores

Let \(L\) be a positive integral unimodular lattice of dimension \(D\) with integer squared norm \(q\). Fix a dual reading \(c\in L=L^\#\), and set \(\ell(x)=\langle c,x\rangle\). For odd \(m\ge3\) put \(L'=L\perp\mathbb Z\), \(d=4\lceil(D+1)/4\rceil\), and
\[
 B=\left\lfloor\frac{d}{12} m^2\prod_{p\mid m}(1+1/p)\right\rfloor.
\]
For each \(b\bmod m\), consider the named direction \(v=(c,b)\) in \(L'\). Ordinary theta coefficients through squared grade \(B\), modulo **four**, of sublattices \(mL'+\mathbb Z u v\) for divisors \(u\mid m\) suffice to compute
\[
          \sum_{q(x)=j}X^{\ell(x)}\bmod(2,\Phi_m(X))
\]
for all \(j\le J\), in deterministic \(\operatorname{poly}(D,m,J,\beta)\) bit operations after the counts. Here \(\beta\) includes the original input and reading. The integer forms are explicit by normal forms. Each query is homogeneous, in one lattice extending \(mL'\) by a single cyclic subgroup. The same sublattices are used at all grades. For a prime \(m=p\), a nonzero \(c\bmod pL\) requires only the directions \((c,b)\) and \((c,0)\) to compute each difference. Each extension, when divided by \(m\), contains the original \(L'\) with index at most \(m\). Its requested squared radius after this division is \(B/m^2\).

## The sum over scalar multiples

Use the shorter even-unimodular lift and the integral two-cusp calculation for \(L'\) at level \(m^2\). In the padding coordinates, all addresses are zero. Let \(F_v\) denote the lifted coset form and sum \(F_{sv}\) over representatives \(s\in(\mathbb Z/m)^\times/\{\pm1\}\). This characteristic-zero form is invariant under \(\Gamma_0(m^2)\): opposite labels have identical theta series and every diamond unit permutes the terms. The weight is \(d\), and the width-one Sturm bound for this group is the displayed \(B\). The cited full-level Eisenstein algorithm computes the required cusp map with this subgroup in place of the smaller stabilizer. For every input \(v\), it uses only the parity prefix of this sum, and gives any finite jet at the other cusp. [Integral two-cusp algorithm and lift](FIRST_SHELL_CHARACTERS_FROM_ONE_AFFINE_THETA_PREFIX.md)

Let \(A\mid m\) be the additive order of \(v\bmod mL'\). If \(A=1\), the parity prefix at infinity is that of \((\varphi(m)/2)\Theta_{mL'}\). If \(A>1\), its coefficient at each grade is the reduction modulo two of the integer coefficient of
\[
 \frac{\varphi(m)}{\varphi(A)}\,
        \frac12\sum_{u\mid A}\mu(u)\Theta_{mL'+\mathbb Z u v}.
\]
Indeed the Möbius sum selects exactly those vectors whose image generates the subgroup of order \(A\); negation pairs the two residue classes of each sign pair, which are distinct since \(A\) is odd. Every unit modulo \(A\) has exactly \(\varphi(m)/\varphi(A)\) lifts to a unit modulo \(m\). The sum is coefficientwise even. Computing it modulo four therefore preserves the parity after division. This is an assertion about the physical theta counts at infinity, where each individual lifted coset has the physical reduction established in the two-cusp proof.

## Removing the auxiliary square

Over a characteristic-two splitting field let \(\zeta\) have order \(m\) and put
\[
 K(a)=\sum_{s\in(\mathbb Z/m)^\times}\zeta^{2sa}.
\]
This element is in \(\mathbb F_2\). In fact \(K(a)=1\) precisely if \(\gcd(a,m)=m/\operatorname{rad}(m)\): use the difference between the full and imprimitive geometric sums at an odd prime power, then the Chinese remainder theorem. In particular \(K(0)=0\). Each nonzero antipodal pair at the second cusp contributes \(K\) evaluated at its reading; summing the two orientations restores all scalar units. The contribution from the zero vector is the same for all directions.

Write \(h_j(a)=\#\{x:q(x)=j,\ \ell(x)=a\bmod m\}\bmod2\) and \(G_j(b)=\sum_a h_j(a)K(a+b)\). Then \(G_0=K\), while \(G_j(0)=0\) for \(j>0\) by pairing \(x,-x\). Let \(D_b(g)\) be the difference modulo two of the two cusp outputs for \((c,b)\) and \((c,0)\). Pairs with last coordinate zero cancel. Each remaining pair has a unique representative \((x,z)\) with positive ordinary integer \(z\). The exact formula is
\[
     D_b(g)=\sum_{1\le z\le\sqrt g}G_{g-z^2}(bz).
\]
The contribution at the baseline \((c,0)\) is zero, including when \(x=0\), by \(G_j(0)=0\) for all grades. For \(g=j+1\), the term \(z=1\) gives \(G_j(b)\) and every other grade is smaller. Computing \(G_j\) for all residues and increasing grades therefore uses only polynomially many additions.

On primitive frequencies the Fourier transform of \(K\) is one. Indeed \(\sum_a K(a)\zeta^{ta}\) has precisely one matching unit \(s\) if \(t\) is a unit, contributing the odd scalar \(m=1\bmod2\), and no match otherwise. Consequently \(\sum_bG_j(b)X^b\) and \(\sum_a h_j(a)X^a\) agree modulo \(\Phi_m(X)\), using \(h_j(a)=h_j(-a)\). This proves the claimed readout, including composite moduli and imprimitive directions. For a prime and positive \(j\), \(G_j(b)=h_j(b)\) for all \(b\), since \(K(a)=1[a\ne0]\) and the total number of words is even. Thus at a known minimum \(j\), subtracting only the explicitly known square-coordinate contribution already gives the complete histogram modulo \(p\).

## Price for bounded integer scores

Use the independent integral dual rows, random exposing score and single-coordinate perturbations of the one-coset theorem. Suppose all requested integer scores at \(q(x)\le D\) have absolute value at most \(S\). The normal form computation and this theorem give the entire first-grade polynomial for each direction using the odd \(m\le M=O(\sqrt{S+1})\) with \(\prod_{p\mid m}(1+1/p)\) bounded by a universal constant. To see sufficiency, even on all integers
\[
 \sum_{m\le M}\prod_{p\mid m}(1+1/p)
 =\sum_{t\le M,\,t\text{ squarefree}}\frac1t\lfloor M/t\rfloor
 \le M\sum_{t\ge1}t^{-2}.
\]
Discarding products larger than \(C\) therefore removes at most \(O(M^2/C)\) of the total totient degree, using \(\varphi(m)\le M\). Since the odd moduli provide \(\Omega(M^2)\) to start with, choose a large absolute \(C\) and increase \(M\) until the measured remaining totient degree exceeds \(2S\). The pairwise coprime mod-two cyclotomic polynomials recover each shifted polynomial by CRT. Thus the maximum physical squared grade requested for homogeneous counts is \(O(D(S+1))\), and the maximum squared radius on the divided cyclic extensions is \(O(D)\), including when the score bounds grow. After the counts, the earlier isolation and verified inversion recover an original shortest vector with constant success probability per trial. The ordinary short-frame acquisition is quantum quasipolynomial. This reduction leaves the forward mod-four counts on general cyclic extensions unresolved.

## A physical cutoff test

On the cube \(L=\mathbb Z^D\), take an odd prime \(p\le D\), write \(r=\lfloor D/p\rfloor\), and tile the entries of \(c\) with \(r\) repetitions of \(0,1,\ldots,p-1\), followed by zeros. Form \(c'\) by changing a tiled zero to one. Each nonzero scalar \(s\bmod p\) permutes the residues in a full block. Thus every vector in \(sc+pL\) has squared norm at least \(G=r p(p^2-1)/12\), the sum of the centered squared residues. The modification only increases the block minimum, so the same holds for \(sc'+pL\). For every auxiliary \(b\), every line lattice in the prime comparison therefore has exactly the ordinary theta coefficients of \(p(L\perp\mathbb Z)\) strictly below \(G\). But at grade one the number of antipodal coordinate axes with reading \(\pm1\) has different parities, \(2r\) and \(2r+1\). This appears in \(D_1(2)\). For \(D\ge2p\) the cutoff test is of order \(Dp^2\), matching the upper bound for this universal transfer from the homogeneous prefixes. It imposes no limit on algorithms using additional information from the input Gram and direction.

As a check of the convolution and primitive-frequency readout, a direct enumeration of pairs on a cube agreed through grade 18 for moduli \(3,5,9,15,21,25,27,45\), including primitive, imprimitive and zero reading directions. The general argument uses finite Fourier orthogonality.

A separate end-to-end check used \(L=\mathbb Z^3\), directions \((0,0,0),(1,2,4),(3,6,9)\), and moduli \(3,5,9\). Coordinate convolution on the ordinary divisor-line lattices gave the mod-four input counts. For each modulus, saturating the weight-four \(\Gamma_0(m^2)\) prefix basis over \(\mathbb Z\) and applying the PARI Fricke matrix gave the second cusp modulo two. The physical cutoffs were \(4,10,36\). Inverting the auxiliary-square recurrence agreed with independent enumeration of the original cube on all \(117+195+351=663\) projected coefficients at grades zero through twelve.
