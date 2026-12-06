# Most dyadic cyclotomic ideal classes have large minimum in every integral metric

The class-number estimate below also gives a lower bound \(e^{-O(n)}n^{n/8}\) for the asymmetric cofactor at all three quadratic cuts, simultaneously for every word in almost every class. [Relative quotient ideals and the complementary norm gap](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

Put \(n=2^k\), \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(F=K^+\) and \(d=n/2\). For a field element \(w\), write \(A_K(w)=n^{-1}\sum_\tau|\tau w|\). Count ordinary ideal classes uniformly. Also consider the subgroup \(\mathcal H\) of classes represented by \(J/\bar J\).

**Theorem.** There are absolute constants \(c_1,c_2,c_3>0\) such that, for all sufficiently large dyadic \(n\), both statements below hold on a proportion at least \(1-e^{-c_3n}\) of all classes. The same proportion bound holds within \(\mathcal H\) itself.

1. Every representative \(I\), with every positive integral invariant Gram matrix, has squared minimum greater than \(c_1 n\). Dividing the Gram by its integer content is allowed.
2. For every \(0\ne v\in I\), every nonzero \(w=t v^a\bar v^b\) with \(a,b\ge0,\ a+b>0\) and \(t I^a\bar I^b\subseteq R\) has \(A_K(w)>c_2 n^{3/4}\). The exponents and multiplier may be chosen separately for the individual word. The linear choice includes all integral scalar measurements in the field.

Each class in \(\mathcal H\) has a representative \(I=J/\bar J\) whose canonical coefficient metric is integral unimodular. Its squared minimum is at most \(n\) by Minkowski's cube bound. The linear lower bound therefore has the right order for these inputs. Both the ideal basis and Gram may be taken to have polynomial input length. These bounds concern the energy and field measurements of a shortest vector. The worst-case time complexity of exact SVP remains open.

## Which classes a field element can represent

In any rank-one chart, a positive integral invariant metric has \(q(v)=n^{-1}\operatorname{Tr}(\alpha v\bar v)\) with \(\alpha\in F\) totally positive and \(P=\alpha I\bar I\subseteq R\). Pairing \(v\) with scalar translates of a vector recovers all the coefficients of the Hermitian pairing, proving the inclusion. Put \(B=(v)I^{-1}\). This is integral and has class \([I]^{-1}\). The positive real algebraic integer \(\sigma=\alpha v\bar v\) satisfies
\[
                            (\sigma)=P B\bar B,\qquad A_K(\sigma)=q(v).
\]
Conversely, if \(B\bar B\) divides \((\sigma)\) for a totally positive \(\sigma\in R\), the metric with \(\alpha=\sigma\) on \(B^{-1}\) is integral and the word \(1\) costs \(\operatorname{Tr}(\sigma)/n\). Thus optimizing over every integral metric and representative in a class amounts exactly to optimizing over these \(\sigma\) and \(B\) in the inverse class.

For the second assertion \((w)=(tI^a\bar I^b)B^a\bar B^b\). Either \(B\) divides \((w)\) or \(B\) divides \((\bar w)\), and conjugation preserves the mean. The ideal condition follows even if the monomial is only known to be integral at every \(x\in I\). At a fixed prime, choose \(x\) with minimal valuations in \(I\) simultaneously at that prime and its conjugate, using the Chinese remainder theorem. This gives the required ideal inequality at each prime. [Divisor criterion for linear measurements](SCALAR_RESIDUAL_CLASSES.md#exact-divisor-criterion)

For any \(0\ne w\in R\) of \(A_K(w)\le T\le n\), AM–GM gives \(|N(w)|\le T^n\). Every odd prime ideal has norm at least \(2n+1\), since its residue field contains a primitive \(2n\)-th root of unity. The sum of exponents at the odd primes is at most \(n\log T/\log(2n+1)\). At the unique prime over two the exponent is at most \(n\log_2 T\). By \(e+1\le2^e\) at the odd primes, \((w)\) has at most \(\exp(Cn)\) integral divisors. This charges every class covered by a single such value.

## Counting integral values of small mean

The real integer lattice \(R\cap F\) has basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<d\), by conjugation in the power basis. These vectors are orthogonal with coefficient lengths \(1,\sqrt2,\ldots,\sqrt2\). In normalized real embedding coordinates \(x_i=\tau_i(w)/\sqrt d\), the coefficient norm is Euclidean and \(A_K(w)=\|x\|_1/\sqrt d\). A centered basis cell has volume at least one and Euclidean radius \(O(\sqrt d)\). Its radius in \(A_K\) is at most that Euclidean radius. The cells centered on real integral values of mean at most \(T\) fit inside the \(A_K\)-ball of radius \(T+O(\sqrt d)\). The volume at radius \(s\) is \(2^d(\sqrt d\,s)^d/d!\). Consequently the number of such values is at most
\[
                              [C(1+T/\sqrt n)]^{n/2}.
\]
For the full field use one complex coordinate \(x_i=\tau_i(w)/\sqrt d\) from each conjugate pair, so \(A_K(w)=d^{-1/2}\sum_i|x_i|\). The integral power-basis cells have unit volume and radius \(\sqrt n/2\). Polar integration gives volume \((2\pi)^d(\sqrt d\,s)^{2d}/(2d)!\). The corresponding complex count is at most \([C(1+T/\sqrt n)]^n\).

## Relative class number to exponential precision

Write \(Q=2n\), and let \(\chi\) run over the \(d\) odd Dirichlet characters modulo \(Q\). All are induced from conductor a power of two with the same Euler factor omitted at two. We show
\[
                 \sum_{\chi\ {\rm odd}}\log|L(1,\chi)|=o(n).
\]
This precision retains the constant linear scale in the theorem. The coarser relative class number asymptotic alone gives a lower bound \(n^{1-\varepsilon}\) for every fixed \(\varepsilon>0\). [Louboutin, Corollary 26](https://www.impan.pl/shop/en/publication/transaction/download/product/82761#page=16)

Set \(\Delta=(\log Q)^{-12}\) and \(s=1+\Delta\). For any nonprincipal character \(\psi\) modulo \(Q\), periodicity bounds partial sums by \(Q\). Truncate at \(Q\) and apply partial summation to the tail to obtain \(|L(t,\psi)|=O(\log Q)\) and \(|L'(t,\psi)|=O(\log^2 Q)\), uniformly in real \(1\le t\le2\). For nonreal \(\chi\), the character \(\chi^2\) is nonprincipal. The elementary inequality \(3+4\cos x+\cos(2x)\ge0\) applied to every prime-power term in the Euler logarithm implies
\[
                \zeta(s)^3 |L(s,\chi)|^4 |L(s,\chi^2)|\ge1.
\]
As \(\zeta(1+\Delta)=O(1/\Delta)\), this gives \(|L(s,\chi)|\gg\Delta^{3/4}(\log Q)^{-1/4}\). Moving from \(s\) to \(1\) changes \(L\) by \(O(\Delta\log^2 Q)\), a relative \(O((\log Q)^{-3/4})\). The real odd characters have fixed primitive conductors four or eight and nonzero values at one. Thus replacing \(s\) by one in the sum of logarithms costs \(o(n)\).

At \(s>1\), character orthogonality and absolute convergence give
\[
     \sum_{\chi\ {\rm odd}}\log|L(s,\chi)|
       =d\sum_{p,\ell\ge1}
        \frac{{\bf1}_{p^\ell\equiv1\bmod Q}-{\bf1}_{p^\ell\equiv-1\bmod Q}}
             {\ell\,p^{\ell s}},
\]
where \(p\) ranges over primes. At \(\ell=1\), summing the absolute values over the two full progressions starting at \(Q-1,Q+1\) bounds their contribution by \(O(d\,Q^{-s}/\Delta)=O(1/\Delta)=o(n)\). At \(\ell\ge2\), every contributing \(p^\ell\ge Q-1\). The tail of the convergent series \(\sum_{p,\ell\ge2}1/(\ell p^\ell)\) tends to zero, so this contribution is also \(o(n)\).

The relative analytic class number formula gives
\[
        h^-=\frac{h_K}{h_F}
          =\frac{Q_K w_K}{(2\pi)^d}
             \sqrt{\frac{|D_K|}{D_F}}\prod_{\chi\ {\rm odd}}|L(1,\chi)|
          =n^{n/4}(2\pi)^{-n/2}e^{o(n)}.
\]
Here \(Q_K\in\{1,2\}\) is the Hasse unit index, \(w_K=2n\), \(|D_K|=n^n\) and \(D_F=n^{n/2}/2\). The last equality follows from the logarithmic estimate just proved. [Washington, Dirichlet series and class number formulas](https://link.springer.com/chapter/10.1007/978-1-4612-1934-7_4) · [Discriminants and relative class number in this tower](SCALAR_RESIDUAL_CLASSES.md#counting-ideal-divisors)

There is a finite arithmetic check of the normalization. The prime-power conductor has Hasse unit index one. Write \(a_j\) for the least positive residue of \(5^j\bmod Q\), and \(g(X)=\sum_{j<d}(Q-2a_j)X^j\). Pairing \(a_j\) with \(Q-a_j\) in the first generalized Bernoulli number for each odd character gives \(h^-=Q\,\operatorname{Res}(X^d-1,g)/(2Q)^d\) from the relative class number formula at zero. Exact integer resultants for field degrees \(4,8,16,32,64,128\) give \(1,1,1,17,359057,10449592865393414737\), respectively.

The subgroup \(\mathcal H\) has order at least \(2^{-d-1}h^-\). Its order is \(h_K\) divided by the number of conjugation-fixed classes. For such a class write \(\bar J=zJ\). The real unit \(z\bar z\) is well defined modulo norms of units and gives a homomorphism whose image has size at most \(2^d\), since norms include the squares of real units. In its kernel, dividing \(z\) by a unit makes \(z\bar z=1\). Write \(z=y/\bar y\) by Hilbert 90. Then \(yJ\) is a conjugation-stable ideal. Every such ideal is extended from \(F\) up to the parity of its valuation at the unique ramified finite prime. This gives at most \(2h_F\) classes in the kernel and proves the subgroup bound.

## Consequences for the search

In the real volume bound put \(T=c_1 n\). In the complex volume bound put \(T=c_2 n^{3/4}\). Multiply by the divisor bound and compare with \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\). For large \(n\), the exceptional fractions are at most \((C'c_1)^{n/2}e^{O(n)}\) and \((C'c_2)^n e^{O(n)}\). Choose sufficiently small absolute \(c_1,c_2\). The union bound yields the stated exponential exception rate both within \(\mathcal H\) and among all classes. Each preimage class of the map \(J\mapsto J/\bar J\) has an integral representative of norm at most \(e^{O(n)}n^{n/2}\) by Minkowski's ideal bound. Computing the quotient, rational basis and Gram from its integer HNF uses polynomially many bits. Since \(I\bar I=R\), the coefficient trace dual \((\bar I)^{-1}\) equals \(I\). This proves the polynomial-height unimodular assertion.

There is also an extension version for measurements of an original word. Take a dyadic cyclotomic extension \(K'/K\) of degree \(e\), with primitive root \(\xi\) satisfying \(\xi^e=\zeta\). If \(0\ne w'\in B R'\), expand \(w'=\sum_{j<e}\xi^j w_j\) with \(w_j\in B\). The relative trace extracts \(w_j=e^{-1}\operatorname{Tr}_{K'/K}(\xi^{-j}w')\), giving \(A_K(w_j)\le A_{K'}(w')\). At least one \(w_j\) is nonzero. Therefore the same complex lower bound applies to every such measurement in an extension of any degree, including integral monomials of the original \(v\). For a conjugate factor, apply conjugation first. Extending the original ideal and metric by normalized relative trace also gives an orthogonal sum of \(e\) copies of the original lattice, hence the same minimum as before extension. Measurements of words newly chosen in the extension pose a different class-counting problem. [Reconstruction from bounded field measurements](FOURIER_SQUARE_RECOVERY.md)

A universal list that contains one shortest Hermitian value for each canonical unimodular class in \(\mathcal H\) must have at least \(n^{n/4}e^{-O(n)}\) different entries. Every one of these classes has minimum at most \(n\). Discarding values of larger trace therefore preserves coverage, and each remaining value accounts for at most \(e^{O(n)}\) classes by ideal divisibility. More generally, if \(b\) input-dependent bits select one of \(2^b\) lists of at most \(L\) profiles, their union must satisfy \(b+\log_2 L\ge(n/4)\log_2 n-O(n)\) for coverage of this family. The bound applies when those bits determine the entire list.

## Distance from every proper CM subfield

There is an absolute \(c_4>0\) such that, outside a fraction \(e^{-\Omega(n)}\) of classes, every Hermitian value \(\sigma\) of a nonzero vector with integral energy at most \(n\) has mean distance greater than \(c_4n\) to every proper CM subfield tensored with \(\mathbb R\). This also holds within \(\mathcal H\), hence applies to its canonical minima. If a complex \(u\) has absolute embedding values \(\sigma\), it has the same lower bound on its distance from those subfields. The center and all phases of \(u\) may be chosen for that particular minimum.

Take any proper CM subfield \(F_0\) of degree \(m=n/r\le n/2\), and let \(P_0\) be the normalized trace from \(K^+\) to \(F_0^+\). The maximal real dyadic field is cyclic over \(\mathbb Q\). Thus \(F_0^+\) is its unique subfield of degree \(m/2\), and is also the maximal real subfield of \(\mathbb Q(\zeta^r)\). On real inputs \(P_0\) agrees with normalized trace to this standard lower cyclotomic field, which extracts coefficients at multiples of \(r\). Hence \(a=P_0\sigma\) and \(w=\sigma-a\) are integral even for nonstandard \(F_0\). The positive \(a\) has mean at most \(n\), allowing at most \([C(1+n/\sqrt m)]^{m/2}\) possible values. If \(u\) is within mean distance \(T\) of an element \(s\in F_0\otimes\mathbb R\), its absolute values are within \(T\) of \(|s|\), which is constant above each embedding of \(F_0^+\). Contractivity of \(P_0\) gives \(A_K(w)\le2T\). Taking \(u=\sigma\) gives the profile assertion too. Every proper subfield of \(K^+\) is contained in such an \(F_0\) by adjoining \(i\).

In normalized real embedding coordinates, the kernel of \(P_0\) has \(m/2\) blocks of \(r\) coordinates summing to zero. Its dimension is \(D=(n-m)/2\ge n/4\). Parametrize by deleting the last coordinate of each block. Restoring it has volume factor \(r^{m/4}\), since the one-block Gram is the identity plus the all-ones matrix. The sum of absolute values of the free coordinates is at most the full sum. Thus a section of the mean ball of radius \(s_0\) has volume at most
\[
                  r^{m/4}\frac{2^D(\sqrt{n/2}\,s_0)^D}{D!}.
\]
The real integral kernel has an orthogonal basis obtained by omitting the multiples of \(r\) from the real power-basis pairs. Its centered cell has volume at least one and radius \(O(\sqrt n)\). Enlarging the section to cover these cells bounds the number of residuals by \(e^{O(n)}[C(1+T/\sqrt n)]^D\), since \(D\ge n/4\) and \(r^{m/4}\le e^{O(n)}\).

Combine the counts for \(a,w\), charge \(e^{O(n)}\) possible divisors of each \((a+w)\), and try the \(O(\log n)\) distinct real projection spaces. At \(T=c_4n\), the power of \(n\) in the product is \(n^{n/4}\). The remaining ratio \((n/m)^{m/4}\) is at most \(e^{O(n)}\). The factor \(c_4^D\) makes the covered proportion exponentially small compared with \(|\mathcal H|\) for sufficiently small \(c_4\). These estimates apply to all reconstruction ranks and to arbitrary unbounded centers in the selected subfield. [Positive reconstruction theorem for small residuals](FOURIER_SQUARE_RECOVERY.md#recovering-a-square-near-an-unknown-subfield-element)
