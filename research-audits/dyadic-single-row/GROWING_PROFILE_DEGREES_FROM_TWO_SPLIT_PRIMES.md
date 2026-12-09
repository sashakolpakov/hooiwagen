# Growing profile degrees from two split primes

For every sufficiently large dyadic \(n\), one can construct a canonical unitary ideal \(U\subset K=\mathbf Q(\zeta_{2n})\) and compute its complete first shell in \(2^{O(\log^2 n)}\) bit operations. Its squared minimum is at least \(n^{1/8}\). Every shortest word \(x\) has
\[
 [\mathbf Q(x\bar x):\mathbf Q]\gg \frac{\log^2 n}{\log\log n}.
\]
The computation extends to any supplied canonically isometric representative with a polynomial factor in its written height. Here the extra prime imposes one more additive check on the integral packet coefficients. It raises the required profile degree while permitting short sums across different packets.

## Construction and physical cap

Take \(m\) the least power of two at least \(\log_2 n\), \(e=n/m\), \(\zeta=\zeta_{2n}\), \(\eta=\zeta^e\), \(F=\mathbf Q(\eta)\). Take distinct primes \(p_0,p_1\equiv1\bmod 2n\) in \([X_i,2X_i]\) with \(X_0=n^{m/32}\), \(X_1=n^{m/8}\). The verified split-prime interval estimate applies once \(X_0\ge(2n)^{C_0}\). Scanning these intervals and finding order-\(2n\) elements by exhaustive field search costs \(2^{O(\log^2 n)}\), also when charging all rejected candidates. Take such a root \(\omega\) at \(p_0\) and one prime \(P_1\) above \(p_1\). [Effective prime intervals and lower ideal bounds](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)

In \(O_F\) use the reciprocal lower prime pair \(D=(p_0,\eta-\omega^e)(p_0,\eta-\omega^{-e})\), \(u=p_0^{4/m}\). Its norm is \(p_0^2\). AM–GM and the coefficient-box collision give \(u\le E=\mu(D)\le4mu\) in squared coefficient norm. Compute \(E\) and a shortest \(b\in D\) by exact ordinary SVP in dimension \(m\). Choose the first \(s\le e/2\) with \(\binom es>p_1\). For large \(n\) it exists with \(s=O(\log n)\), since \(\binom es\ge(e/s)^s\). Set \(B=2sE\) and \(W=B\), an integer. With \(\theta=\omega^{2m}\), take \(S\) to be the product of the \(2W\) primes at the roots \(\omega^{\pm1}\theta^j\), \(1\le j\le W\). Finally set
\[
 I=S/\bar S,\qquad U=I P_1/\bar P_1 .
\]
Here \(W=O((\log n)^2 n^{1/8})\), \(2W<e\), \(I\bar I=U\bar U=R\), and \(DR\subseteq I\subseteq D^{-1}R\). Two distinct sums of \(s\) elements of \(\{\zeta^j b:0\le j<e\}\) agree modulo \(P_1\). Their nonzero difference belongs to \(DR\cap P_1\subseteq U\) and costs at most \(2sE=B\) by relative orthogonality. The algorithm needs only this bound.

## Excluding denominators and solving the packet supports

Write \(x=\sum_{j<e}\zeta^j x_j\). The grades of the \(x_j\) add. For \(\mathfrak q=\bar P_1\cap O_F\), the inclusion \(U\subseteq(D\mathfrak q)^{-1}R\) puts each packet in \((D\mathfrak q)^{-1}\). Any nonzero packet costs at least \(1/(u p_1^{2/m})\) by the field norm. A pole at \(\bar P_1\) forces *all* \(e\) packets to be nonzero. Indeed, at the \(\mathfrak q\)-fiber the numerator \(p_1 x\) has precisely one nonzero evaluation and the other \(e-1\) evaluations vanish. All its packet coefficients are nonzero there by the inverse discrete Fourier transform on the \(e\) roots. At this prime the other denominators are units. This would cost at least \(e/(u p_1^{2/m})>B\) for large \(n\), since \(p_1^{2/m}=O(n^{1/4})\) and \(u=O(n^{1/8})\).

Through \(B\), therefore, \(x\in IP_1\); a pole at a negative site over \(p_0\) is still possible at this step. Each nonzero packet now costs at least \(1/u\), so there are at most \(Bu=o(e)\) occupied packets. Modulo \(p_0\), the integral \(p_0x\) vanishes away from the selected negative positions \(-1,\ldots,-W\) in the two fibers. In each fiber it vanishes on \(e-W\) consecutive positions, more than the number of occupied packets. The square Vandermonde matrix of any sufficiently long consecutive segment on the distinct occupied ratios \(\theta^j\) forces all coefficients on that fiber to vanish. Thus \(p_0x\in p_0R\), giving \(x\in R\). Now at most \(B\) integral packets are nonzero. The \(W=B\) positive checks in each fiber force their coefficients into \(D\) by the same argument. These uses of consecutive evaluations and denominator bounds follow the earlier switch-shell construction. [Integral window argument](../../VANDERMONDE_SWITCH_SHELLS.md)

Each remaining nonzero packet costs at least \(E\), so any word through \(B\) has at most \(2s\) occupied packets. Enumerate all such supports. On each intersect \(U\) with the rational packet span by HNF and solve ordinary SVP if its rank is positive. Once the minimum across supports is known, closest representatives of all residue classes modulo three on each tied section give every tie, since distinct vectors of norm at most the minimum length cannot be congruent modulo three. The support count is at most \(e^{O(s)}\), each rank at most \(2sm=O(\log^2 n)\), and ordinary exact SVP/CVP costs \(2^{O(sm)}\operatorname{poly}(\beta)\). Ideals, roots and intersections have quasipolynomial or smaller written size with a fixed polynomial exponent in the original height. This proves \(\mu(U)\in[E,B]\). For a supplied representative of this same class, reconstruct the deterministic model (use the first eligible primes and roots in the searches) and apply prescribed norm-one generation to its ratio with the source; transport and verify the returned shell. [Ordinary packet search](BOUNDED_COFACTOR_SUBFIELD_PACKET_SEARCH.md) · [Unit normalization](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

## The degree required by every short profile

For every nonzero \(x\) through \(B\), \(h=x\bar x\) is integral, totally positive and belongs to \(D\bar D R\) and \(P_1\). Put \(H=\mathbf Q(h)\), \(d=[H:\mathbf Q]\), and \(Q_1=P_1\cap O_H\). Since \(h\in Q_1\), its principal ideal in \(K\) is also contained in \(Q_1R\). The ideals \(D\bar D R\) and \(Q_1R\) have distinct rational support, so their product divides \((h)\). Their absolute norms in \(K\) are \(u^n\) and \(p_1^{n/d}\), respectively. Indeed \(N_F(D)=p_0^2\), and \(p_1\) splits completely in \(K\). Hence
\[
 B\ge q(x)=\operatorname{Tr}_{K/\mathbf Q}(h)/n
 \ \ge\ |N_{K/\mathbf Q}h|^{1/n}\ \ge\ u p_1^{1/d}.
\]
It follows that \(d\ge\log p_1/\log(B/u)\gg\log^2 n/\log\log n\), since \(B/u\le 8sm\). Scaling the ideal by a norm-one generator preserves every \(h\). The result prices a family of growing normalized minima for which every winning profile exceeds logarithmic degree. It does not give a uniform packet bound on arbitrary unitary ideals, or establish degree \(n/2\) in this asymptotic construction. The latter degree occurs in the four separately verified finite examples. [Full-conductor finite shells](FULL_CONDUCTOR_MINIMA_ON_SPLIT_PRIMES.md)
