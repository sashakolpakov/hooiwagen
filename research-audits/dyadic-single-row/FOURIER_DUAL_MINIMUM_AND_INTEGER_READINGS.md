# A typical Fourier dual minimum and simultaneous integer readings

Alexander Kolpakov

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(m=n/2\). Take uniform classes in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\), with unitary representatives \(I\bar I=O_K\), their canonical coefficient metric \(G[x]=m^{-1}\sum_{i=1}^m|\sigma_i x|^2\), and the mark \(Jx=\zeta_{2n}x\). Take one complex embedding above each real place. The physical Fourier planes have Euclidean coordinates \(x_i=\sigma_i x/\sqrt m\). These lattices are selfdual. The ensemble size is \(n^{m/2}(2\pi)^{-m}e^{o(n)}\), and outside an exponentially small fraction its squared minimum \(\mu\) is at least \(0.99n/(2\pi e)\). [Canonical ensemble](FLAT_PROFILE_GRADE_AND_SPREAD.md) · [Typical minimum](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#a-typical-minimum-bound-and-common-split-sites)

**Theorem.** Outside a fraction \(e^{-\Omega(n)}\), every nonzero vector \(\ell\) in the physical dual satisfies
\[
                  \sum_{i=1}^m |\sigma_i\ell|\ \ge\ c\,m\sqrt n .
                  \tag{1}
\]
One may take \(c=1/20\) for sufficiently large \(n\). The assertion includes arbitrarily large squared grades. On those classes a flat-profile point can be adjusted to satisfy arbitrary \(k\) rational linear readings jointly in their exact integral image. For \(k\le c_0n/\log n\) with a sufficiently small absolute \(c_0>0\), it can simultaneously retain all scalar shortestness tests and a large positive price throughout a chosen harmonic half-turn. The resulting point lies strictly inside the true origin Voronoi cell.

## Counting profiles without an energy cutoff

For a nonzero \(\ell\in I^\#=I\), \(h=\ell\bar\ell\) is a totally positive integer of \(F\), and \(h_i=\sigma_i h=|\sigma_i\ell|^2\). Suppose \(\sum_i\sqrt{h_i}\le c m\sqrt n\). The arithmetic-geometric mean gives \(N_F(h)\le(c^2n)^m\), even if \(\sum_i h_i/m\) is large. The ideal \(A=(\ell)I^{-1}\) is integral, \(A\bar A=hO_K\), and \(A\) determines \([I]\). At each nonfixed prime pair of exponent \(e\) there are \(e+1\le2^e\) choices. Each contributes \((N P)^e\) to \(N_F(h)\); \(N P\ge2n+1\) because the residue field at an odd prime of \(K\) contains a primitive \(2n\)th root. Each fixed prime, including the dyadic one, contributes at most one choice. Thus each such \(h\) occurs in at most \(2^{m\log(c^2n)/\log(2n+1)}\le2^m\) classes for large \(n\). This applies to all realizations in all unitary representatives. [Ideal allocation formula](FLAT_PROFILE_GRADE_AND_SPREAD.md#exact-finite-average-and-count)

Count possible \(h\) in the ordinary unnormalized real embedding. The basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<m\) is orthogonal of lengths \(\sqrt m,\sqrt{2m},\ldots,\sqrt{2m}\). Its centered fundamental cell has covolume \(n^{m/2}/\sqrt2\) and every displacement \(\delta\) has \(\|\delta\|_2\le m\). Hence
\[
 \sum_i\sqrt{|h_i+\delta_i|}
       \le c m\sqrt n+\sum_i\sqrt{|\delta_i|}
       \le c m\sqrt n+m^{3/4}\|\delta\|_2^{1/2}
       \le U:=c m\sqrt n+m^{5/4}.
\]
The full signed region \(\sum\sqrt{|y_i|}\le U\) has volume \(4^mU^{2m}/(2m)!\), by substituting \(|y_i|=s_i^2\) and integrating \(\prod s_i\) over the simplex. Disjoint cell interiors and Stirling give at most \((e^2c^2\sqrt n)^m e^{o(n)}\) profiles, for fixed \(c>0\). Dividing the class incidence bound by \(|\mathcal H|\) gives at most \((4\pi e^2c^2)^m e^{o(n)}\). This is exponentially small at the stated \(c\). Intersection with the independent typical-minimum estimate still excludes only \(e^{-\Omega(n)}\) of the classes.

## Simultaneous correction in the physical planes

Fix one harmonic plane \(i_0\), and write \(\ell_i=\sigma_i\ell/\sqrt m\). On the classes in (1), \(\sum_i|\ell_i|\ge c\sqrt{mn}\) for every nonzero dual word. The same lower bound up to a factor \(\pi\) holds for the weighted sum
\[
              D(\ell)=\sum_{i\ne i_0}|\ell_i|+|\ell_{i_0}|/n.
\]
Indeed choose \(a\) with \(a k_0\equiv1\bmod 2n\) when the target embedding sends \(\zeta\) to \(\exp(\pi i k_0/n)\). The dual word \((1-J^a)\ell\) is nonzero; its multiplier has absolute value at most \(\pi/n\) on the target plane and at most 2 on all others. Apply (1) to this word.

Set \(R=\sqrt{\mu/(16m)}\), bounded below by an absolute constant on these classes. Let \(U_R\) be the product of centered closed physical discs of radii \(R\) off the target and \(R/n\) on it. Its support function is \(R D(\ell)\). For a rational linear map \(A\) of rank \(k>0\), let \(P=AI\), a lattice in its \(k\)-dimensional real span. Every nonzero dual functional of \(P\) pulls back to a nonzero element of \(I^\#\). The polar first minimum for \(A U_R\) is therefore at least \(cR\sqrt{mn}/\pi\), with ordinary duality in the image. Banaszczyk's symmetric convex-body covering transference inequality gives
\[
         \rho(P,A U_R)\ \le\
                \frac{C k\log(2+k)}{cR\sqrt{mn}/\pi}
                =:\eta .
\]
The argument also applies if \(A U_R\) has a different norm from any of the original discs. Its support function on an image functional is the pullback support, and the covering theorem uses the image dimension. Hence for every \(x_0\) there is \(x\in x_0+\eta U_R\) with \(Ax\in AI\). No requirement that \(x\in I\) was used. At \(k=0\) use \(x=x_0\). [Banaszczyk, *Inequalities for convex bodies and polar reciprocal lattices in \(\mathbb R^n\) II*](https://doi.org/10.1007/BF02711514)

## Flat profiles in the harmonic graph test

Choose \(|(x_0)_i|=R\) in every physical plane. In the target plane choose the angle so that the \(n\) consecutive evaluations of the chosen normalized harmonic are positive with smallest value \(R\sin(\pi/(2n))\); use the order given by \(J^a\) above. Take \(c_0\) small enough that the displayed \(\eta\le1/16\). Each \(|x_i|\) then lies in \([(1-\eta)R,(1+\eta)R]\), with target-plane displacement at most \(\eta R/n\). In particular \(G[x]\le(1+\eta)^2\mu/16<\mu/4\), so every rotation satisfies the full origin Voronoi inequalities strictly for all nonzero lattice competitors.

For \(0\ne f\in O_K\), its ordinary squared coefficient norm is \(q_0(f)=m^{-1}\sum_i|\sigma_i f|^2\), a positive integer equal to one exactly for signed powers of \(\zeta\). All other scalars satisfy
\[
      G[f x]\ \ge\ m(1-\eta)^2R^2 q_0(f)
               \ >\ m(1+\eta)^2R^2\ \ge\ G[x].
\]
Roots of unity give equality by isometry. This single \(x\) therefore passes every scalar comparison.

Use a harmonic graph chart in which the graph price row \(v/\tau\), \(\tau=\|v\|_{G^{-1}}\), and each positively normalized coordinate covector are within \(1/(100n^2)\) of the chosen unit target harmonic in the physical dual norm. The backwards triangular construction gives this accuracy for all rows simultaneously: every unnormalized coordinate is \(u+\beta_i\) or \(u\), with identical leading term of degree \(D-1\) and lower terms of degree at most \(D-2\) in the scale. The rational alignment and chart changes cost polynomially many bits. At \(x\), the harmonic readings of every indicated rotation are at least \(R\sin(\pi/(2n))-\eta R/n\). Replacing the harmonic by any aligned unit row costs at most \((1+\eta)\sqrt m R/(100n^2)\). Thus \(x\) lies in the positive rotation cone and all its rotated prices are at least \(c_1\tau\sqrt\mu/n^{3/2}\) for an absolute \(c_1>0\). [Harmonic chart construction and comparison tests](HARMONIC_GRAPH_PRICE_SEARCH.md)

This proves an obstruction for the relaxation that chooses any rational \(A\) and requires the exact joint reading \(Ax\in AI\). The single point meets all the stated constraints for that \(A\). It has squared energy strictly below the lattice minimum. A separate lower bound imposing the true grade, exact full lattice membership, or a procedure selecting a winning word has different requirements.
