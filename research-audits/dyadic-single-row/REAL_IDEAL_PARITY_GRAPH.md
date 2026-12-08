# Exact shortest vectors by pairing two real ideal-lattice cosets

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(F=K^+\), \(m=n/2\), \(R=O_K\), \(S=O_F\), and \(i=\zeta^{n/2}\). A positive rational Gram \(G\) and its integral isometry acting by \(\zeta\) specify a rank-\(r\) marked lattice \(L\) of ordinary dimension \(D=rn\). Two ordinary lattices of dimension \(D/2\), a common metric, and an explicit permutation of their coset labels suffice to recover an exact shortest vector. The operation works with arbitrary projective modules and arbitrary invariant metrics.

## The two real coordinates

Take a rational \(K\)-basis from independent orbits of written basis words. The nondegenerate trace pairing recovers the Hermitian matrix from the written bilinear form and the pairings of marked translates. Hermitian elimination over \(K\) diagonalizes it with diagonal entries \(\alpha_j\in F\) totally positive. Positivity follows separately at each complex place by extending the positive rational form to the reals. Keep all the original lattice columns in the new coordinates. For fixed rank, these basis solves, field operations, and the integer normal forms below have polynomial bit cost. No integral orthogonalization is required.

Write \(\Omega=2L/(1+\zeta)\subset K^r\) in this chart. For \(z=u+iv\in\Omega\) with \(u,v\in F^r\), put \(\beta_j=\alpha_j|1+\zeta|^2/4\). There is an exact isometry

\[
 q((1+\zeta)z/2)=q_\beta(u)+q_\beta(v),\qquad
 q_\beta(u)=\operatorname{av}_F\sum_{j=1}^r\beta_j u_j^2 .
\]

The projected module \(T=\operatorname{Re}\Omega\) also equals \(\operatorname{Im}\Omega\), since \(i\Omega=\Omega\). The module \(A=\Omega\cap F^r\) is the pure real axis, and \(iA\) is the pure imaginary axis. Both \(T,A\) have rank \(rm\) over the integers. Each \(u\in T\) has one possible imaginary coset modulo \(A\). Its label depends only on \(u\bmod A\), so it defines an \(S\)-linear map \(\eta:T/A\to T/A\). The rotation \((u,v)\mapsto(-v,u)\) gives \(\eta^2=-1\). In particular the map is bijective. The full source is exactly

\[
 \{(u,v)\in T^2:[v]=\eta[u]\}.
\]

Compute the projections, pure axes and lifts of a basis of \(T\) by integer normal forms after clearing rational denominators. Those lifts give the matrix of \(\eta\) on the finite group. This construction needs no symmetry of the original module under conjugation.

## A priced joint operation

For \(s\in T/A\) put \(f(s)=\min_{u\in s}q_\beta(u)\). Ordinary CVP in \(A\) gives both its exact value and a lift. The original squared minimum is

\[
 \mu=\min\{\mu_\beta(A),\ \min_{s\ne0}(f(s)+f(\eta s))\}.
\]

For each queried label, solve both cosets and put their two minimizing lifts through the displayed isometry. The lifts form an actual source word. Start with a shortest pure word in \(A\). Generate the Voronoi-relevant vectors of \(T\) in metric \(q_\beta\). From zero, use a minimum heap of distinct labels keyed by exact \(f\). At each extracted label, price its coupled word if nonzero, update the incumbent, and insert unvisited neighbors obtained by adding each relevant vector modulo \(A\). A minimizing lift of any nonzero label is outside the zero Voronoi cell of \(T\), since the lift is itself a nonzero point of \(T\). Some facet inequality is strictly violated. Subtracting its relevant vector gives a label of strictly smaller cost. This proves the heap extracts in nondecreasing cost, including across ties.

For one shortest word stop once twice the next key is at least the incumbent, or the heap is exhausted. Every improving label pair has a cheaper side with \(2f<\text{incumbent}\), and extracting either side prices the same pair since \(f(-s)=f(s)\). For all minimizing labels continue through equality. The number of extracted labels is at most \(1+L_\mu\), where \(L_\mu=\#\{s:f(s)\le\mu/2\}\). Indeed a winning pair is tested by the time its cheaper side is extracted, and the pure minimum is already available. Each extraction generates at most \(2(2^{D/2}-1)\) neighbor probes. Including the full Voronoi preprocessing, failed probes, both exact CVPs and witness recovery, the deterministic bound is \(2^{O(D/2)}(1+L_\mu)\operatorname{poly}(\text{input bits})\). Exact comparisons use rational squared norms. The unrestricted quotient-label scan can alternatively be capped at \([T:A]\). [Micciancio–Voulgaris exact lattice algorithms](https://epubs.siam.org/doi/10.1137/100811970) · [Earlier search on two scalar prime tracks](PRIME_TWO_TRACK_SELECTION.md)

## Unary ideals extended from the real field

Suppose in a known scalar chart \(I=tJR\), with \(J\) any fractional \(S\)-ideal. Divide \(I\) by \(t\) and multiply its original metric coefficient by \(t\bar t\). No restriction on the resulting positive coefficient is needed. Since \(\zeta^2=(\zeta+\bar\zeta)\zeta-1\), we have \(R=S\oplus\zeta S\), and every word is \(x=a+\zeta b\) for \(a,b\in J\). The two real coordinates above are

\[
 u=a+b,\qquad v=c(a-b),\qquad c=\frac{1-\zeta}{i(1+\zeta)}\in S^\times .
\]

The quotient defining \(c\) is real, and \(1+\zeta\) and \(1-\zeta\) generate the unique prime over two. It follows directly, including the converse by dividing \(u\pm c^{-1}v\) by two, that \(T=J,\ A=2J,\ \eta(s)=cs\bmod 2J\). In particular the graph has exactly \(2^m\) labels. The pure-axis answer costs \(4\mu_\beta(J)\). Every mixed winner has a cheaper arm of cost at most \(2\mu_\beta(J)\) and both arms cost at most \(3\mu_\beta(J)\). Those caps hold for all condition numbers.

There is a second exact readout here. For the purpose of improving the pure answer, one side must cost strictly less than \(2\mu_\beta(J)\). Every such nonzero coset minimizer is Voronoi-relevant for \(J\). Indeed, if \(u'\ne\pm u\) in the same parity class is another minimizer, \(u+u'\) and \(u-u'\) are both nonzero in \(2J\). The parallelogram identity forces \(q_\beta(u)\ge2\mu_\beta(J)\). The parity-coset characterization of relevant vectors now applies. Enumerate the at most \(2(2^m-1)\) relevant vectors of \(J\), test each partner coset \(cu+2J\) by exact CVP, and retain the pure answer if nothing beats it. This recovers one actual shortest word in \(2^{O(m)}\operatorname{poly}(\text{input bits})\), uniformly in the metric. A mixed tie at the pure cost need not be visited by this second procedure.

For \(n\ge4\), the fixed labels of multiplication by \(c\) are exactly \(\sqrt2 J/2J\). Write \(c=i-2i/(1+\zeta)\) and normalize \(v_\pi(1-\zeta)=1\). Then \(v_\pi(i-1)=n/2<n-1=v_\pi(2/(1+\zeta))\), hence \(v_\pi(c-1)=n/2\). In \(F\) the corresponding valuation is \(m/2\), while the valuations of \(2,\sqrt2\) are \(m,m/2\). This proves the fixed-label formula. Every nonzero fixed label costs at least \(2\mu_\beta(J)\) on each arm and cannot improve the pure answer. The preceding algorithm also covers \(n=2\) without using this formula.

## Which phases permit the parity quotient

A conjugation-stable unary ideal extends from \(F\) after removing one power of the dyadic generator if necessary. At every odd place this follows from conjugation stability and relative ramification index one. At the unique dyadic prime write its exponent as \(2a+\epsilon\). More generally, a change of scalar chart puts \(I\) in this case precisely when \(I/\bar I\) is principal. Necessity follows by dividing a conjugation-stable ideal by its conjugate. Conversely a generator \(u\) has \(u\bar u\) a totally positive real unit, a square \(v^2\) in the real dyadic cyclotomic field. The norm-one generator \(c_0=u/v\) is \(z/\bar z\), with \(z=1+c_0\) if \(c_0\ne-1\), and \(z=i\) otherwise. Then \(I/z\) is conjugation-stable. The prescribed-generator algorithm on \((I/\bar I,1)\) tests this gate and returns a suitable generator in polynomial time. A supplied nonzero word cannot alter the ideal class of \(I/\bar I\). [Norm-one prescribed generators and computational cost](REFLECTION_CHILD_PRICING.md) · [Positive units and realization](NAMED_PROFILE_FIELD_REALIZATION.md)

For arbitrary \(I\), put \(H=[T:A]\), \(D_0=[I:I\cap\bar I]\), and \(\epsilon=v_\pi(2I/(1+\zeta))\bmod 2\). The quotient also has size \(H=[\Omega:A+iA]\). Multiplying by \(2/(1+\zeta)\) changes the ratio with its conjugate only by a root of unity. Applying the orthogonal index formula to \(\Omega\) gives

\[
 H=2^{m-1+\epsilon}D_0.
\]

In a rotated chart \(I/t\), the defect \(D_0\) becomes \([I:I\cap (t/\bar t)\bar I]\). Odd-prime mismatches therefore enter the actual coupling. Real norm profiles at a half-conductor cut use products of conjugates. Here the retained data are the signs and partner labels of two linear projections. [Orthogonal index formula](REFLECTION_CHILD_PRICING.md) · [Half-norm profile method](../../HALF_NORM_PROFILES_AT_ONE_MINIMUM.md) · [Earlier signed-reading fibers](COMPLEMENTARY_SIGNED_READINGS.md)

## An actual cost of ordering by one arm

In unary put \(g=(\det G)^{1/n}\). In the paired real metric \(\operatorname{covol}(\Omega)=g^{n/2}\). Its index in \(T^2\) is \(H\), so \(\operatorname{covol}_\beta(T)=g^{n/4}/\sqrt H\). Every nonzero \(a\in A\) costs at least \(\mu\) since its pure word is allowed. A translate of the real ball of radius \(\sqrt\mu/4\) contains at least its volume divided by \(\operatorname{covol}_\beta(T)\) points of \(T\), by averaging translates. They are distinct modulo \(A\) because their pairwise distances are at most \(\sqrt\mu/2\). Subtracting one of them yields equally many distinct labels with \(f(s)\le\mu/4\). The real unit ball contains a cube of side \(2/\sqrt m\), whence

\[
 \#\{s:f(s)\le\mu/4\}\ \ge\
 \sqrt H\left(\tfrac12\sqrt{\mu/(mg)}\right)^m .
\]

The heap visits these keys even with the true positive minimum as initial incumbent. On all but an \(\exp(-\Omega(n))\) fraction of canonical unitary classes the canonical inputs have \(\mu\ge cng\) and, simultaneously for every choice of scalar phase, \(D_0\ge n^{n/4}e^{-O(n)}\). Thus this particular readout visits at least \(n^{n/8}e^{-O(n)}\) genuine cheap labels on those inputs. The argument leaves open algorithms that price matched labels collectively and the unrestricted quasipolynomial first-minimum problem. [High-minimum canonical representatives](../../IDEAL_CLASS_MINIMUM.md) · [Uniform reflection-defect bound](REFLECTION_CHILD_PRICING.md)
