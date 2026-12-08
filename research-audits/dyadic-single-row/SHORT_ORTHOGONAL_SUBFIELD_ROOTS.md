# A marked neighbor with roots perpendicular to a shortest source vector

Alexander Kolpakov

Let \(L\) be an even positive definite unimodular lattice with integral Gram and integral isometry \(J\) satisfying \(J^n=-1\), where \(n\) is a power of two. Write \(D=rn\) for the ordinary dimension and \(S\) for the written bit length. Fix a dyadic divisor \(2\le m\mid n\), put \(\omega=\zeta_{2m}\), \(E=\mathbb Q(\omega)\), and let \(T=J^{n/m}\) act as \(\omega\). Assume \(D/m\ge3\). Squared lengths are used throughout.

**Theorem.** From the written input and an integer cap \(B\ge1\) one can list rational vectors \(u\), an even unimodular \(O_E\)-lattice \(N_u\) commensurate with \(L\) for each \(u\), and the saturated source sections \(M_u=L\cap(Eu)^\perp\). The vectors \(u,Tu,\ldots,T^{m-1}u\) have Gram \(2I_m\) in \(N_u\). Every source word of squared length at most \(B\) belongs to some \(M_u\), and on that branch the word lies in \(L\cap N_u\). Thus if \(B\ge\mu(L)\), then \(\min_u\mu(M_u)=\mu(L)\), and a minimizing vector of any source section attaining this value is a genuine source solution.

After acquiring a spanning short frame, the entire construction takes deterministic time
\[
  \exp\!\big(O(m^2+m\log((D+2)(B+2)))\big)\operatorname{poly}(S,\log(B+2)).
\]
At fixed original rank \(r\), the frame costs \(2^{O_r(\log^2(2D))}\operatorname{poly}(S)\) expected quantum time. One may take \(B=D\) by Minkowski's cube bound. Thus for \(m=O(\log D)\) the list costs \(2^{O_r(\log^2(2D))}\operatorname{poly}(S)\) including every unsuccessful branch. The ordinary dimension of a section is \(D-m\). Its guaranteed marking has field degree \(m\) and rank \(D/m-1\).

## An orthogonal binary Hermitian space

Each ordinary sublattice of \(L\) has positive integral Gram determinant. Since \(L\) is unimodular, its canonical filtration has only slope one. Theorem B(b) gives \(D\) independent integral vectors of length at most \((\sqrt D+7)^2/(2\pi)<10D\). Rank and the latter length bound can be checked in the supplied Gram. A previously known frame with this bound also suffices. Select three \(E\)-independent columns \(b_1,b_2,b_3\) by checking rational ranks of \(T\)-orbits. They exist since the original frame spans. [Published short-frame bound and runtime](../../PUBLISHED_BOUNDARY.md)

Use the \(E\)-Hermitian form
\[
                  h(a,b)=\sum_{j=0}^{m-1}\langle a,T^jb\rangle\,\omega^j.
\]
Its constant coefficient is the physical pairing. The wrap \(T^m=-I\) gives \(h(Ta,b)=\omega h(a,b)\) and \(h(b,a)=\overline{h(a,b)}\). It is positive definite at each conjugate pair of embeddings, as follows by restricting the positive real Gram to that factor of \(E\otimes\mathbb R\).

For each \(i\) enumerate an element \(c_i\in O_E\) with every power-basis coefficient in \([-H,H]\), where \(H=\lceil10D\sqrt B\rceil\). There are at most \((2H+1)^{3m}\) triples. For every \(w\) through the cap the list includes \(c_i=h(b_i,w)\), by Cauchy–Schwarz. For each triple form the kernel of \(\sum_i z_i c_i=0\) in the span of the three columns. For a nonzero row with pivot \(c_p\), the vectors \(c_p b_i-c_i b_p\), \(i\ne p\), are an independent pair in its kernel. For a zero row use any two columns. On the branch belonging to \(w\), their entire \(E\)-span is physically perpendicular to \(w\).

Given this pair \(a,b\), replace \(b\) by \(h(a,a)b-h(b,a)a\). The pair remains independent and becomes Hermitian orthogonal. Its diagonal entries \(A=h(a,a)\) and \(C=h(b,b)\) are totally positive in \(O_F\), where \(F=E^+\). All the input coefficients \(h(b_i,b_j)\) are bounded by \(100D^2\). The construction uses a constant number of additions and negacyclic products, each product multiplying the coefficient sup bounds by at most an additional factor \(m\). Consequently \(A,C\) have coefficient bit length \(O(\log((D+2)(B+2)))\). The same bound holds in the real integral basis \(1,\omega^j+\omega^{-j}\) for \(1\le j<m/2\), since these coefficients are read off a conjugation-invariant power-basis vector.

## Finding the root with a uniform height bound

Write \(d=[F:\mathbb Q]=m/2\), so \(E=F(i)\). Over \(F\) consider
\[
       Q(X)=A(X_1^2+X_2^2)+C(X_3^2+X_4^2)-2X_5^2.
\]
This form is isotropic. Indeed the first four terms, divided by \(A\), are the reduced norm of the quaternion algebra \((-1,-C/A)_F\). The target \(2/A\) is totally positive, hence is a reduced norm by Hasse–Schilling. Equivalently, the five-variable form is isotropic at every finite completion and is indefinite at every real place. Definiteness of the first four terms forces \(X_5\ne0\) at every nonzero zero. [Voight, *Quaternion algebras*, Theorem 14.7.4](https://doi.org/10.1007/978-3-030-56694-4_14)

Here is an explicit search bound that allows \(m\) to grow. Give \(\Lambda=O_F^5\) its ordinary Euclidean coefficient norm in the real basis above. Multiplication in \(F\otimes\mathbb R\) satisfies \(\|xy\|\le4d\|x\|\|y\|\) by the cosine product identity. Among isotropic \(F\)-lines choose one with least covolume \(\mathcal D\) of its intersection with \(\Lambda\). The squared covolumes are positive integers, so the minimum exists. Ordinary LLL gives a nonzero \(x\) in that intersection with \(\|x\|\le2^{d/4}\mathcal D^{1/d}\). The orthogonal projection of \(\Lambda\) off the real span of the line has covolume \(\mathcal D^{-1}\). It has a nonzero vector \(e\) of length at most \(2^d\mathcal D^{-1/(4d)}\). Lift \(e\) to \(y\in\Lambda\).

Write \(Q(x,y)\) for the associated bilinear form. The integral vector
\[
     z=Q(y)x-2Q(x,y)y=Q(e)x-2Q(x,e)e
\]
is isotropic. The second equality uses \(y-e\in(F\otimes\mathbb R)x\). If \(z=0\), independence of \(x,y\) over \(F\) gives \(Q(y)=Q(x,y)=0\). This would give a totally isotropic plane in real signature \((4,1)\). Thus the \(d\) real integral basis multiples of \(z\) bound the covolume of another isotropic line. Put
\[
       H_0=\max(2,\|A\|_1,\|C\|_1),\qquad P=3(4d)^4H_0\,2^{3d}.
\]
Multiplication and Cauchy–Schwarz give \(\|z\|\le3(4d)^3H_0\|x\|\|e\|^2\), so minimality implies \(\mathcal D\le(4d\|z\|)^d\le P^d\sqrt{\mathcal D}\). Consequently the coordinates of \(x\) have absolute value at most \(2^dP^2\). Enumerating this integer box in \(5d\) coordinates finds a zero of \(Q\) in \(\exp(O(d^2+d\log H_0))\) bit operations up to polynomial input factors. This argument uses existence of an isotropic line only in the proof of the search bound. [Coefficient-space reflection and covolume calculation](../../SATURATED_COEFFICIENT_EMBEDDING.md#constructive-small-representatives)

For any zero returned by that search, form
\[
      u=\frac{(x_1+i x_2)a+(x_3+i x_4)b}{x_5}.
\]
Then \(h(u,u)=2\). Its coefficient identities give \(\langle T^ju,T^ku\rangle=2\delta_{jk}\) for \(0\le j,k<m\). The rational integer \(d_0=|N_{F/\mathbb Q}(x_5)|\) clears the denominator of \(u\) in \(L\). In particular \(\log(1+d_0)=O(d(d+\log H_0))\) since each conjugate of \(x_5\) is bounded by \(2d\) times its coefficient sup norm. Rational field operations and integer normal forms therefore have polynomial written bit cost per output.

## The neighbor and the source section

Let \(U=O_Eu\), \(H'=(L+U)^\#\), and \(N_u=H'+U\). Self-duality of \(L\) identifies \(H'\) with the elements of \(L\) pairing integrally with \(U\). Because \(U\) has Gram \(2I_m\), \(U\cap L\subset H'\). It follows that
\[
        [N_u:H']=[L+U:L]=[L:H']\le d_0^m,\qquad N_u\cap L=H'.
\]
Every vector of \(N_u\) has even squared norm by the pairings in this sum. The index identity gives covolume one. All these lattices are stable under \(T\). Bases, Gram matrices, markings and \(M_u\) are obtained by integer kernel and normal-form calculations. On the branch with \(c_i=h(b_i,w)\) for all three columns, \(w\) is perpendicular to \(U\) and belongs to \(H'\). For a cap containing a shortest word this proves the claimed minimum over source sections. An existing source-shell algorithm finds an ordinary neighbor with a root at a polynomial prime. The coverage here imposes orthogonality to each candidate source word and keeps the stated \(O_E\)-action. [Source-shell neighbor construction](SOURCE_SHELL_ROOT_NEIGHBOR.md)

In particular, if \(m\) properly divides the dyadic integer \(n\), then \(D/m\) is even and \(v_2(D-m)=v_2(m)\). Any dyadic cyclotomic field acting on the section must have degree dividing \(D-m\). The available field degree \(m\) is already the largest power of two dividing its ordinary dimension. Taking \(m=O(\log D)\) therefore leaves growing field rank. Taking \(m\) proportional to \(D\) incurs the cost of finding the \(3m\) readings. The list identifies a collection containing a minimum-bearing section. Computing its minimum still requires an algorithm in the inherited metric.

## A shorter vector in the neighbor complement

For every dyadic \(m\mid n\) with \(n\ge4m\), let \(L\) be the orthogonal sum of \(n\) copies of the Leech lattice, with \(J\) the signed cycle on the copies. It is even unimodular of original field rank 24 and squared minimum four. The shift \(T\) has \(n/m\) disjoint cycles of copies. Take copies \(h,k,w\) of the same minimum in three distinct cycles. Set \(u=(k-h)/2\). Its \(m\) rotations have Gram \(2I_m\), and \(w\in M_u\). Also \(h\in H'\), since its only nonzero pairing with these rotations is \(\langle h,u\rangle=-2\). Consequently \(v=(h+k)/2=h+u\) is a root of \(N_u\) perpendicular to the entire \(Eu\). It is outside \(L\), since \(h,k\) are primitive in separate copies. The two squared minima are exactly
\[
              \mu(N_u\cap(Eu)^\perp)=2,\qquad \mu(M_u)=4 .
\]
In fact the \(m\) rotations of \(v\) give independent classes of order two modulo \(M_u\), by their disjoint block supports. The ambient index is at most \(2^m\), so the index of \(M_u\) in the neighbor complement is exactly \(2^m\). Thus even a known root orbit perpendicular to a true minimizer does not justify dropping the original membership test. [Leech lattice and its normalization](https://annals.math.princeton.edu/2017/185-3/p08)
