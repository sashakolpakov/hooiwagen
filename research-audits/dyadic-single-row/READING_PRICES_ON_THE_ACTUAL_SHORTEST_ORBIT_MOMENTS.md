# Prices of all integer readings on actual shortest-orbit moments

The cap-only fiber test minimizes a sum of expected squared integer residuals over a bank of readings. On most canonical unary classes there is a genuine point of the shortest-word moment hull at which even one nonzero integer reading has squared residual cost of order at least \(\sqrt n\). This applies simultaneously to every bank of ordinary linear readings, even after an input-dependent integral recharting. It describes a limitation of this choice of residual price. An algorithm seeking one shortest word may choose a different query or break the rotational symmetry.

Use the public arithmetic theorem on canonical unary classes. For every sufficiently large dyadic degree \(n\), there are constants \(c,c'>0\) such that on a proportion at least \(1-e^{-c'n}\) of the classes in the canonical subgroup, the following holds. If \(I\) is a representative, \(x\in I\setminus\{0\}\), \(t\in K\setminus\{0\}\), and \(tI\subset R=\mathbb Z[\zeta_{2n}]\), then \(A_K(tx)>c n^{3/4}\), where \(A_K(z)=n^{-1}\sum_\sigma |\sigma z|\). This is the case \(a=1,b=0\) of the integral scalar measurement statement. Use the canonical integral unimodular representative, with its coefficient metric. [Class theorem, statement 2 and its proof](../../IDEAL_CLASS_MINIMUM.md)

Take **any** nonzero ordinary integral reading \(f:I\to\mathbb Z\). Nondegeneracy of the rational trace supplies a unique \(t\in K\) with \(f(z)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(tz)\). For \(0\le j<n\), the coefficient of \(\zeta^j\) in \(tz\) equals \(n^{-1}\operatorname{Tr}(\zeta^{-j}tz)=f(\zeta^{-j}z)\). All are integers on \(I\), so the required \(tI\subset R\) holds even when the reading was obtained from an arbitrary ordinary input basis.

Let \(x\) be any original shortest word and choose \(Y\) uniformly among its \(2n\) signed rotations. They are all shortest, and the mean is zero. The coefficients just identified give
\[
 \mathbb E f(Y)^2 = {q_0(tx)\over n}
 = {1\over n}\left(n^{-1}\sum_{\sigma}|\sigma(tx)|^2\right)
 \ge {A_K(tx)^2\over n}> c^2\sqrt n .
\]
For any integer center \(a\), \(\mathbb E(f(Y)-a)^2=\mathbb E f(Y)^2+a^2\), so altering centers cannot lower this bound. The mean and second moment of \(Y\) define an actual point of \(P_\mu\), with \(\mu=q(x)\). The identical inequality also holds after mixing any number of complete nonzero signed orbits, with arbitrary nonnegative masses of sum one, because the arithmetic theorem applies word by word.

Consequently fixing \(n-k\ge1\) independent original integer readings at this moment has total residual price greater than \((n-k)c^2\sqrt n\), even if one can choose from the entire dual lattice. In particular no such bank gives residual budget \(O(\log n)\) and free dimension \(O(\log^2 n)\) for this query. The obstruction uses an integral point distribution on genuine minimum words, without a hypothetical pseudo-distribution or an assumption on which basis the algorithm will try. It does not bound costs of other cap certificates, of testing a single oriented minimum, or of the separate covariance-column pinning procedure. [Exact cost criterion for the cap-only test](CHOOSING_INTEGER_READINGS_FOR_CAP_ONLY_SEPARATION.md) · [Original moment-hull optimizer](EXACT_ORIGINAL_MOMENT_HULL_SEARCH_WITH_PER_QUERY_COORDINATE_PINS.md)

## An input-defined choice of one representative per orbit

There is a simple change to the target polytope which explicitly excludes this symmetric query. It works for every original module of fixed ring rank and needs no list of shortest orbits. From the nonzero incumbent choose an integer coordinate bound \(R_0\ge1\) on its entire ball, using the inverse Gram. In the given ordinary dimension \(d\), put
\[
        b(y)=\sum_{l=0}^{d-1}(2R_0+1)^l y_l .
\]
This is injective on the integer box \([-R_0,R_0]^d\) by uniqueness of balanced radix expansions. The coefficients have bit length \(O(d\log(2R_0+1))\). Every orbit stays in the box as its physical energy is invariant. No nonidentity power of the primitive scalar fixes a nonzero word. Thus at each \(U\) up to the incumbent, adding the \(2n-1\) integral inequalities
\[
           b(y)-b(J^j y)\ge1\qquad (1\le j<2n)
\]
selects exactly one point per occupied orbit, the unique maximum of \(b\). The convex hull of its lifts has the same nonemptiness decision and the same vertex-encoding bound as the original one. Test these linear inequalities at the mean as additional separating tests. Every original cap exclusion still holds on the selected hull, and a verified original word found outside the selected set also answers the original cap decision. Hence the strong nonemptiness and fiber-search proof still applies, with the same prices on the new run. Its previously problematic zero-mean symmetric query violates the inequalities at once.

If there are \(M_U\) occupied orbits, every genuine query of this selected hull has covariance rank at most \(M_U-1\): it is a mixture of at most \(M_U\) fixed words. The affine space through its mean in the directions of its original covariance contains the supporting words. Thus an exact ordinary fiber solve obtains a word whenever that rank is affordable. In particular at the true first grade with a single orbit, the entire selected hull is one integral lifted vertex. This statement applies to genuine queries; intermediate separating queries and the lower empty grades still require a priced response of their own. The choice of representatives removes the explicit symmetric obstruction without proving a uniform runtime.
