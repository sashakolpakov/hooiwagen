# Shortest vectors across lower-field blocks in even unimodular lattices

There are positive even unimodular lattices of ring rank eight and dyadic field degree \(n\) for which **every shortest vector uses a positive fraction of the blocks in every orthogonal chart cycled by the marked scalar**. The chart may depend on the whole input or on the shortest vector. A second result allows nonorthogonal charts. There is a linear tradeoff between the number of occupied blocks and the number of nonzero block diagonals of the Hermitian Gram matrix. On this family the obstruction persists even if the selected span is only asked to approximate a minimum within a fixed relative Euclidean error. Algorithms using dense pairings can fall outside both bounds.

## A rank-eight family and its profiles

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(J=\zeta_{2n}\). Use the coefficient norm \(q(x)=\operatorname{Tr}(x\bar x)/n\). Let \(\mathcal H_n\) be the image of \(C\mapsto C/\bar C\) on the ideal class group. For each class choose \(I=A/\bar A\) in that class. Take the ordinary integral tensor product
\[
                 L=I\otimes_{\mathbb Z} E_8,\qquad J_L=J\otimes 1.
\]
Since \(I\bar I=R\), \(I\) is unimodular. The tensor Gram is even integral and unimodular. It has integer dimension \(8n\), conductor \(2n\), and field rank eight. A polynomial-bit choice of \(I\) exists in each class, so the Gram and action of \(L\) also have polynomial bit length. Kitaoka's E-type theorem for a factor of rank at most 43 gives the full shell \(x\otimes v\), with \(x\) shortest in \(I\) and \(v\) a root of \(E_8\). In particular \(\mu(L)=2\mu(I)\le 2n\). On all but a fraction \(e^{-\Omega(n)}\) of the classes, \(\mu(I)\ge c n\) for an absolute \(c>0\), so these lattices are rootless and their squared minima grow linearly. This family is already unimodular at the original conductor. [Class estimates, canonical metrics and input size](IDEAL_CLASS_MINIMUM.md) · [Tensor-shell theorem used in the general lift](manuscript/src/dyadic-decoding/unimodular-general.tex)

Fix a basis of \(E_8\), with Gram \(G_8\), and write
\[
             H(a,b)=a^{\mathsf T}G_8\bar b\quad(a,b\in K^8).
\]
The coefficient Euclidean product is \(\operatorname{Tr}(H(a,b))/n\). For \(y=x\otimes v\) in the first shell, \(H(y,y)=2\sigma\), where \(\sigma=x\bar x\in R\). Its coefficients are the integral correlations
\[
       (2\sigma)_j=\langle y,J^j y\rangle,\qquad |(2\sigma)_j|\le2n .
\]
Each one of these profiles accounts for at most \(e^{O(n)}\) classes. Indeed \(B=(x)I^{-1}\) is integral, has class \([I]^{-1}\), and \(B\bar B=(\sigma)\). The totally positive \(\sigma\) has norm at most \(n^n\) by AM–GM. Each odd prime ideal has norm at least \(2n+1\), so the sum of its odd valuation multiplicities is \(O(n)\). The unique dyadic prime has multiplicity \(O(n\log n)\). Hence \((\sigma)\) has at most \(e^{O(n)}\) integral ideal divisors. The same count works if each class chooses its representative after seeing the proposed chart. The class estimate gives \(|\mathcal H_n|\ge n^{n/4}e^{-O(n)}\). [Divisor count and relative class number](IDEAL_CLASS_MINIMUM.md)

## Orthogonal charts, including charts chosen from the input

For \(m\mid n\), put \(e=n/m\), \(E=\mathbb Q(J^e)\). A chart consists of an \(E\)-linear rational subspace \(U\subset K^8\) with
\[
                       K^8=\mathop{\perp}_{j=0}^{e-1}J^j U.
\]
Its \(E\)-rank is eight. Such charts always exist. For \(U=E^8\), distinct translates have disjoint coefficient supports, and the constant matrix \(G_8\) preserves this orthogonality. Intersecting any rational sum of blocks with \(L\) gives a full lattice in that sum. The bound below allows arbitrary rational block choices and any index of these intersections.

**Theorem 1.** Fix \(0<\epsilon<1/4\). Except for a fraction \(\exp(-\epsilon n\log n+O_\epsilon(n))\) of the classes in \(\mathcal H_n\), the following holds simultaneously for every \(m\), every such chart and every shortest vector \(y\). For any \(s\) blocks with \(8ms\le(1/4-\epsilon)n\), the distance from \(y\) to their real span is greater than \(1/(16\sqrt{2n})\). Thus for \(\epsilon=1/8\) an exact representative requires more than \(e/64\) occupied blocks. Adding any number of saturated children of that size cannot cover a minimum.

First, \(H(U,U)\subset E\). For \(u,v\in U\), let \(h=H(u,v)=\sum_{l<e}J^l h_l\), \(h_l\in E\). For \(1\le j<e\) and every \(a\in E\), the pairing of \(u\) with \(J^j a v\) is zero. Its trace equals \(\operatorname{Tr}_{E/\mathbb Q}(h_j\bar a)/m\) after normalization, since \(\operatorname{Tr}_{K/E}(J^{l-j})=0\) for \(l\ne j\). Nondegeneracy forces \(h_j=0\). In particular, the Hermitian profile of a vector on positions \(S\) occupies only the lower-field bands \(S-S\bmod e\).

A metric counting argument gives the stronger linear bound in the theorem. Over the reals, \(U\) with its restricted positive metric is equivariantly isometric to eight standard \(E\) coefficient blocks under \(J^e\). For \(m>1\), decompose the real representation into the distinct conjugate embedding pairs of \(E\). Each primitive rotation occurs with multiplicity eight, since \(U\) is free of rank eight over the field \(E\). On each pair a unitary identification carries the invariant positive metric to the standard one. At \(m=1\) the action is minus the identity. Extending the isometry by \(J^j\) on block \(j\) gives an isometry of the entire chart to one fixed real model, including the wrap by \(J^e\). It preserves every scalar correlation. The isometry need not preserve integral coordinates.

In that model fix \(s\) positions. Their span has real dimension \(d=8ms\). Set \(T=\sqrt{2n}\). If \(y\) is within \(1/(16T)\) of the span, its projection \(z\) has norm at most \(T\) and every correlation differs from the original by at most \(2T\|y-z\|\le1/8\). Choose one such \(z\) per distinct integral profile. Two different profiles give a correlation difference on their projections of at least \(3/4\), so the projections are separated in Euclidean norm by at least \(3/(8T)\). Balls of radius \(3/(16T)\) about them are disjoint in the enlarged \(d\)-ball. There are at most \((1+16T^2/3)^d\) profiles for these positions. Sum over at most \(2^e\) subsets and \(1+\log_2 n\) degrees, and multiply by the divisor bound. The proportion is at most
\[
        n^{(1/4-\epsilon)n-n/4}e^{O_\epsilon(n)} .
\]
The count covers all choices of the initial subspace at once, because the real model is common and the rounded correlation records the original class up to the divisor count.

## Charts with nonorthogonal blocks

Take a fixed number \(a\) of directions \(u_1,\ldots,u_a\in K^8\). Fix subsets \(S_0,T_0\subset\mathbb Z/e\mathbb Z\) of sizes \(s,h\). Consider candidates of the form
\[
    z=\sum_{i=1}^a u_i w_i,\qquad
    w_i\in\sum_{j\in S_0}J^j(E\otimes_{\mathbb Q}\mathbb R),
    \qquad H(u_i,u_k)\in\sum_{b\in T_0}J^b E \quad(1\le i,k\le a).
\]
All directions, supports, coefficients and their heights may depend on the input. No independence or orthogonality of the \(u_i\) is assumed. If \(U\) is their \(E\)-span, the possible offsets at which \(U\) and \(J^jU\) have nonzero Euclidean pairing are precisely the union of the bands of their Hermitian Gram entries. This follows by the relative trace calculation above. In particular every cyclically ordered block chart with at most \(h\) interacting block offsets satisfies the displayed condition. Coordinate blocks themselves give examples with \(h=1\).

**Theorem 2.** Fix \(a\) and \(0<\epsilon<1/4\). On all but a fraction \(\exp(-\epsilon n\log n+O_{a,\epsilon}(n))\) of the classes, no shortest vector is within \(1/(16\sqrt{2n})\) of any such candidate with
\[
                         m(as+a^2h)\le(1/4-\epsilon)n .
\]
For eight generating vectors, \(\epsilon=1/8\) gives \(8s+64h>e/8\) for any minimum-containing choice. In particular, for a polylogarithmic lower-field degree, allowing arbitrary nonorthogonal charts with polylogarithmically many interacting offsets still forces a linear fraction of the \(e\) blocks to be occupied. Equivalently a solution with few occupied blocks must use many interacting offsets. This statement concerns interaction *support*. A structured calculation can sometimes process a dense Gram using few operations.

To prove it, hold just \(m,S_0,T_0\) fixed. Treat the \(m\) real coefficients of each allowed \(E\)-block of every \(w_i\) and every \(H(u_i,u_k)\) as free real variables. This gives at most \(D=m(as+a^2h)\) variables, with no bound on their values. The \(n\) coefficients of
\[
                   H(z,z)=\sum_{i,k}H(u_i,u_k)w_i\bar w_k
\]
are polynomials of total degree at most three in those variables. Dependences imposed by positive definiteness or rationality only reduce the set of possible coefficient arrays.

If \(\|y-z\|\le1/(16T)\) with \(T=\sqrt{2n}\), each coefficient of \(H(z,z)\) differs from its corresponding integral correlation of \(y\) by at most \((2T+1/(16T))/(16T)<1/4\). Subtract all half-integer thresholds between \(-2n-1\) and \(2n+1\) from each of the coefficient polynomials. At most \(M=O(n^2)\) polynomials result. On the parameters under consideration their strict signs identify all the original correlations. Warren's sign-pattern theorem bounds their number by \((12\mathrm e M/D)^D\) for \(1\le D\le M\). The constant-polynomial case contributes at most one profile. For \(D\le(1/4-\epsilon)n\), monotonicity of \(v\log(12\mathrm e M/v)\) up to this endpoint bounds the number by \(n^{(1/4-\epsilon)n}e^{O_\epsilon(n)}\). There are at most \(4^e\) choices of the two masks and \(1+\log_2 n\) degrees. Charge each attained profile to its possible ideal classes exactly as above to conclude. [Warren, *Lower bounds for approximation by nonlinear manifolds*](https://doi.org/10.1090/S0002-9947-1968-0226281-1) · [Precise strict-sign formulation, Proposition 5.4](https://web.math.princeton.edu/~nalon/PDFS/tools1.pdf#page=17)

A variant permits different masks on each of the \(a\) coefficient words and each of the \(a^2\) Gram entries. Count \(m\) variables per occupied band in each individual mask. The number of possible mask tuples is at most \(2^{(a+a^2)e}=e^{O_a(n)}\), so the same parameter threshold applies. A fixed affine offset can be written as another \(u_i\) with \(w_i=1\), provided its pairings are included in the count.

With common masks the bounds are uniform even in the number of directions. Discard zero directions. Every nonzero diagonal Hermitian entry is nonzero, so \(h\ge1\) and the displayed bound on \(D\) implies \(a\le\sqrt n\). Sum the same estimates over these \(a\). The proof used only \(4^e\) common mask choices, independently of \(a\). This observation also applies to the constant-error bound below. For individual masks and a total of at most \((\log n)^C\) parameters for fixed \(C\), one has \(a\le(\log n)^C\) by the nonzero diagonal entries. Choosing at most \((\log n)^C\) occupied bands among \((a+a^2)e\) possibilities costs only \(\exp(O_C((\log n)^{C+1}))=\exp(o(n))\) mask choices. Thus the polylogarithmic-budget obstruction with individual masks permits the number of directions to grow as well.

## A constant relative error still leaves many blocks necessary

**Theorem 3.** Fix \(0<\epsilon<1/2\), and fix \(a\) in the nonorthogonal model. There is an absolute-in-\(n\) constant \(\delta=\delta(a,\epsilon)>0\) with the following property outside a fraction \(e^{-\Omega_{a,\epsilon}(n)}\) of \(\mathcal H_n\). Every shortest vector \(y\) is at distance greater than \(\delta\sqrt n\) from every candidate in Theorem 2 with
\[
                         m(as+a^2h)\le(1/2-\epsilon)n .
\]
For orthogonal charts the same statement holds with \(8ms\le(1/2-\epsilon)n\). In particular, with \(\epsilon=1/4\), the orthogonal projection onto any \(e/32\) blocks leaves at least \(\delta^2 n\) squared energy outside those blocks. Since \(\|y\|^2\le 2n\), this is a positive fraction of the total. The constant here is existential. The much smaller \(1/(16\sqrt{2n})\) radius in Theorems 1 and 2 gives their stronger \(e^{-\Omega(n\log n)}\) exception estimate.

Let \(d=n/2\). For a real element of \(K^+\otimes\mathbb R\) write \(A(u)=d^{-1}\sum_{j=1}^d|u^{(j)}|\). The integral real elements in any translated \(A\)-ball of radius \(t\) number at most \([C(1+t/\sqrt n)]^d\), uniformly in its center. Indeed in embedding coordinates scaled by \(1/\sqrt d\), the integral basis consisting of \(1\) and the \(\zeta^j+\zeta^{-j}\) for \(1\le j<d\) is orthogonal with lengths \(1,\sqrt2,\ldots,\sqrt2\). Its centered fundamental cell has Euclidean radius \(O(\sqrt n)\), hence also \(A\)-radius \(O(\sqrt n)\), and volume at least one. The union of the translated cells fits in the enlarged mean ball, of volume \(2^d(\sqrt d(t+O(\sqrt n)))^d/d!\). This proves the uniform count. [Underlying real ideal-class volume estimate](IDEAL_CLASS_MINIMUM.md#counting-integral-values-of-small-mean)

Write \(v(z)=H(z,z)/2\). In the real embedding product the form \(G_8\) is positive definite at each embedding. Cauchy–Schwarz first in each fiber and then over the embeddings gives
\[
              A(v(z)-v(y))\le\tfrac12(\|z\|+\|y\|)\|z-y\| .
\]
Consequently any candidate within \(\delta\sqrt n\) of \(y\) has \(A(v(z))\le3n\) and \(A(v(z)-\sigma)=O(\delta n)\), for \(0<\delta\le1/2\). We count a net of candidate profiles at this coarser precision.

For orthogonal charts use the common real model from Theorem 1. In a fixed \(D=8ms\) dimensional support, all candidate vectors of norm at most \((\sqrt2+1/2)\sqrt n\) have a Euclidean \(\delta\sqrt n\)-net of size \((C/\delta)^D\) by ball packing. Their profiles are therefore covered in \(A\)-distance \(C\delta n\). The fixed-model profile is the field element whose power-basis coefficients are half the scalar correlations. Equivariant isometry preserves it, including all its embedding values.

Here is the corresponding covering argument for the nonorthogonal model, where the coefficients of the directions can be arbitrarily large. Fix the two support masks. The \(d\) real embeddings of \(v(z)\) are real polynomials of degree at most three in the same \(D=m(as+a^2h)\) variables as above. Write their values as \(t_i\ge0\), with \(\sum_i t_i\le3nd\). Record
\[
 b_i=\lfloor\log_2(1+t_i/n)\rfloor,\qquad \sum_i2^{b_i}\le4d .
\]
There are \(e^{O(n)}\) possible vectors \(b\), because \(\sum_i b_i\le4d\). For a fixed \(b\), the interval of possible \(t_i\) has length \(n2^{b_i}\). Divide it into \(\lceil1/\delta\rceil\) intervals of equal length. The polynomial inequalities defining the bins have \(M=O(n/\delta)\) thresholds in total. Use half-open bins. To apply the strict-sign bound even at a boundary, take one representative per attained bin tuple. There are finitely many. Add one sufficiently small common positive constant to the threshold differences at all of them. All their nonzero signs persist and each equality now has the same sign as the prescribed boundary convention. Warren's theorem bounds the number of attained tuples by \((C n/(D\delta))^D\le e^{O(n)}\delta^{-D}\) when \(D\le(1/2-\epsilon)n\). One may retain both endpoints as thresholds to ensure \(M\ge D\). For points in the same bins, the mean distance is at most \(\delta n\sum_i2^{b_i}/d\le4\delta n\). One profile per attained tuple gives the required net. Every constant in the exponential factor is independent of \(\delta\).

For either net, sum over the support masks and degrees as before. Each center can cover only the \(\sigma\)'s in a translated mean ball of radius \(C\delta n\). For fixed \(\delta>0\) and sufficiently large \(n\), there are at most \((C'\delta\sqrt n)^{n/2}\) such real integers. Multiplying by the divisor count and dividing by \(|\mathcal H_n|\) gives an exceptional proportion at most
\[
                 \exp(C_a n)\,\delta^{\,n/2-D_{\max}} .
\]
Choose a fixed \(\delta\) small enough that \(C_a+\epsilon\log\delta<-1\). This proves the claim, simultaneously over all the charts and all minima. It also applies to the individual-mask variant at fixed \(a\).

## The minimum inside a small child is separated in energy

The conclusions above can cover the whole range \(0<\|y\|^2<3\mu(L)/2\) at once. In particular every nonzero saturated child in an excluded span has squared minimum **at least \(3\mu(L)/2\)**. This follows from the classical quantitative tensor-rank estimate of [Ivanyos, Lelkes and Rónyai, Theorem 3](https://arxiv.org/pdf/1211.1356#page=3), rather than estimating an energy gap from Euclidean distance to the first shell. The argument below recalls that estimate; the application to simultaneous child exclusion is the additional step here.

Let \(z\in I\otimes_{\mathbb Z}E_8\) have tensor rank \(t\). Smith reduction of its integral coefficient matrix writes \(z=\sum_{j=1}^t x_j\otimes v_j\) with independent \(x_j\in I\) and independent \(v_j\in E_8\). If \(P,Q\) are their positive Gram matrices, then
\[
  \|z\|^2=\operatorname{tr}(PQ)
   \ge t(\det P\det Q)^{1/t}
   \ge \frac{2t}{\gamma_t^2}\,\mu(I),
\]
where \(\gamma_t\) is the ordinary Hermite constant. The first inequality follows from the positive eigenvalues of \(P^{1/2}QP^{1/2}\), and the second applies the definition of the Hermite constant to each generated lattice, whose minima are at least \(\mu(I)\) and two. For \(2\le t\le8\), \(t/\gamma_t^2\ge3/2\), as is seen from the respective values of \(\gamma_t^t\), namely \(4/3,2,4,8,64/3,64,256\). Thus below \(3\mu(I)\) the vector is a pure tensor, and its \(E_8\) factor must be a root because every nonroot has squared length at least four. [Hermite constants in dimensions two through eight, §3.1.6](https://homepages.cwi.nl/~ducas/Thesis/thesis.pdf#page=42)

For every such \(y=x\otimes v\), the same profile is \(2x\bar x\) and \(q(x)<3n/2\). The divisor count is still \(e^{O(n)}\). All three counting proofs therefore go through with \(T=\sqrt{3n}\), the half-integer thresholds enlarged to \([-3n-1,3n+1]\), and an absolute enlargement of the constant \(3\) used for the profile's embedding mean. In this enlarged-cap version the small distance radius in Theorems 1 and 2 is \(1/(16\sqrt{3n})\). The common set of eligible source classes is defined using the enlarged cap, rather than assuming the original first-shell exceptional set also works. No factor for the number of short vectors is needed, since the argument counts classes that can realize *any* eligible profile. This yields the claimed lower bound for the child's minimum with the exception rate of the relevant theorem. The \(3/2\) factor compares **squared lengths** and the excluded energy interval is open at its upper endpoint.

For the exact exclusion and energy-gap conclusions, the number \(a\) of directions can also grow polylogarithmically when \(m,s,h\) are polylogarithmic. Use the sharper sparse-mask count \((e+1)^{as+a^2h}\) in the individual-mask variant. Its logarithm and the logarithm of Warren's bound \((Cn^2/D)^D\) are both polylogarithmic in \(n\), whereas the class supply has logarithm \((n/4)\log n-O(n)\). This proves that corollary uniformly for any fixed polylogarithmic parameter bounds. The constant-relative-error claim in Theorem 3 is stated for fixed \(a\).

## Consequences for acquisition

These are obstructions on a family of polynomial-bit inputs at fixed ring rank and original conductor \(2n\). Relative to the input bit length, all fixed powers of its logarithm are polylogarithmic in \(n\) on these presentations. If each child searches only \(s\) of the orthogonal \(m\)-dimensional field blocks per row, every child with \(m,s=\operatorname{polylog} n\) misses the entire shortest shell on the hard family. Allowing arbitrarily high child grades, exponentially many chart choices, or complete exact search inside each such span leaves that exclusion intact. In the nonorthogonal version the same conclusion holds with \(m,s,h\) and the number of generators all polylogarithmic in \(n\). General input-dependent directions with dense mutual pairings, arbitrary dense affine targets, and algorithms acting on many blocks simultaneously remain possible. No running-time lower bound for general exact SVP follows.

The earlier orbit-profile obstruction allows even vector-dependent real equivariant isometries and obtains \(\Omega(n/\log n)\) nonzero coefficients for a generic native split-prime ideal. Real chart mixing in Theorem 1 already fits that framework. Here the much larger supply of canonical unimodular classes, the rank-eight tensor description of every minimum, and the bounded number of classes per profile yield a positive fraction of all blocks and rootless even outputs at the same conductor. Theorem 2 allows nonorthogonal interaction of arbitrary magnitude and uses a polynomial sign-pattern count in place of an isometry. The even rank-two graph gives complementary obstructions to integral reflections and to using local isometry data. The class-counting statement here neither requires such a reflection nor establishes this support conclusion in rank two. [Orbit-profile rigidity](ORBIT_PROFILE_RIGIDITY.md) · [Even rank-two graphs](EVEN_RANK_TWO_GRAPH.md) · [Previous acquisition experiment](ACQUISITION_RESEARCH_HANDOFF.md)
