# A shared monomial shift at the original minimum

There are positive Euclidean metrics of ring rank two for which two or more coefficient blocks must choose the same shift at the first grade. The allowed shifts form an arbitrary set. A quasipolynomial algorithm recovers a compatible set and all first words from the Gram and the scalar mark, even after an arbitrary integral change of basis. Coupling this source to \(m\) high-minimum unary ideals gives an integral fixed-rank family with squared minimum divided by determinant scale of order \(N^{m/(m+2)}\). A separate unimodular construction realizes the same first shell at normalized grade of order \(N\). For the latter construction a split-place computation recovers the unknown set when the source coefficient chart is available.

## The two coordinates and their first shell

Let \(N=ek\), with \(e,k\) powers of two and \(k\ge 4\). Put \(R=\mathbb Z[X]/(X^N+1)\), \(K=\mathbb Q R\), and \(\eta=X^e\). Write \(q_0\) for squared coefficient length, also the normalized trace of \(x\bar x\). Choose any \(D\subseteq\{0,\dots,k-1\}\) of size \(\ell\ge2\). Set

\[
 g=\sum_{j\in D}\eta^j,\qquad d=\ell+1,\qquad H=3d^2,
 \qquad M=2H+2d^2-2d=8d^2-2d.
\]

Take the following marked integral lattice and metric.

\[
 T_D=\{(w,z)\in R^2:w-z\in(1-\eta)R\},\qquad
 Q(w,z)=Hq_0(w)+(H+d^2-\ell)q_0(z)+q_0(dw-gz).
\]

The ideal in the congruence is also \((2,1+X^e)\). Indeed \(1-\eta\) divides 2, and the quotient by \((2,1+X^e)\) has size \(2^e=|N_{K/\mathbb Q}(1-\eta)|\). In this quotient every signed root is a nonzero monomial.

The complete first shell at grade \(M\) is

\[
             (w,z)=(\eta^j z,z),\qquad j\in D,\quad z\in\mu_{2N}.
             \tag{1}
\]

To prove it, let \(b=q_0(w)+q_0(z)\). The congruence excludes \(b=1\), and at \(b\ge3\) the grade is at least \(3H>M\). At \(b=2\) a pure \(w\) costs \(2H+2d^2\). A pure \(z\) costs at least \(2H+2d^2-2\ell>M\). In the remaining case \(w,z\) are signed monomials and the cost is \(2H+2d^2-2d\langle w,gz\rangle\). The inner product is one exactly at (1), and elsewhere it is zero or minus one. Every pair in (1) passes the congruence. This proves both attainment and completeness, with exactly \(2N\ell\) words.

Partition the coefficient blocks into two sets \(U,V\), with \(|U|\ge2\). Choose offsets \(t_a\bmod 2k\). A written linear coordinate of the source is

\[
 v=\left(\sum_{a\in U}X^a\eta^{t_a}\right)w+
   \left(\sum_{a\in V}X^a\eta^{t_a}\right)z,
 \qquad 0\le a<e.
\]

After dividing by \(z\) in (1), every block in \(U\) has its offset shifted by the same \(j\), and every block in \(V\) keeps its offset. Exponents are taken modulo \(2k\), so crossing \(k\) changes the sign. Any two distinct allowed shifts produce two distinct values in each block of \(U\), while a configuration using different shifts in those two blocks is absent. The support is therefore genuinely non-Cartesian. All \(\ell\) configurations have relative Hermitian value \(\operatorname{Tr}_{K/\mathbb Q(\eta)}((v/z)\overline{v/z})/e=e\). This realizes a specific correlated subset of the earlier constrained problem at a Euclidean minimum. [Relative Hermitian equation](A_RELATIVE_HERMITIAN_EQUATION_AT_THE_HOMOGENEOUS_MINIMUM.md) · [Cartesian population comparison](../lee-local-density/SELECTIVE_CARTESIAN_PLANTS_AND_THE_HOMOGENEOUS_BALL.md)

## Recovering the unknown shifts in an oblique basis

For a lattice \(P\) let \(g(P)=\operatorname{covol}(P)^{2/\dim_{\mathbb R}P}\), and let \(s_1\) be the least such scale in the canonical filtration. Its first term is marked by uniqueness. At an archimedean place the Hermitian matrix has diagonal \(4d^2,4d^2-\ell+|g_\sigma|^2\) and off-diagonal of absolute value \(d|g_\sigma|\). Hence it dominates \(4d^2(1-\epsilon_\sigma)I_2\), where

\[
  \epsilon_\sigma=\frac{\ell+d|g_\sigma|}{4d^2}<\frac14,
  \qquad \operatorname{av}_\sigma |g_\sigma|\le\sqrt\ell .
\]

Here \(|g_\sigma|\le\ell\) and Parseval gives the mean square \(\ell\). Every marked section has the same field rank at every embedding, and its reference cubic Gram is integral with determinant at least one. Taking local determinants and using \(\log(1-x)\ge-4x/3\) gives

\[
 s_1(T_D)\ge4d^2\exp\!\left(-\frac{\ell+d\sqrt\ell}{3d^2}\right)
           >\frac{32}{9}d^2\qquad(\ell\ge16).
\]

For the strict comparison use \((\ell^{-1}+\ell^{-1/2})/3\le5/48<1/9\le\log(9/8)\). Thus \(M<(9/4)s_1(T_D)\). Compute the canonical filtration and list the homogeneous ball through \((9/4)s_1\) from the written binary Gram and mark. Floors of the integral cap use exact determinant-power comparisons. Keeping the least positive grade produces every first in the supplied coordinates. [Binary physical ball theorem](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md#acquiring-the-complex-line-in-ring-rank-two)

Try two \(K\)-independent firsts \(x,y\) and two distinct offsets \(j_0,j_1\in[0,k)\). There is a unique \(K\)-linear map sending \((\eta^{j_0},1),(\eta^{j_1},1)\) to \(x,y\). Define \(D'\) by testing the image of each \((\eta^j,1)\) in the computed first shell. Check that this map identifies the complete model lattice \(T_{D'}\) and its Gram with the actual source by HNF and rational matrix arithmetic. Taking any two true representatives at \(z=1\) proves that one trial succeeds. All loops after the ball call are polynomial in \(N\) and the original written size. One can try the dyadic divisors \(k\) when needed. The finitely bounded case \(\ell<16\) also admits direct enumeration of \(N^{15}\) possible subsets and marked isometry tests. These algorithms have bounded-error expected quantum cost \(2^{O(\log^2(2N))}\operatorname{poly}(\beta)\), with fixed exponent on the complete written bit length \(\beta\). [Marked isometry and filtration](../../REFLECTIVE_VECTORS.md#the-algorithm)

The recovered support is relative to its verified chart. For instance, if \(D+s\subseteq[0,k)\), then \((w,z)\mapsto(\eta^s w,z)\) identifies the models for \(D\) and \(D+s\). Consequently a Gram with its mark can give multiple compatible choices of the coordinate origin. They give actual firsts in the same supplied lattice.

## A coupled input with growing normalized minimum

Take \(k=e=\sqrt N\) along dyadic squares, \(k/2\le\ell\le k\), and at least two even members of \(D\). Fix an integer \(m\ge1\). Let \(I\bar I=R\) be a canonical ideal with \(\mu(I,q_0)>\kappa N\), and equip \(P=I^m\) with the orthogonal metric \(tq_0\) on each copy. Here \(t\) is a fixed integer with \(t\kappa>32\). A near-uniform ideal-class sampler produces the stated event except with probability \(O(e^{-2N})\) at a fixed absolute \(\kappa>0\), in expected polynomial bit time. It does not certify the minimum of a particular exceptional draw. [Canonical high minima and sampler](HIGH_MINIMA_AFTER_ALL_SMALL_IDEAL_DENOMINATORS.md)

Let \(\varepsilon:R\to\mathbb F_2\) send \(X\) to 1. Choose a nonzero marked reading \(\chi:P\to\mathbb F_2\), for example one coordinate in \(P/(1-X)P\). Use the inherited orthogonal metric on the following index-two sublattice.

\[
 L=\{(w,z,u)\in T_D\oplus P:
       \varepsilon((w-z)/(1-\eta))=\chi(u)\} .                 \tag{2}
\]

Both readings are onto. The pure sections together have index two in \(L\), so their integer direct sum misses one coset. The projection onto the \(T_D\) space is the whole \(T_D\). On (1) the displayed quotient is the signed geometric sum times \(z\), with residue \(j\bmod2\). Every nonzero padding coordinate costs more than \(32N>M\) at large \(N\). Therefore the entire original first shell consists of (1) with \(j\) even and \(u=0\), and its size is \(2N|D\cap2\mathbb Z|\).

This entire shell and a compatible interaction support are acquired from the abstract input Gram and mark. Indeed \(P\) is semistable of scale \(t\), since each canonical unary ideal is semistable of scale one and an orthogonal sum preserves equal slopes. For \(P_0=\ker\chi\), the inclusion \(2P\subset P_0\) gives \(P_0^\#\subset(1/2)P^\#\), so its last squared slope is at most \(4t\) by duality. The quotient \(L/P_0\), with its physical projection metric, is precisely \(T_D\) and has first slope larger than \(4t\) for large \(N\). The concatenation property of the canonical filtration therefore identifies the rational \(P\) space as its prefix of ring rank \(m\). Equivalently, in the usual determinant proof, each sublattice splits in covolume into its intersection with this space and its projection with metric dominating the ambient quotient metric. The two successive slope intervals are disjoint. Compute the projected lattice in a rational basis, apply the preceding binary algorithm there, lift a projected first with zero padding and check membership in the original \(L\). This last test removes precisely the odd offsets. The construction needs the high-minimum promise for the padding to certify that this procedure gives the original minimum. It does not need a supplied padding word, projector, support \(D\), or presentation of (2).

The input has squared minimum \(M=\Theta(N)\). The cubic reference index of \(T_D\subset R^2\) is \(2^e\), and the physical matrix is bounded above by \(6d^2I\) at all embeddings. Together with the lower bound this gives \(g(T_D)=\Theta(N)\). The extra index in (2) is two, whence

\[
       g(L)=2^{2/((m+2)N)}g(T_D)^{2/(m+2)}t^{m/(m+2)},\qquad
       \frac{\mu(L)}{g(L)}=\Theta_m(N^{m/(m+2)}).
\]

For each fixed \(m\) the acquisition still has a fixed original-height exponent in the strict quasipolynomial bound. This example asserts the index across the specified seam and makes no claim about other orthogonal decompositions.

## Integral unimodular realization and recovery in the original coefficient chart

Alternatively begin with orthogonal cubic tracks. Use up to four extra tracks each to implement the weights \(H\) and \(H+d^2-\ell\) as one plus four squares. Add one further track carrying \(dw-gz\). All required maps have physical operator norm \(O(d+\ell)\). Use the dyadic row \(w-z=0\bmod (1-\eta)\), implemented modulo 2 by multiplication by \((1+X^e)^{k-1}\). In \(\mathbb F_2[X]/((1+X^e)^k)\) this multiplier has kernel exactly the multiples of \(1+X^e\). Complete these rows and the literal graphs at one tall split place through \(M\le32N\). With failure probability \(e^{-\Omega(N)}\) the complete closed ball consists of the parameter ball in its weighted graph, with zero additional padding. Every output is integral unimodular of a fixed ring rank at the same degree. On the good event its normalized minimum is exactly \(M=\Theta(N)\) with the \(2N\ell\) firsts (1). The extra squared weights, all finite field operations, sampling, HNF sizes and rejected trials meet expected polynomial bit cost in the original input. The exponent is independent of the arbitrary subset \(D\). [One-place graph and weighted realization](AN_EXACT_GRAPH_AT_ONE_SPLIT_PLACE_ON_THE_ORIGINAL_CAP.md) · [Dyadic completion](ONE_COPY_MARKED_COMPLETION_OF_DYADIC_CONGRUENCE_BALLS.md)

If the original source-cubic coefficient axes inside the completion are available, \(D\) can be recovered without a selector or a list of reference models. Intersect the written completed lattice with the source space at zero padding. This intersection is exactly the integral modular kernel, at every grade. A nonzero fractional message has a nonzero fractional padding residue by split injectivity, and an integral source with zero padding is tested by the original rows. The odd part of the source index is a fixed power of the graph prime \(p\). Removing powers of two and testing the bounded number of integer roots recovers \(p\). On the nonzero \(p\)-quotient the mark acts by the single scalar \(\omega\) naming the split place, found by linear algebra. Read the graph modulo \(p\) in this factor. With source values \(w=0,z=1\), its \(dw-gz\) track has value \(-g(\omega)\).

Within the lower degree \(k\), the kernel of evaluation at \(\omega^e\) is a prime ideal of norm \(p\). Every nonzero member has Euclidean coefficient length at least \(p^{1/k}\) by its absolute norm and Parseval. Every Gram–Schmidt length of an ordinary LLL basis is at least \(2^{-(k-1)/2}p^{1/k}\). The true coefficient vector of \(g\) has length \(\sqrt\ell\). Subtract Babai's nearest-plane output from any integer lift of the measured residue. This gives the exact \(g\) whenever \(p^{1/k}>2^{(k+1)/2}\sqrt k\), as holds at \(k=e=\sqrt N\) for the chosen prime of sufficiently large linear bit length. All costs are polynomial in \(N,\log p,\beta\). The source chart fixes the labels in this assertion. For an abstract presentation of the *unimodular* completion alone, the argument does not acquire that chart. The unpointed high-normalized-minimum result is (2). The construction supplies a family of actual correlated minima and does not settle homogeneous search on an arbitrary fixed-rank input.

## Finite check

Take \(e=4,k=8,N=32\). For each row below enumerate two distinct coefficient positions in the combined \(w,z\) tracks, with both signs independently, retaining equal block labels modulo four. This gives 1,920 words of baseline two. No baseline-one word passes. Every higher baseline costs at least 144. Negacyclic convolution in \(X^{32}=-1\) gives the following exact counts.

| \(D\) | Grade 120 | Grade 126 | Grade 128 | Grade 130 | Grade 136 |
|---|---:|---:|---:|---:|---:|
| \(\{0,2,5\}\) | 192 | 64 | 1,408 | 64 | 192 |
| \(\{0,2,6\}\) | 192 | 0 | 1,536 | 0 | 192 |

For \(D=\{0,2,5\}\), \(U=\{0,2\}\), and initial offsets \((0,1,3,4)\), the three oriented outputs are \((0,1,3,4)\), \((2,1,5,4)\), and \((5,1,8,4)\) in powers of \(\eta\). The final occurrence of exponent eight is the coefficient minus one. The first row distinguishes a genuine shared shift and its wrapped sign, even though the two physical models have the same first grade and multiplicity.
