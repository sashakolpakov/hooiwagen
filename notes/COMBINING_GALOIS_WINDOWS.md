# Combining partial ideal information from different input vectors

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\ge4\) dyadic, and let \(I\) be a rank-one \(O_K\)-lattice with a positive integral root-invariant metric. Put \(D=n/2\) and let \(\sigma(\zeta)=\zeta^5\). The cyclic group \(G=\langle\sigma\rangle\) has order \(D\) and fixes \(\mathbb Q(i)\). Two different input vectors can determine a minimum together even when the ideal of neither vector has all its relative valuations. Both the construction of the combined ideal and the cost of recovering a word are specified below.

## Recovering a cofactor from its projections

For \(x\ne0\) write \(a(x)=\operatorname{div}((x)I^{-1})\). This is a nonnegative integer vector on the prime ideals of \(K\). Let \(A_j\) average a divisor over \(\langle\sigma^{2^j}\rangle\), for \(0\le j\le s=\log_2 D\). The differences \(P_j=A_j-A_{j-1}\), \(1\le j\le s\), are rational projections, with denominator dividing \(D\), and
\[
                   \sum_{j=1}^s P_j=1-A_0 .
\]
All projections act by permuting prime ideals. An input vector supplies a concrete array \(P_j a(x)\), including zeros outside the conjugates of its factored support. The same operations apply to ideals obtained directly from the input.

Suppose each \(P_j a(f)\) of a shortest vector belongs to a listed rational affine space of dimension at most \(k_j\) of these arrays. The space and the winning point may differ at every level. Coordinates outside the written support of a space are defined to be zero. There can be \(M_j\) candidate spaces at level \(j\). Let \(V=\lceil(D\log_2 n)\rceil\). The normalized ideal norm bound gives \(0\le a(f)_{\mathfrak p}\le V\). Indeed
\[
         N((f)I^{-1})^{2/n}\le q(f)/g(I)\le\gamma_n\le n
\]
by arithmetic–geometric mean on the embeddings and the Hermite bound on \(I\). Here \(g(I)\) is the squared normalized determinant. Thus every coordinate of \(DP_j a(f)\) is an integer of absolute value at most \(DV\). Select \(k'_j\) pivot coordinates by elimination on the direction space of the given affine space, where \(k'_j\) is its actual dimension. Exhaust the at most \((2DV+1)^{k'_j}\) integer values there. Each tuple determines the whole array. Check its lattice grid, coordinate bounds and projection identity exactly.

Add one array per level to get \(b\). On each orbit of odd primes under \(G\), subtract the least entry on that orbit. Require nonnegative integer exponents after subtraction. Primes in an orbit have the same restriction to \(\mathbb Z[i]\) and exhaust the primes over that restriction. Odd primes are unramified in this extension. For a true minimum, the least cofactor valuation on each orbit is zero. Otherwise the extended Gaussian prime divides its cofactor. Dividing \(f\) by a generator of that Gaussian prime keeps it in \(I\) and strictly decreases its energy. For the true \(b=(1-A_0)a(f)\) the subtraction therefore recovers the **exact** exponents. This also proves that an unlisted odd orbit with zero projections cannot hide a common positive valuation. The unique dyadic prime has exponent \(0,\ldots,D-1\), since the extension of \((1+i)\) is its \(D\)th power. Try those \(D\) choices. These operations apply with no principality assumption on \(I\).

The resulting list of integral cofactors contains \((f)I^{-1}\) under the stated coverage condition. Apart from polynomial work in the written arithmetic and factoring input supports, its cost is bounded by
\[
              D\,\prod_{j=1}^s M_j(2DV+1)^{k_j}.
\]
At polylogarithmic total dimension and quasipolynomial list sizes per level this is quasipolynomial. Rank-zero spaces implement a different whole input vector at each level. Choosing spaces spanned by a few vectors permits new projections that no single vector supplies. The arrays' bit heights follow from the input and rational elimination. Discard candidates whose cofactor norm exceeds \(n^{n/2}\).

At the first conductor edge there is another source of candidate arrays. For two nonreal input pencils with polynomial normalized source energies, every signed sum of their top projections that matches a short target is covered by a polynomial-size list, even if the two pencil parameters are independent and unbounded. The construction uses simultaneous prime divisibility at the conjugates of a pair of algebraic points. In the exceptional case of a rational projective linear relation, the signed projected sum is constant along that relation. This supplies one layer at a time. At the root it still requires the two pencils to represent a projection of an actual minimum. [Two independent parameters at the top conductor edge](INDEPENDENT_TOP_PROJECTIONS.md)

### Finding a projection in a pencil of physical vectors

Taking linear combinations **before** factoring can introduce primes absent from both starting vectors. There is a bound on how far to search when any one upper projection matches. Take two input vectors \(a,b\) of energies at most \(Gg(I)\) with nonreal ratio. Set \(H=\langle\sigma^{2^j}\rangle\), \(L=|H|\), \(\theta=\sigma^{2^{j-1}}\), \(P=P_j=(1-\theta)A_j/2\). If \(Pa(u)=Pa(f)\) for some rational pencil direction \(u=xa+yb\) and some shortest \(f\), use coprime rational integers \(x,y\). Rational rescaling preserves the projection. One can obtain the projection by searching only
\[
                    \max(|x|,|y|)\le 2\sqrt{nG}\,(2G)^L
\]
or by taking \(a\) itself in the zero-minor case below. Thus different pencils may supply different upper projections. No rational prime or orientation for the matching vector is needed in advance.

For a nonnegative divisor \(v\) write \(\|v\|=\sum v_{\mathfrak p}\log N\mathfrak p\), using absolute values for signed divisors. Then
\[
       \|v\|\ \le\ \|Pv\|+
                 \sum_{\delta\in\theta H}\|\min(v,\delta v)\|.
\]
On a regular \(\langle\theta\rangle\)-orbit let \(S,T\) be the sums of the entries on its two \(H\)-halves. The first term contributes \(|S-T|\). The second counts twice the sum of pairwise minima across the halves, which is at least \(2\min(S,T)\). Prime norms are constant on each orbit. For a shorter orbit repeat its entries on the regular orbit and divide by the repetition factor. Also \(\|Pv\|\le\|v\|\) by averaging.

Put \(D_\delta=a\,\delta b-b\,\delta a\). If any such minor is zero, \(b/a\) is fixed by \(\delta\). Since \(\delta\) is an odd power of the dyadic generator \(\theta\), it generates the same subgroup. Consequently \(u/a\) is fixed by \(\theta\) and \(Pa(u)=Pa(a)\).

Otherwise the ideal with valuations \(\min(a(u),\delta a(u))\) divides \((D_\delta)/(I\,\delta I)\). The identities for \(xD_\delta,yD_\delta\) obtained by substituting \(u=xa+yb\) prove this by Bézout. The normalized minor has norm to the \(1/n\) power at most \(2G\), by weighted Cauchy–Schwarz on the embeddings. Applying the displayed divisor inequality and the target norm bound gives \(N((u)I^{-1})^{1/n}\le\sqrt n(2G)^L\). Finally \(a\bar b-b\bar a\ne0\). The identities expressing \(x(a\bar b-b\bar a)\) and \(y(a\bar b-b\bar a)\) in terms of \(u,\bar u\) bound the primitive coefficients by \(2\sqrt G\,N((u)I^{-1})^{1/n}\). These normalizations also hold for fractional \(I\). [Normalized minor and coefficient inequalities](PENCIL_GUIDE_ACQUISITION.md)

Enumerating the square of this parameter bound and factoring the resulting vector ideals fits quasipolynomial time for \(L\log(2G)=\operatorname{polylog}(S)\). There is also a stronger acquisition method for large \(L\). It factors the discriminant of the pencil's primitive norm form, locates rational residue classes where at least two conjugate roots are close, and interpolates one integral binary form. Every matching parameter either has \(\max(|x|,|y|)\le(4n\lceil G\rceil)^{100}\) or is a rational projective root of that form. The parameters can therefore be acquired in polynomial time for polynomial \(G\), independently of the subgroup size. The simpler minor bound above can be smaller on the upper layers. Neither method proves that any input pencil matches a projection of an arbitrary minimum. [Proof of the uniform parameter bound](PACKET_PENCIL_INTERPOLATION.md)

## Pricing the resulting ideals

For a proposed cofactor \(T\), compute a generator \(g\) of \(IT\) if it is principal. Use the primes of the written ideal and the valuation matrix of their \(S\)-units. This is a bounded-error quantum polynomial-time step. Multiply the compact generator by circular units to put its centered logarithms in the circular fundamental parallelepiped before explicit reconstruction. For fractional ideals first clear denominators and undo that scalar afterwards. These steps also give the full unit group modulo torsion in rational circular coordinates. [Ideal and representation arithmetic](IDEAL_CLASS_WINDOWS.md) · [Biasse and Song, Theorem 1](https://arxiv.org/html/2510.02280v2)

Here is a cost improvement when choosing a unit. Let \(C\) be the circular units including roots of unity, \(U=O_K^\times\), and \(H=U/C\). For any input-selected integer \(e\ge1\), one can price the principal guide for a globally shortest *generator* in
\[
        |eH|\, n^{O(e^2\log^9(2n))}\operatorname{poly}(S,\log e).
\]
For \(H\) of polylogarithmic exponent choose \(e=\exp H\), even if \(|H|\) is large. Smith form finds the image size and representatives. A branch of this algorithm that returns a word verifies membership and prices that word in the original metric.

For the proof let \(B_{\rm circ}\) be the circular log matrix on the \(D\) complex embedding pairs. It sends integer zero-sum exponents to log absolute values of circular units. Write \(K_0\) for its inverse on the zero-sum space, extended by zero on constants. Its entries are \(O(\log^3(2n)/n)\). For a true \(f=gu\), write \(t=\beta+\log|u|\), where \(\beta\) is half the centered log spectrum of the orbit Gram of \(g\). Then \(\sum t_i=0\) and \(\|t\|_1\le D\log(n+1)\) by Hermite on \(Rf\). In the full rational unit lattice \(\Lambda\), \(z=K_0(t-\beta)\) gives \(u\) up to a root of unity. Enumerate the fractional parts of \(ez\) modulo the circular exponent lattice, exactly the group \(eH\). For each one, take all averages of \(O(e^2\log^9(2n))\) signed coordinate atoms of magnitude \(D\lceil\log_2(n+1)\rceil\), including zero. For some average \(v\), every coordinate of \(eK_0(v-t)\) has absolute value below \(1/4\), by bounded sampling and a union bound. Round \(eK_0(v-\beta)\) in the specified translate of the integers, divide by \(e\), and test \(z\in\Lambda\) and \(\sum z_i=0\) exactly. Numerical error below \(1/8\) suffices on the successful average. Recover a compact unit from the presentation. Bound its archimedean log magnitudes before expanding and reconstruct by CRT as in the source. The true unit satisfies a polynomial bound from \(\|t\|_1\) and the explicit \(\beta\). This prices the actual vector without a separate terminal CVP target. [Circular inverse estimate and sampling](CIRCULAR_TOWER_MOVES.md) · [Centering for the original metric](DYADIC_ANCHOR_RECOVERY.md)

## Recovering a field line without reconstructing all prime exponents

Here is another way to combine guides. This version can stop at any \(d\mid D\), with \(\tau=\sigma^d\) and \(E=K^{\langle\tau\rangle}\) of degree \(2d\). For \(Q=\sum q_j\sigma^j\in\mathbb Z[G]\) write \(Q(x)=\prod_j\sigma^j(x)^{q_j}\) on field elements and use additive notation on divisors and logarithms. Select input vectors \(g_i\) on the same rational \(K\)-line and integral filters \(Q_i\) with sum of coefficients zero. Assume the following.

1. \(w_i=Q_i(f/g_i)\) is a unit for every selected pair. The individual ratios \(f/g_i\) may have noninvariant prime divisors.
2. For every character order of \(G\) greater than \(d\), at least one \(Q_i\) is nonzero at a character of that order. Cyclotomic divisibility tests this exactly over the rationals.

One pair per required order suffices. Thus one can exhaust tuples from an input menu of \(M\) pairs at a cost of at most \((M+1)^{\log_2 D}\). There is no need for one guide to pass all orders.

To price \(w_i\), let \(L_i=\Lambda\cap\operatorname{im}_{\mathbb Q}Q_i\) in circular coordinates and let \(H_i=L_i/(L_i\cap\mathbb Z_0^D)\). This is the saturated image condition: \(w_i\) is a unit but \(f/g_i\) need not be one. Select positive integers \(e_i\). Enumerate \(e_iH_i\) from the presentation. For \(z_i=K_0\log|w_i|\), the same hidden centered \(t\) of \(f\) gives
\[
                    z_i=K_0Q_i(t-\beta_i),
\]
with the known centered orbit log spectrum \(\beta_i\) of \(g_i\) defined as above. The augmentation condition removes the unknown scalar means. If \(k=\max_i e_i\|Q_i\|_1\), one common average with \(O((1+k)^2\log^9(2n))\) atoms suffices to round *all* \(e_i z_i\) in their selected residue classes. The union bound covers \(O(D\log D)\) rows. Thus the cost of the joint unit step is at most \(\prod_i |e_iH_i|\) times the cost of that single enumeration, up to polynomial factors. Recover each \(w_i\) modulo torsion. Bounds on \(e_i\) here are numerical, not bit-length bounds.

Put \(r_i=g_i/g_1\), \(h=f/g_1\), \(v=\tau(h)/h\). Let \(S_0\) contain the \(G\)-orbits of the primes in the fractional ideals of the known \(r_i\). Off \(S_0\), every \(Q_i\) annihilates \(\operatorname{div}(h)\). Over \(\mathbb Q\), a cyclic group action is a direct sum of cyclotomic components. On their common kernel \(\tau-1\) vanishes by the order test. This applies to the finite orbit closure of the actual divisor, hence \(v\) is an \(S_0\)-unit. In its full \(S_0\)-unit presentation solve
\[
  Q_i(v)=(\tau-1)\big(w_i Q_i(r_i)\big),\qquad
  N_{K/E}(v)=1
\]
modulo torsion. The first set determines every component on which \(\tau\ne1\). On the remaining components the norm acts by \(D/d\). Thus the stacked integer system has at most one solution modulo torsion. Try all roots of unity multiplying any solution. No extraction of a high-degree radical is required.

Before explicitly expanding \(v\), bound both its finite valuations and archimedean logs. On the true branch a shortest word has bounded coordinate bit height from an input basis incumbent and the inverse of the original Gram matrix. Field multiplication and matrix inversion on the rational \(K\)-line then bound the written height of \(\tau(f/g_1)/(f/g_1)\) polynomially. These bounds give padded polynomial guards for both tests. Denominator clearing and compact modular powering reconstruct the retained elements. For each, solve \(\tau(x)=vx\) by rational linear algebra. If nonzero, its solution space is a single \(E\)-line, since the ratio of any two solutions is fixed. Price \(I\cap g_1 xE\) with the original metric. Exact LLL and sphere enumeration in dimension \(2d\) cost \(2^{O(d^2)}\operatorname{poly}(S)\). This includes all unsuccessful calls. The cost is quasipolynomial when \(k,d\) are polylogarithmic and the stated tuple and residue costs fit that budget.

### The input can select the filters

For an integer \(A\ge1\), one can construct a list containing every integral mean-zero filter with \(D\max_{ij}|(K_0Q)_{ij}|\le A\). This includes dense filters. Represent the circulant operator \(Q\) by its first column \(p\), and put \(\ell=K_0p\). All columns of \(K_0Q\) are rotations of \(\ell\). The bound gives \(\|\ell\|_1\le A\), and \(B_{\rm circ}\ell=p\) because \(p\) has mean zero. Every entry of \(B_{\rm circ}\) has magnitude \(O(\log(2n))\), directly from the distances \(|1-\zeta^j|\).

Enumerate averages of \(O(A^2\log^3(2n))\) atoms from \(0,\pm A e_j\). For any qualifying \(\ell\) one distribution has mean \(\ell\). The bounded-variable estimate and a union bound supply an average \(v\) with every coordinate of \(B_{\rm circ}v-p\) below \(1/4\) in absolute value. Round to recover \(p\), require zero coordinate sum, and keep candidates whose inverse-log entries pass the displayed bound with a factor-two slack. Computing those entries to absolute error \(A/(4D)\) and testing at threshold \(3A/(2D)\) includes every promised filter and bounds every retained filter by \(2A\). Thus filter construction costs \(D^{O(A^2\log^3(2n))}\operatorname{poly}(S)\). Operator selection can now use only the written vectors, this list, exact cyclotomic divisibility and the measured sizes of the finite groups. Success requires a covering tuple somewhere in the resulting menu.

For these filters use the entry bound on \(K_0Q\) directly in the second sampling step. With \(e_{\max}=\max_i e_i\), \(O((e_{\max}A)^2\log^3(2n))\) atoms suffice because the physical atoms for \(t\) have magnitude \(O(D\log n)\). The same physical average fixes the readings for every selected filter and guide. The first sampling step discovers integer operators. The second finds their possible readings on an original minimum.

## Two independently varying guides in native coordinates

There is a direct alternative when the guides themselves vary independently. Take the native coefficient metric, energy cap \(B\), \(D\ge2\), \(\theta=\sigma^{D/2}\), and
\[
             Q_1=1-\theta,\qquad Q_2=(1-\sigma)(1+\theta).
\]
For each \(i\) give a rational pencil \(V_i=\mathbb Q a_i+\mathbb Q b_i\) of nonreal slope in \(K\). Suppose there exist nonzero \(g_i\in V_i\) such that \(Q_i(f/g_i)\) are units for some minimum \(f\). The two rational parameters may be unrelated and arbitrarily large. Under the same finite unit-image cost bounds, all covered minimum words can be recovered in quasipolynomial time for native \(B=\operatorname{poly}(n)\), with no prime-support measurements or parameter-height bound. A polynomial-size menu of such pairs of pencils is allowed.

To acquire candidate unit readings use the two affine projective charts of each pencil, normalizing the larger absolute coefficient to one and keeping the other in \([-1,1]\). Rational scalings disappear under \(Q_i\). At every embedding the squared magnitude of the guide is a positive definite quadratic form in its two real coefficients since the slope is nonreal. The maximum and nonzero minimum on the normalized chart have polynomial-bit logarithmic range by the determinant of the real two-by-two evaluation map and the algebraic norm bound. Partition each chart by comparing these quadratic forms to rational geometric thresholds, with log mesh \(\eta\). These are tests on one real parameter per guide. One table on the resulting list approximates the centered orbit log spectrum of each true guide to \(O(\eta)\) in every coordinate. Use the Cartesian product of the two lists. Take \(\eta\) small enough that \(e_i\|K_0Q_i\|_{\infty\to\infty}O(\eta)<1/16\). This costs polynomial overhead at the stated scales. The preceding common-sample rounding, with its existing precision margin, now gives \(w_i=Q_i(f/g_i)\) up to roots of unity. Their embedding logs and the bit heights of the resulting explicit units are polynomially bounded even if the written coefficients of the unknown guides would be huge. Try the roots of unity independently here. [Height-free archimedean tables on a pencil](ANCHOR_SUBSPACE_RECOVERY.md)

Keep the two guide parameters as formal variables. Write \(G_i\) for the corresponding field-valued linear polynomial and \(R_i=w_iQ_i(G_i)\) for a rational function. In the integral group ring,
\[
         (1-\sigma)Q_1+Q_2=2(1-\sigma).
\]
Hence at the true parameters \(Y=f^2\) solves
\[
              Y = W\,\sigma(Y),\qquad W=(R_1/\sigma R_1)R_2 .
\]
There are no zero denominators at a true specialization. Clear field-valued denominators by multiplying both sides before forming matrices. In a basis of \(K\) over \(\mathbb Q(i)\) this is a homogeneous \(D\)-by-\(D\) matrix with polynomial coefficients of bounded degree in the two parameters. At a true specialization the kernel is one-dimensional over \(\mathbb Q(i)\), since ratios of solutions are fixed by \(\sigma\). Its adjugate therefore has a nonzero column. Try all \(D\) columns, each multiplied by one unknown Gaussian scalar written with two additional rational parameters. Expanding into the physical basis gives polynomial coordinate maps of degree \(O(n)\) in four variables. This does not require choosing a curve containing the parameters or determining a principal generator of an unknown ideal.

Each coefficient of \(f^2\) is an integer in \([-B,B]\) by Cauchy–Schwarz on the signed cyclic coefficient convolution. Enumerate the bounded integral images of these polynomial maps as follows. At coordinate \(j\), give digit \(b\) the indicator \(\prod_{c\in[-B,B]\cap\mathbb Z,\ c\ne b}(Y_j-c)\). Multiply the retained prefix polynomials by every next digit indicator and retain a rational linear basis made of actual prefixes. At a specialization yielding an integral bounded word, exactly its own prefix has nonzero evaluation. It therefore survives each basis reduction. Spurious prefixes are harmless. The degree after all coordinates is \(O(n^2B)\), in four variables, so the polynomial spaces, determinant interpolation and rational elimination have polynomial cost in \(n,B\) and the written bit heights. At each final word factor \(Z^2-Y\) over \(K\), check the two possible roots in the original lattice and compare their original energies. This final step also rejects the zero word. The lists include all genuinely qualifying outputs. [Original-prefix algorithm](ALGEBRAIC_CHART_SEARCH.md)

This proof uses a squared physical word because its coordinates have a small **numerical** range. An arbitrary high-degree multiplicative relation would require a separate bound on its endpoint alphabet. The preceding work on the prime and unit components does not produce the required two pencils on every native input.

## Exact degree-32 check

Take \(I=(5953,\zeta-2840)\) in degree 32 with coefficient energy. The replay takes \(I\) and three written vectors as input. It also forms their three pairwise sums, and tests all 36 ordered pairs from the six vectors using \(Q_1=1-\sigma^8\), \(Q_2=(1-\sigma)(1+\sigma^8)\) and the candidate unit values \(w_1=w_2=1\). Here
\[
              2(1-\sigma)=(1-\sigma)Q_1+Q_2 .
\]
Consequently the two readings give \((f/\sigma f)^2\). The replay takes the field square roots, intersects their Gaussian lines with the original prime ideal, and minimizes on each by exact binary reduction. The winning guides are both sums. Restricting rows and columns to those two sums gives the following matrix of energies
\[
        \begin{pmatrix} 68&4\\132&35603549092\end{pmatrix}.
\]
The complete search priced 16 nonzero Gaussian lines. Independent enumeration excludes all 41,728 original words of energies one through three. Combining the highest-order divisor projection of the first sum with the remaining nonconstant projections of the second and subtracting the orbit minima recovers precisely one odd cofactor prime, \((193,\zeta-164)\), with exponent one. The rational prime 193 divides neither the native modulus nor any of the three initial vector norms.

The three starting vectors were constructed using a known shortest word \(f_0=\zeta^2+\zeta^7+\zeta^{18}+\zeta^{21}\). With \(u=2-\zeta\), put \(g_1=f_0 u\sigma^8u\) and \(g_2=f_0u^2\prod_{j=1}^7\sigma^j u\,\sigma^{j+8}u\). The initial vectors are \(5953,\ g_1-5953,\ g_2-5953\). At \(f_0\) the chosen two signatures are trivial. Applying the other filter at either winning sum gives a nonunit, as exact integrality checks confirm. The construction tests whether addition and complementary readings really determine an optimum. Guide discovery from the native ideal alone was demonstrated separately on this instance by a different method. [Executable and independent minimum check](../code/experiments/combined_galois_windows.gp) · [Earlier input-only search](PAIRED_PRODUCT_WINDOWS.md)

## Coverage

At a completely split rational prime, a single valuation at one place has nonzero projections at every order in its \(G\)-orbit. If that prime occurs in none of the input supports, all their linear combinations vanish there. The first construction misses this cofactor. In the second construction an unrepresented single valuation gives a nonzero divisor after every operator that acts nontrivially on that orbit. No bound obtained here forces sufficiently informative guides to occur on all inputs. The improvement concerns the combined information the guides must contain and the total price for using it.

The degree-128 instance with \(p=6394600193\) exhibits the distinction between combining divisors and adding actual vectors. Use the native root \(2277866849^3\bmod p\). Take its standard LLL basis and the bases after adjoining each of the 128 split-root conditions at the first auxiliary split prime \(257\). The resulting 16,512 rows have minimum energy 8. The unique native minimum orbit has energy 5. Its three odd cofactor primes are \(257,40193,5726209\). Respectively 16,432, 52 and zero rows have any prime ideal over those rational primes. In particular every divisor projection of the row catalogue vanishes at \(5726209\). This is an exact failure of coverage for that catalogue.

In each of the 129 bases, keep its four shortest rows, breaking ties by original row order. Compute the exact norms of all 265,740 sums and differences of two distinct retained rows, divide by the known \(p\), and take the gcd of their product with the product of all rational primes congruent to 1 modulo 256 through \(2^{25}\). This selects a set without using the three target primes or their orientations. It recovers 13,873 of the 16,059 tested primes. All three required primes occur. The best word in the pair list still has energy 8. This experiment establishes an input-derived source of the missing rational prime and also measures its selectivity. Identifying the correct oriented factors among that list on arbitrary inputs remains an additional search. This previously published instance was selected by screening sparse norms, and LLL in the original uncubed ordering already finds a minimum. [Reproducible pair extraction and row audit](../code/experiments/divisor_window_coverage.py) · [Original minimum certificate and instance provenance](../code/experiments/native_first_edge_certificate.py)

For a catalogue of \(M\) rational primes, at most \(\sum_{j=0}^t(nM)^j\) ordered trials cover all cofactors with at most \(t\) prime factors from the catalogue, counted with multiplicity. Each trial chooses an actual prime ideal, so this bound pays for orientation as well as support. The three-factor search covers this particular fixture. Its individual ideal trials were not run in the catalogue experiment. In growing degree the bound is quasipolynomial for polynomial \(M\) and polylogarithmic \(t\). A minimum's aggregate norm bound alone permits many more small or medium factors.
