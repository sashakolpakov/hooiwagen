# Recovering a conductor line from scattered product readings with an unknown scale

Let \(n\ge8\) be dyadic, \(X=\zeta_{2n}\), \(Y=X^2\), \(K=\mathbb Q(X)\), \(F=\mathbb Q(Y)\), \(E=\mathbb Q(Y^2)\), and \(m=n/2=[F:\mathbb Q]\). Let \(\tau Y=-Y\), \(i=X^{n/2}\), and \(\rho X=iX\). Use the original squared coefficient norm \(q\), the split prime ideal \(P=(p,X-\omega)\), and cap \(B\ge1\). Each split \(F\)-site \(\theta\) has an input list of at most \(\ell\) nonzero residues.

For \(f=a+Xb\in P\), write \(a\tau b=C+YD\), \(A=a\tau a,\ H=b\tau b\), so \(A,H,C,D\in O_E\). Define
\[
       U=A+iYH,\qquad V=C+iYD,\qquad f\,\rho f=U+(1+i)XV .
\]
The last identity follows by direct multiplication. Set \(z=U/V\) projectively. A list at \(\theta\) matches when it contains \(\lambda z(\theta)\) at a regular, nonzero reduction of \(z\). The hidden \(\lambda\in\mathbb F_p^\times\) may differ on the two cycles of \(\sigma:Y\mapsto Y^5\). The lists can consist of arbitrary prime-dependent data. They need no small global lift. Product readings relate the four values of the physical word at successive \(\rho\)-positions. A scalar multiple of a projective pair's *two* entries would simply cancel. Here \(\lambda\) multiplies one entry relative to the other.

Suppose one minimum has enough matches for the crossing count below. Then one can list its possible original \(F\)-lines in quasipolynomial time for \(B=\operatorname{poly}(n)\), \(p\ge2^{n/4}\), bounded-polylogarithmic fixed-field degree and \(\log\ell=\operatorname{polylog}(n)\). Every line is intersected with the original ideal and priced with the original metric. The subsequent child calls retain their separate costs. What this result buys over an absolute table is elimination of a common scale in a **ratio of quadratic physical readings**. Neither the original physical word nor the initial field representative for the ratio has to be known. The crossing count, interpolation lattice and recovery argument are given below.

## A low-height coordinate with at most two physical lines

The geometric mean over the \(m\) embeddings of \(F\) of \(|U|^2+|V|^2\) is at most \(B^2\). For each embedding of \(E\), let \(u_0,u_1,u_2,u_3\) be the squared magnitudes of the four corresponding values of \(f\) in cyclic \(\rho\)-order. At the first of the two \(F\)-sites the sum \(|U|^2+|V|^2\) is at most \((u_0u_1+u_2u_3)/2\). Indeed \(U\) and \((1+i)XV\) are the half-sum and half-difference of the two opposite products. At the second site use \((u_1u_2+u_3u_0)/2\). Their geometric mean is at most \((u_0+u_2)(u_1+u_3)/4\), and then at most \(((u_0+u_1+u_2+u_3)/4)^2\). Arithmetic-geometric mean across the \(E\)-sites and Parseval finish the claim. In particular the absolute multiplicative Weil height of \([U:V]\) is at most \(B\), using the integral homogeneous coordinates at finite places.

Every named \([U:V]\in\mathbb P^1(F)\) admits at most two projective physical lines, obtainable by a binary quadratic over \(E\). The equality with the displayed reading gives two independent \(E\)-linear equations in \(A,H,C,D\), because \((A,H)\mapsto A+iYH\) and \((C,D)\mapsto C+iYD\) are isomorphisms to \(F\). On their two-dimensional kernel impose
\[
       AH=C^2-Y^2D^2 .
\]
This is the rank-one condition on a binary Hermitian matrix over \(F/E\) with off-diagonal \(C+YD\). Its projective quadric contains no \(E\)-line. Two projectively different rank-one Hermitian matrices have distinct image \(F\)-lines, and their sum has rank two, as one sees using their two independent image columns as a basis. Factor the nonzero binary quadratic on the kernel, retaining actual roots over \(E\). Any nonzero matrix column gives the physical \(F\)-line. This also prices \([1:0]\) and \([0:1]\) directly. Rotation by \(X\) acts by multiplying both \(U,V\) by \(iY\), so the two orientations have the same reading.

The same two-coordinate construction applies to a reported Hermitian row at any local place, even when the usual determinant formed from that row and its rotate is identically zero. In the four Hermitian coordinates, impose the reported equation on \(W=(A,H,C,D)\) and on \(TW=(-Y^2H,A,-Y^2D,C)\) whenever both are certified. Since \(T^2=-Y^2\), their joint kernel is \(T\)-stable. In the \((U,V)\) coordinates it is an \(O_F\)-module, also over split reductions. In particular a split eigenform row can already give a full nontrivial local index on its own, although the two rotated rows are proportional there. [Earlier determinant constraints](HERMITIAN_WALK_CONGRUENCES.md)

## Cancel the unknown scales at pairs of sites

A \(\sigma\)-cycle has length \(D_0=m/2\). Choose a nonzero lag \(j\) and put \(d_0=2\gcd(D_0,j)\), the degree of \(E_0=F^{\sigma^j}\). At a crossing where both ends match, their ordered ratio gives the local line of
\[
        (L_1,L_2)=(U\,\sigma^j V,\ V\,\sigma^j U).
\]
Try all \(T\)-subsets of the \(m\) starts and their two list entries, with \(T\) least positive such that \(p^T>B^{4m}\). Distinct starts impose independent local lines of index \(p\) in \(O_F^2\), even for overlapping endpoints. If \(U,V\ne0\), these two field entries are nonzero. Both may vanish at a particular site. The homogeneous local line still holds when the reduced ratio is regular but these representatives have common content.

The rotations of the true pair span a rank-\(m\) sublattice whose normalized determinant squared is the geometric mean of \(|L_1|^2+|L_2|^2\), at most \(B^4\). This follows by bounding each sum by the product of \(|U|^2+|V|^2\) and its translated counterpart, then using the preceding geometric-mean bound. The full lattice on the tested sites has normalized determinant \(p^{T/(2m)}>B^2\). Its first canonical term on a correct branch is a proper \(F\)-line. It has normalized determinant no larger than that of the signal rotations. If independent of them, the sum of the first term and those rotations would have full rank and covolume at most \(B^{4m}\) by the Gram determinant inequality, contradicting index \(p^T\). Thus its ratio is the exact \(v=L_1/L_2=z/\sigma^jz\). On other branches discard terms of the wrong rank or with a zero entry. Use the published bounded-error filtration algorithm for this rank-two \(O_F\)-module and amplify over the attempted calls. [Canonical filtration algorithm and its certified output, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

For a selected \(v\), solve \(y=v\sigma^j y\) by rational linear algebra. A nonzero solution \(z_0\) gives the entire nonzero solution set \(z_0E_0^\times\), since the quotient of any two solutions is fixed. The coefficients of the canonical term and \(z_0\) have polynomial bit length in the written branch data, by the filtration size bound and rational elimination. Their numerical heights may be much larger than \(B\). The next operation lists every point of absolute multiplicative height at most \(B\) in this set without scanning those heights.

For the coverage count, let \(S_c\) be the matching sites on cycle \(c\). For a dyadic \(h\mid D_0\), write \(s_{c,a}\) for the number in class \(a\bmod h\). Some \(j\) indivisible by \(h\) has at least \(T\) matching crossings if
\[
 \sum_c\bigl(|S_c|^2-\sum_a s_{c,a}^2\bigr)>(D_0-D_0/h)(T-1).
\]
Count ordered matching pairs of sites on the same cycle and with lag indivisible by \(h\). This condition never refers to which sites match in the algorithm. For the resulting lag \(d_0\le h\). All trials together use at most \(D_0\binom mT\ell^{2T}\) rank-two filtrations. A single supplied lower bound of \(T\) correct crossings for a small-\(d_0\) lag suffices as well.

## Small-height elements in a written multiplicative field line

The following normalization applies to any written \(z_0\in F^\times\) in this cyclotomic tower, \(F/E_0\) Galois with degree \(a=m/d_0\). For any \(H_0\ge1\), it lists a superset containing every \(z=\alpha z_0\), \(\alpha\in E_0^\times\), of absolute multiplicative Weil height at most \(H_0\). Its cost is \(2^{\operatorname{poly}(d_0)}(2H_0)^{O(d_0^2)}\operatorname{poly}(\text{written bits},m)\). Extraneous elements may be checked for the height bound, or simply passed to the two-line test and original native price.

Construct the principal fractional ideals \((\gamma z_0)^{-1}\) for \(\gamma\in\operatorname{Gal}(F/E_0)\). Sort their valuation vectors componentwise by using the sum and intersection of fractional ideals as the min and max gates of any fixed sorting network. Use one of the middle order statistics consistently. The resulting ideal \(M\) is Galois-invariant. Contract to the fractional \(E_0\)-ideal \(D=M\cap E_0\) by rational linear algebra and integer normal form. At \(\mathfrak q\) its valuation is the ceiling of a median of the numbers \(-v_{\mathfrak P}(z_0)/e_{\mathfrak q}\), equally weighted over primes \(\mathfrak P\mid\mathfrak q\). All local ramification and residue degrees above a given \(\mathfrak q\) are the same. Rounding can cost less than one only at ramified primes, all above two. The sorting gates introduce no uncontrolled coefficient heights: each local exponent remains between the input extremes, so a common input denominator and the product of cleared input ideals bound all intermediate ideal indices.

Use the absolute logarithmic height convention
\[
 2m h(z)=\sum_{\sigma:F\hookrightarrow\mathbb C}|\log|\sigma z||
          +\sum_{\mathfrak P} |v_{\mathfrak P}(z)|\log N\mathfrak P .
\]
Here all complex embeddings are counted individually. For a finite-place median, at least half of the valuation samples have magnitude at least the absolute median. Applying this to \(v_{\mathfrak P}(\alpha z_0)/e_{\mathfrak q}\), multiplying by \(\log N\mathfrak q\) and summing gives
\[
    \sum_{\mathfrak q}|v_{\mathfrak q}(\alpha)-v_{\mathfrak q}(D)|
                           \log N\mathfrak q
              \le 4d_0\log H_0+d_0\log2 .
\]
The rounding charge uses \(\prod_{\mathfrak q\mid2}N\mathfrak q\le 2^{d_0}\). Define \(Q=2^{d_0}H_0^{4d_0}\). The denominator ideal of \((\alpha)D^{-1}\) has norm at most \(Q\), so some rational integer \(1\le q\le Q\) has \(\alpha\in D/q\). The denominator ideal's norm itself belongs to that ideal. No class-group generator has to be found.

For each embedding \(v:E_0\hookrightarrow\mathbb C\), choose a median \(m_v\) of \(\log|\sigma z_0|\) over its extensions. The same median bound gives
\[
          \sum_v |\log|v\alpha|+m_v|\le4d_0\log H_0 .
\]
Conjugate rows are equally weighted. Compute positive dyadic \(w_v\) within a factor two of \(\exp(-m_v)\), respecting conjugation. Set \(M_\infty=\prod_v w_v\). A feasible \(\alpha\) satisfies \(M_\infty/ND\le 2^{d_0}H_0^{4d_0} Q\), by the last two bounds and the product formula for \(N_{E_0/\mathbb Q}(\alpha)\). A failure excludes the branch. Every remaining feasible \(\alpha\) lies in the embedding box \(|v\alpha|\le R_v=2w_vH_0^{4d_0}\).

For each \(q\le Q\), enumerate elements of \(D/q\) in this box, allowing a fixed-factor enlargement for a rational ellipsoid. In the scaled embedding coordinates \(v\alpha/R_v\), every nonzero difference has Euclidean norm at least \(\sqrt{d_0}(ND/(q^{d_0}\prod_vR_v))^{1/d_0}\) by AM–GM on its nonzero norm. The box lies in the ball of radius \(\sqrt{d_0}\). Disjoint balls around its lattice points bound their number by
\[
  \left[1+O(1)\bigl(q^{d_0}\prod_vR_v/ND\bigr)^{1/d_0}\right]^{d_0}
          \le (2H_0)^{O(d_0^2)} .
\]
Use a rational positive-definite ellipsoid between this ball and a factor-two enlargement by approximating the weighted trace metric in an integral basis. All eigenvalue and precision logarithms are bounded polynomially by the input bits and the given radius logs. For example the matrix of unweighted embeddings of an integral basis has determinant of absolute value at least one and its entries have polynomial bit bounds; after diagonal rescaling the same gives an explicit singular-value lower bound. In fixed dimension, integer ellipsoid feasibility and binary subdivision in a polynomial-bit outer coordinate box enumerate every point with polynomial delay times \(2^{\operatorname{poly}(d_0)}\); at each level only the nonempty cells of the enumerated enlarged ellipsoid and their tested siblings survive. This proves the stated cost, including very large or unbalanced written representatives. For \(E_0=\mathbb Q(i)\), \(D\) has a Gaussian generator \(a_*\). The finite-place estimate directly bounds the Gaussian numerator and denominator norms of \(\alpha/a_*\) by \(Q\); their lists can be used instead.

## What the native place already fixes

If \((f\,\rho f)(-\omega)\ne0\bmod p\) then \(V(\omega^2)\ne0\) and \(z(\omega^2)=-(1+i)\omega\bmod p\). Consequently, if two height-\(B\) candidates in one \(z_0E_0^\times\) are regular and have this prescribed reading, their quotient \(\eta\in E_0\) is congruent to one at a place over \(p\) and has height at most \(B^2\). A nonzero \(\eta-1\) has numerator ideal norm at most \((2B^2)^{d_0}\). Thus \(p>(2B^2)^{d_0}\) gives at most one regular candidate. Checking both regular candidates and the singular physical possibility is necessary for unconditional coverage of the original first shell.

For a single bounded native donor \(g\) regular at the same quartet, suppose the exact ratio \(z(f)/z(g)\) has descended to \(E_0\). Then \(p>(2B q(g))^{d_0}\) forces that ratio to equal one. The two words give the same two conductor orientations. This restricts using a single bounded native donor as the whole table. The cancellation theorem admits differing local readings from prime-dependent data. A uniform way of producing enough correct crossings from arbitrary original input is open.

## Finite noisy-table check

For \(n=16,p=65537,\omega=2,B=5\), the word \(2-X\) gives \(z=-(4+iY)/2\). The replay deliberately builds its table from this known generator. Multiply the two cycle readings by 719 and 13027 respectively, omit the zero symbol, and replace its successor by 27911. The decoder receives the resulting table and cap, with no scales or matching positions. For both odd lags it tries all five-start subsets having entries. All twelve tested subsets yield an exact LLL certificate for any affordable signal satisfying that branch. For a returned integral row \((a,b)\) the certificate is
\[
 p^{2T}>B^{4m}N_{F/\mathbb Q}(a\bar a+b\bar b).
\]
Indeed the cross determinant with a matching signal is divisible by the \(T\) tested primes. Hadamard across embeddings and the signal rotation-determinant bound give the displayed comparison. This finite certificate substitutes for the asymptotic filtration call.

The two distinct lag quotients give Hilbert-90 solutions. Multiplication of each solution by \((2+i)^{58}/(3+2i)^{25}\) tests sensitivity to an arbitrary permissible representative, producing coefficients up to 132 bits. The ideal-median computation uses fractional-ideal sum/intersection directly in a power basis and contracts to the Gaussian field. The normalized representative admits a proved Gaussian numerator and denominator **absolute-value** bound of 25, using \(H(\alpha)\le B H(z'_0)\) after normalization. The native residue selects one scale. The finite implementation prices this regular-quartet branch. Pricing the two resulting \(F\)-lines in the original ideal gives \(2-X\) and a signed rotation, both of squared length five. A separate disjoint signed half-word check excludes all lower energies. The experiment demonstrates recovery through a designed table with missing and corrupted data; its generator already supplies a minimum. [Standalone replay](../code/experiments/scaled_conductor_products.py)

A retrospective degree-64 test measures the crossing threshold on a longer-row pool and charges the unexecuted blind branch count separately. [Native pool audit](SCALED_CONDUCTOR_POOL_AUDIT.md)

For affine calibrations, scattered rectangles give an exact field direction. Several probes centered near the same target can turn independently recovered directions into a single physical point, and programmed masks can reveal its absolute evaluations. [Affine phase readings](AFFINE_CONDUCTOR_PHASE_READINGS.md) · [Three translated probes](THREE_SHIFT_AFFINE_READINGS.md) · [Two translated probes](TWO_SHIFT_AFFINE_READINGS.md) · [Masked absolute readings](MASKED_AFFINE_SITE_READOUT.md)
