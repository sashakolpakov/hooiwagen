# Exact shortest vectors in hidden cyclotomic overideals with growing normalized minimum

For every fixed \(0<\gamma<2/3\), there is an explicit sequence of distributions of marked rank-one lattices in dyadic degree \(n\) with the following properties. The squared minimum on a \(1-\exp(-n^{\Omega_\gamma(1)})\) fraction of inputs is at least \(n^\gamma\) times the squared determinant root \(g=(\det G)^{1/n}\). On this fraction, a bounded-error quantum algorithm recovers the entire shortest shell in \(n^{O_\gamma(\log n)}\operatorname{poly}(S)\) time from the rational Gram \(G\) and the marked scalar action alone, where \(S\) is their written bit length. The good inputs represent \(\exp(\Theta_\gamma(n/\log n))\) distinct marked similarity classes. Every good lattice is ordinarily orthogonally indecomposable, and forgetting the marking identifies exactly the two conjugate orientations. Arbitrary rational positive scaling of the squared metric and arbitrary integral changes of basis are permitted.

The algorithm uses an existing prescribed-norm solver. The distribution and the proof that the acquired value is the minimum supply the additional conclusions. The probability below is over independent fair ideal choices. A true norm witness admits exact verification on every input. Its shortestness is guaranteed on the good inputs, and the algorithm has no requirement to identify which inputs are good.

## Rational primes and independent orientations

Write \(K_l=\mathbb Q(\zeta_{2d_l})\), \(R_l=\mathcal O_{K_l}\), \(d_l=n/2^l\), using compatible roots, and let \(q_l(x)=d_l^{-1}\operatorname{Tr}_{K_l/\mathbb Q}(x\bar x)\) be squared coefficient length. Fix \(0<b<1/2\), put \(c=2^b\), and take \(s=\lfloor a\log_2 n\rfloor\) for a fixed \(0<a<1\) to be specified. Cohorts are indexed by \(0\le l<s\); \(K_s\) is available for contractions.

Take \(n\) distinct primes congruent to one modulo \(2n\) between \(n^4\) and \(n^C\) for an absolute \(C\). To construct them, use the \(n\) residue classes \(n^4+1+2ni\), \(0\le i<n\), modulo \(4n^4\). Their least primes are distinct, exceed \(n^4\), and satisfy the asserted upper bound by Linnik's theorem. Deterministic enumeration in these progressions and trial division take polynomial time in \(n\). Root selection in finite fields of these numerical sizes may also use exhaustive search. [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)

At each successive level take unused primes until their total log first reaches \(d_l\log c\), choosing the same ordered prime list for every draw. The cohort \(\mathcal Q_l\) has \(\Theta(d_l/\log n)\) primes. All levels together use \(O(n/\log n)\) primes. Put
\[
 c_l=\exp\left(d_l^{-1}\sum_{p\in\mathcal Q_l}\log p\right).
\]
Then \(c\le c_l\le c\exp(C\log n/d_l)\), and the sum of these logarithmic overshoots over any suffix is \(O(\log n/d_s)=o(1)\). One may take \(b\) rational for exact stopping tests.

For each \(p\in\mathcal Q_l\) choose a fixed prime \(\mathfrak p\) above \(p\) in \(R_l\). A fair independent bit selects \(\mathfrak p\) or \(\bar{\mathfrak p}\); denote the selection by \(P_p\). Form in \(R_0\)
\[
 A=\prod_{l<s}\prod_{p\in\mathcal Q_l}P_pR_0,\qquad
 D=A\bar A,\qquad M=(NA)^{1/n}=\prod_{l<s}c_l.
\]
The envelope \(D\) is independent of the bits. At a prime of cohort \(l\) it occupies \(2^{l+1}\) of the \(n\) sites. Our physical lattice is \(A^{-1}\) with squared metric \(\lambda q_0\), for any positive rational \(\lambda\). It contains \(R_0\) and \(g=\lambda/M^2\). Thus when its only nonzero words through coefficient length one are the signed axes, its normalized squared minimum is
\[
                     \mu/g=M^2=\Theta(n^{2ab}).
\]

## Recovering the axis orbit from the marked input

Conversion of the marked Gram gives a fractional ideal \(I\) and a positive Hermitian coefficient \(\alpha\) with squared metric \(\operatorname{av}(\alpha x\bar x)\). The value ideal \(V=\alpha I\bar I\) is \(\lambda D^{-1}\) in every such chart. Since \(d_l>2\), each rational prime has at least one site outside \(D\), giving \(V\cap\mathbb Q=\lambda\mathbb Z\). Rational linear algebra therefore recovers \(\lambda\) as its positive generator. Prescribe \(x\bar x=\lambda/\alpha\). The cofactor \((x)I^{-1}\) of a physical axis is precisely \(A\).

At an edge \(K_l/K_{l+1}\) with involution \(\tau_l\), the prescribed-norm solver charges \(N(\tau_l B/(B+\tau_l B))^{1/d_l}\) for the current cofactor \(B\). At unramified sites the smaller of the two upstairs exponents passes to the child. Every later cohort extends unchanged across this edge. Each cohort born here is supported at a single split site above its contraction, so its whole charge is paid here and it disappears in the child. Thus the edge charges are \(c_l\), followed by ones, for every mask and every axis. They have fixed slack below \(\sqrt2\). The asymmetric prescribed-norm theorem recovers an axis on every good input. Indeed on a good input all words with this prescribed value have energy \(\lambda\) and are axes. One witness and its \(2d_0\) signed rotations (equivalently the \(2d_0\) powers of the root of unity) return the full shell. Verified quantum subroutines may be amplified, or a repeated certified implementation truncated, to match the statistical error at polynomial overhead. [Asymmetric phase norm completion](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md) · [Marked conversion and line solver](PROJECTIVE_RATIO_NORM_DESCENT.md)

## A fractional short word needs many orientations

Fix a full draw and suppose \(0\ne y\in A^{-1}\setminus R_0\) has \(q_0(y)\le1\). Its denominator ideal is the integral ideal \(\{a:ay\in R_0\}\). Let \(l\) be the earliest cohort from which this ideal uses a prime. All remaining allowed prime ideals extend from \(K_l\). In the orthogonal power expansion of \(y\) over \(K_l\), choose a coefficient \(z\) that still has a pole over some \(p\in\mathcal Q_l\). This is possible because the power basis is an integral relative basis even after localization: an element has all coefficients integral at a lower prime if and only if it is integral at every site above it. We have \(q_l(z)\le1\). Each rational prime at which \(z\) has a pole fixes one fair bit of the full draw. Denote the number of such bits by \(t\).

Fix \(l<m\le s\), put \(e=2^{m-l}\), and expand \(z=\sum_{i<e}\zeta_{2d_l}^i z_i\) over \(K_m\). All \(e\) coefficients have a pole at the contraction of the designated cohort-\(l\) site. Indeed \(pz\) is integral at all sites over this contraction. Modulo \(p\) its evaluations at the \(e\) relative roots consist of one nonzero entry and \(e-1\) zeros. These roots have the form \(w\xi^j\) with \(\xi\) of order \(e\) in \(\mathbb F_p^\times\). The inverse finite Fourier transform of this singleton has \(e\) nonzero entries since \(e,w,\xi\) are units modulo \(p\). These entries, up to the factors \(w^i\), are the residues of \(pz_i\).

In particular every coefficient is nonzero. Orthogonality gives one \(z_i\) with \(q_m(z_i)\le1/e\). For its denominator ideal \(J\), \((z_i)J\) is integral; hence \(N J\ge |N z_i|^{-1}\ge e^{d_m/2}\) by AM–GM. This use of the element norm works at arbitrarily large denominator norm. For any cohort born at \(j\le m\), all of its selected sites for a given \(p\) contract to one prime in \(K_m\). Their exponents are at most one, and coefficient projection creates no new primes. Each such \(p\) therefore contributes at most \(C\log n\) to \(\log N J\). At \(j>m\) even allowing every selected site contributes at most \(2^{j-m}\sum_{p\in\mathcal Q_j}\log p = d_m\log c_j\). Consequently
\[
 \tfrac12(m-l)\log2 \ \le\ \frac{Ct\log n}{d_m}+\sum_{m<j<s}\log c_j . \tag{1}
\]
Set \(\theta=b/(1/2+b)\). With \(m=l+\lceil\theta(s-l)\rceil+2\), the left side exceeds the final sum by a positive constant for sufficiently large \(n\). For \(s-l\) greater than a fixed constant this choice satisfies \(m\le s\), and gives
\[
 t\ \gg\ \frac{d_l}{2^{\theta(s-l)}\log n}. \tag{2}
\]
When \(s-l\) is bounded, the denominator theorem at \(q_l(z)\le1\) gives \(\log N\operatorname{den}(z)\ge d_l\log2/4\). Every selected bit contributes at most \(2^{s-l}C\log n\); this gives (2) for these levels as well. [Sharp denominator theorem, including unrestricted denominator norm at cap one](SHARP_DENOMINATOR_ENERGY_GAP.md)

## Counting after a partial revelation

For each level independently, leave \(\lceil|\mathcal Q_j|/\log n\rceil\) uniformly chosen bits unrevealed and expose the others. The sets of bits to expose are independent of the full orientations. Fix a full draw with a bad word of earliest level \(l\), and choose a single such \(z\) deterministically. The number of its \(t\) required bits left unrevealed has expectation at least \(t/\log n\) and variance at most its expectation, by negative correlation in sampling without replacement and independence between cohorts. Thus with probability at least \(1/2\) it retains \(\gg d_l/(2^{\theta(s-l)}\log^2 n)\) required bits. This argument is conditional on the full draw, so selection of the witness introduces no independence assumption.

Now condition instead on which bits were exposed and their values. The candidate vectors \(z\) at level \(l\) lie in a fixed fractional coefficient ideal: include the known orientation at every exposed prime of levels \(j\ge l\), both orientations at every unrevealed one, extend to \(K_l\), and take the inverse ideal. Its reciprocal length determinant root is at most
\[
 C_1\prod_{j\ge l}c_j=O(c^{s-l}).
\]
Indeed the logarithmic excess is at most \(\sum_{j\ge l}C\log n\,\lceil|\mathcal Q_j|/\log n\rceil/d_j=O(1)\). All coefficient ideals become stable after determinant normalization: their scalar rotation acts irreducibly and preserves the unique first subspace of the canonical filtration. The reverse Minkowski theorem therefore bounds the total number of candidate words through length one by \(\exp(O(c^{2(s-l)}\log^2 n))\). Explicitly, a stable determinant-one lattice has Gaussian mass at exponent \(-\pi[10(\log_2 d_l+2)]^2\|v\|^2\) at most \(3/2\). [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

A candidate needing both orientations at one prime is impossible. Every other candidate with \(u\) required unrevealed bits has conditional probability \(2^{-u}\) of being admitted. Taking the union bound under the partial reveal, undoing the factor \(1/2\) above, and summing over \(l\), gives the bound
\[
  2\sum_{l<s}\exp\left(O(c^{2(s-l)}\log^2 n)
            -\Omega\left(\frac{d_l}{2^{\theta(s-l)}\log^2 n}\right)\right). \tag{3}
\]
The positive exponent is lower order uniformly if
\[
             a<1,\qquad a(2b+\theta)<1.
\]
To see this, divide the two powers of \(n\) before the logarithmic factors. Up to a constant the ratio is \(2^{(2b+\theta)(s-l)+l}/n\); its logarithm is affine in \(l\) and has fixed power slack at both endpoints. The negative term is always at least a constant times \(d_s/\log^2 n\). Thus (3) is \(\exp(-\Omega(n^{1-a}/\log^2 n))\). Letting \(b\) approach \(1/2\) from below makes \(\theta\) approach \(1/2\), so one can choose fixed \(a,b\) satisfying these strict inequalities and \(2ab>\gamma\) for every fixed \(\gamma<2/3\). The constants in the algorithm can depend on the chosen margin.

There are \(2^{\sum_j|\mathcal Q_j|}=\exp(\Theta(n/\log n))\) masks. Two good masks cannot give the same marked similarity class. After dividing each squared metric by its minimum, a marked similarity is a \(K_0\)-linear isometry of the canonical models, hence multiplication by a scalar sending 1 to a signed axis. Multiplication by such a root preserves every ideal; equality of the resulting fractional ideals forces the same mask at every rational prime.

### Ordinary similarity and orthogonal indecomposability

Normalize both minima to one. An ordinary isometry between good models permutes their signed axes and is therefore a signed permutation of the power basis. Fix one prime \(p\) born at level zero, with chosen primitive residue \(r\) of order \(2n\). In the dual coefficient lattice, localized at \(p\) and reduced modulo \(p\), the only condition is one check with row \(v_e=(1,r^e,\ldots,r^{e(n-1)})\), \(e=1\) or \(-1\). Indeed the coefficient dual of \(A^{-1}\) is \(\bar A\), since the power basis is orthonormal under the normalized trace, and all other rational prime factors disappear upon localization. Applying the signed permutation must carry one row line onto the other.

More explicitly, write the permutation on basis vectors as \(e_i\mapsto\epsilon_i e_{\pi(i)}\), with indices starting at zero. For orientation signs \(e,e'\), preservation of row lines gives \(\epsilon_i r^{e'\pi(i)}=u r^{ei}\) for every \(i\). The equation at \(i=0\) puts \(u\) in the subgroup generated by \(r\), since \(-1=r^n\). These congruences identify each signed image uniquely among the \(2n\) powers of the marked root. Thus the map on the power basis is \(\zeta^i\mapsto\zeta^h\zeta^{ee'i}\) for one fixed \(h\bmod 2n\). It either preserves the ideal or sends it to its complex conjugate. Conjugation interchanges all bits and preserves goodness; the two masks are distinct. With \(k=\sum_j|\mathcal Q_j|\), the good models consequently give \((1-o(1))2^{k-1}\) ordinary similarity classes.

An orthogonal decomposition into two positive-rank lattices would assign each unit axis to one summand: two nonzero summand components would together have squared length at least two. The axes span the ambient space, so this partitions the coordinates into two nonempty sets and makes their coordinate projections preserve the lattice and its dual. Reduction of the dual at the same top prime would then make coordinate projection preserve the hyperplane \(\ker v_e\). Its annihilator line would be invariant under the transpose projection, which equals that projection. The row has no zero coordinate and its projection to a nonempty proper set is neither zero nor proportional to itself. This contradiction proves ordinary indecomposability.

## Comparison and finite checks

The earlier asymmetric completion theorem already gives a polynomially growing total cofactor for an expressly prescribed word. The proof above identifies an input-derived Hermitian value with the actual minimum for a growing family of hidden overideals. The hidden trinomial tower gives a different unbounded normalized-minimum example through a product metric. Here the metric is canonical up to rational scaling, and the growth comes from the ideal index \(NA=M^n\). The standard cube inside the ideal has this index, outside the direct small-index hypothesis of commensurable orthogonal enumeration. The earlier marked Gini line solver also applies on the good inputs since each axis has constant Hermitian value and every edge charge is \(c_l\). No conclusion about unrestricted rank-one SVP or average running time over all ideal classes follows. [Earlier prescribed example](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md#a-tower-beyond-the-absolute-norm-cutoff) · [Trinomial tower](HIDDEN_TRINOMIAL_TOWER_SVP.md) · [Commensurable orthogonal enumeration](COMMENSURABLE_ORTHOGONAL_SVP.md)

As a small control take one prime \(p\) at the top and a second prime \(q\) one level down. The following are exact counts in the full coefficient lattice, including both signs and excluding zero. The two choices at each prime give four masks. For each row every mask gave the displayed counts.

| Degree | Top \(p\), lower \(q\) | Squared minimum | Shortest words per mask | All words through one per mask |
|---:|---|---:|---:|---:|
| 32 | 257, 193 | \(173/193\) | 64 | 256 |
| 64 | 641, 257 | \(1\) | 128 | 128 |

To reproduce, choose a primitive root \(r\) of order \(2n\) modulo \(p\), and \(t\) of order \(n\) modulo \(q\). The initial \((r,t)\) for the two rows were \((81,185)\) and \((243,81)\). Invert either independently for the four masks. Form the coefficient lattice from the integral axes, the extra column \((r^i\bmod p)_{0\le i<n}/p\), and the two columns \((t^i\bmod q)_{0\le i<n/2}/q\) placed in the even and odd positions respectively. These last columns are the extensions of a single reciprocal evaluation pole; changing the Fourier convention just exchanges orientations. Clear denominators with \(pq\), use column HNF to obtain a basis \(H\), and enumerate the integral Gram \(H^\mathsf T H\) through \((pq)^2\) using rational LDL bounds. The degree-32 control shows that manageable local phase charges alone do not ensure that an axis minimizes. The degree-64 control verifies the entire axis shell. These finite fixtures exercise the shell arithmetic with smaller primes than the asymptotic construction. [Exact rational ball enumerator](../code/experiments/exact_gram_ball.gp)

[Complete eight-case PARI replay](../code/research-audits/sparse-prime-charts/tower_orientation_shell.gp) · [Recorded output](../code/research-audits/sparse-prime-charts/tower_orientation_shell.out)
