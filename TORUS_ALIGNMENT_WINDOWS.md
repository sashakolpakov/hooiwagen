# Aligning two projected tower records with scalar Fourier measurements

Let \(L\) be the input lattice with any positive rational quadratic form \(q\). Let \(K\subseteq L\) be an integral sublattice in the unassigned geometry of a tower node, with independent basis \(k_1,\ldots,k_s\), real span \(V\), and metric-orthogonal projection \(P\) onto \(V^\perp\). A donor is an additive path graph with a nonnegative rational edge-product law and physical sums in one known translate of \(L\). The two donors may have different laws on that translate. Fixed start and endpoint offsets are allowed.

A donor need only supply attainable projections in \(P L\), or in a common translate, when an additive integral section of these projections is known. For instance, if every edge label lies in \(P L\), lift the labels by HNF to representatives in \(L\). Endpoint potentials allow the same construction when edges require offsets. Arbitrary projections of foreign records need an additional projection-membership test or a certified homomorphism to \(P L\). Node representatives from a homogeneous lattice enumeration are a direct example. The geometric argument uses the original input metric at every stage. [Tower representatives and individual pair alignment](PROJECTED_AFFINE_CUTS.md)

Choose a small additive finite label on the projected records. Different labels must imply different projections. For two independently drawn records \(x,y\), write
\[
  (I-P)(x-y)=\sum_i t_i k_i,\qquad X=P(x-y).
\]
Subtracting integer multiples of the \(k_i\) from \(x-y\) returns a native vector. If the labels differ this vector is always nonzero. The representatives may have arbitrarily large norms.

## A pointwise price with two-coordinate characters

Put \(u_i=\{t_i\}\) and \(m_i=\sin(2\pi t_i)/(2\pi)\). Round \(t_i\) upward with probability \(p_i=u_i-m_i\) and down otherwise, independently over \(i\). An integral coordinate has deterministic rounding. The remainder has mean \(m_i\). Its variance satisfies
\[
      p_i(1-p_i)\le \tfrac14\sin^2(\pi t_i).
\]
Indeed \(p(u)\) increases from zero to one since \(p'(u)=1-\cos(2\pi u)\). On \([0,1/2]\), subtract \(p(u)\) from \((1-\cos(\pi u))/2\). The derivative is \(\sin(\pi u)(\pi/2-2\sin(\pi u))\), changing from positive to negative, and the difference vanishes at both ends. Thus \(p(u)\le(1-\cos(\pi u))/2\). Apply the increasing function \(p(1-p)\) on this half and use reflection on the other half.

Let \(G_{ij}=\langle k_i,k_j\rangle_q\). The expected original energy conditional on the two records is bounded pointwise by
\[
 U(x,y)=q(X)+m^\mathsf{T}Gm+
       \frac14\sum_i G_{ii}\sin^2(\pi t_i).
 \tag{1}
\]
Independence eliminates the off-diagonal covariances of the remainders. The full metric on their means survives, which matters if some long basis vectors nearly cancel. All terms in (1) vanish when \(X=0\) and every \(t_i\) is integral.

Each \(t_i\) is the difference of rational linear readings of the two donors. Products of sines in (1) reduce to cosines with frequencies \(e_i+e_j\) and \(e_i-e_j\). The diagonal terms also use \(e_i\) and \(2e_i\). For a frequency \(a\), its price is the real part of
\[
  E_L e^{2\pi i a\cdot t(x)}
           \overline{E_R e^{2\pi i a\cdot t(y)}}.
\]
Compute each factor by one scalar weighted transfer with edge phases. The projected quadratic uses ordinary moments through order two, and the probability of unequal labels uses the two separate label histograms. In total \(O(s^2+1)\) frequencies suffice, independently of the orders of their rational arguments and of the number of accepted paths. The graphs, including any prescribed scope or grade, must themselves be affordable. Large denominators increase the bit length of the phases without increasing the frequency count.

## Choosing a window and reading two records

Take \(B_+> B\) with no original \(q(L)\) in \((B,B_+)\), for example the next value in a rational energy grid for the input Gram matrix. The test uses a strict inequality, so energy \(B_+\) never qualifies. Define the signed price
\[
        F=B_+ \Pr[\mathrm{label}(x)\ne\mathrm{label}(y)]-E U(x,y).
 \tag{2}
\]
If \(F>0\), two original donor paths and an explicit nonzero vector of \(L\) of energy at most \(B\) can be found. For each possible next edge on either side, reprice (2) with that path restriction. Unnormalized signed contributions sum to the old one. Equivalently a maximum conditional signed price is at least the old conditional price. Descend to a pair at positive price. Its labels differ and its conditional expected original energy under the rounding choices is strictly below \(B_+\). Fix the rounding outcomes in turn, choosing a branch with conditional expected energy at most the current value. Check the integral result and its original energy.

Certified arithmetic suffices. Approximate the bounded unit-edge phases and real constants with interval bounds and charge their propagated errors, or propagate normalized conditional averages with rational suffix masses. Products of \(d\) unit phases need per-edge absolute error \(O(\varepsilon/d)\) for a path phase error \(O(\varepsilon)\). All trigonometric arguments can first be reduced modulo their rational periods. If the certified root margin is \(\gamma>0\), pricing means within \(\gamma/[8(D+1)]\) at each of \(D\) path choices keeps positive slack at the terminal pair. The precision includes the known weights \(B_+\), all Gram entries, dimension and all projected ranges. Their logarithms, the bit complexity of the rational path masses and \(\log(1/\gamma)\) are charged. At the terminal pair approximate the probabilities \(p_i\) by rationals in \([0,1]\) finely enough that the expectation under those probabilities stays below \(B_+\). This expectation and all remaining conditional expectations are then rational. Rounding endpoints with zero probability are omitted. One may cap the precision used to distinguish an extremely small trigonometric margin or an exact tie. A positive certified margin suffices even on the first shell, where direct sampling may lose the ratio of the energy-grid spacing to \(B\).

Given finite banks of priced left and right windows, choose the best pair from their cross product using cached donor moments and phases. The signed value is affine separately in each donor law. Thus any positive price achieved by independent mixtures of the written windows implies a positive price on a pair of individual windows. This compares the actual windows before choosing a native word. Correlation between two paths within a window pair requires a separate joint price.

## A second price on one common law

For independent draws from the same law, consider instead rounding up with probability \(u_i\). The mean remainder is zero. The conditional variance is \(u_i(1-u_i)\), so even for a skew Gram matrix the expected original energy is exactly
\[
  2\,\mathrm{Var}_q(Px)+\sum_i G_{ii}\left[
     \frac16-\frac{1}{\pi^2}
       \sum_{h\ge1}\frac{|E e^{2\pi i h t_i(x)}|^2}{h^2}\right].
\]
Twice integrating by parts gives the Fourier coefficients of \(u(1-u)\). Absolute summability permits the interchange of expectation and series. Every partial sum supplies a certified upper bound on energy. If it lies below \(B_+\) times a measured distinct-label probability by \(\gamma\), one rounding trial returns a verified native word through \(B\) with probability at least \(\gamma/B_+\). This second price uses only one-coordinate characters. Its one-sided truncation relies on identical laws. Formula (1) instead supports different donors and all conditional prefix calls.

For a finite bank of donor laws, arbitrary reweighting on this second test with \(a\) projection labels can be reduced to trials on at most \(a\) windows at a time. Fix the resulting label distribution. Its preimage in the mixture simplex is a polytope whose vertices use at most \(a\) atoms, by the rank of the \(a\) label-mass constraints including normalization. The displayed truncated upper bound is concave in the mixture probabilities, while the distinct-label probability is constant on this polytope. A positive signed price therefore survives at such a vertex. With two labels every support pair has a single mixing parameter and the truncated signed price is quadratic on its unit interval. This statement concerns mixtures of independently samplable written donor laws.

These tests use the geometry of a projected tower cut without a pair-by-pair search or an exact native-key table. If all projected records coincide, the unequal-label test is zero. A diffuse residual on long basis coordinates can also make both energy upper bounds too large. A general theorem that an input-selected node and window attain positive price, or that their failure gives a preserving cut of bounded total cost, remains open.

## Recovering an exponentially rare positive pair from combined prices

The two path laws may assign exponentially little mass to every useful pair. There is a separate deterministic test for a small number of distinct *unsuccessful joint prices*. It requires no bound on the individual numbers of left and right projections, phases or path energies.

Write \(f(x,y)=B_+1_{\mathrm{labels\ differ}}-U(x,y)\), and divide it by a computable bound at least one so that \(|f|\le1\). The bound follows from the physical projection ranges, the Gram entries and \(B_+\). This rescaling preserves its sign. There is a separated expression with \(R=O(1+s^2+\dim L+a)\) terms, where \(a\) is the number of labels. Expand the projected cross inner product in physical coordinates, the unequal-label indicator by its \(a\) matches, and the trigonometric terms by the scalar characters above. A rational approximation \(\tilde f\) with
\[
                  f-2\epsilon\le\tilde f\le f
\]
has the same separation-rank bound up to a constant. Replace each unit edge phase and scalar coefficient by a certified rational approximation and subtract a common upper bound on the absolute error. Real and imaginary parts of a product of complex rational edge values can be carried with a two-dimensional real state. For a fixed frequency the rational approximants must be fixed per edge before taking powers and retained on all conditional queries.

Compute the rational matrix
\[
           H_{ij}=E[\tilde f^{\,i+j+1}],\qquad 0\le i,j\le k .
\]
Each power of order at most \(2k+1\) expands into at most \(R^{O(k+1)}\) products of features in the separated expression. Each resulting product of characters uses products of the fixed edge weights. Products of additive physical-coordinate readings have degree \(O(k+1)\) and can be transferred by retaining all needed submonomials. Repeated finite-label pins on one donor reduce to a single pin or an inconsistency. This costs \(R^{O(k+1)}2^{O(k+1)}\) times polynomial graph and arithmetic costs, charging the bit lengths of the rational moments. Equivalently one can use the corresponding tensor products of the small weighted automata. Every factor is priced independently on each donor even after prefix restrictions.

Positive inertia of \(H\) gives a rational polynomial \(Q\) of degree at most \(k\) with \(E[\tilde f Q(\tilde f)^2]>0\), by rational symmetric elimination. Descend the two original paths by these same rational prices. At the terminal pair, \(\tilde f>0\), hence \(f>0\); use the rounding procedure following (2). The work depends on the bit complexity of the signed price, without rejection sampling or a division by the positive pair's mass.

For a coverage guarantee, suppose a pair of mass at least \(\eta>0\) has \(f\ge g>0\) and all nonpositive values of \(f\) on the two actual clouds form a set \(D_0\) of cardinality at most \(k\). Neither the pair nor the values are supplied. For the proof take \(Q_0(T)=\prod_{v\in D_0}(T-v)\). At the given pair, \(\tilde f Q_0(\tilde f)^2\ge(g/2)^{2k+1}\) when \(2\epsilon\le g/2\). A nonpositive \(f\) lies within \(2\epsilon\) of one root at its approximant. All other factors are bounded by three in absolute value. Records with positive \(f\) but negative \(\tilde f\) have \(|\tilde f|\le2\epsilon\). Together these two sorts of negative contributions have total absolute value at most \(12\epsilon\,9^k\) for \(\epsilon\le1/4\), including the case \(D_0=\varnothing\). Consequently choosing
\[
        \epsilon < \min\{g/4,\ \eta(g/2)^{2k+1}/(24\cdot9^k)\}
\]
forces positive inertia. The positive quadratic form can be witnessed with rational coefficients even though the unobserved proof polynomial \(Q_0\) may have real coefficients. There is no required separation between distinct nonpositive values. The logarithm of \(1/\eta\) can be bounded from below-bounds on all positive path probabilities of the written finite rational graphs. The needed phase precision also charges \(\log(1/g)\) and the original scaling. Input cutoffs can try successive orders and precisions.

This also covers clusters of nonpositive values. If each lies within \(\rho\) of one of \(k\) fixed centers in \([-1,0]\), the negative contribution from those records is at most \(2(2\epsilon+\rho)^2 9^k\). The contribution from sign changes at positive values remains at most \(2\epsilon\,9^k\). Positive inertia follows when their sum is below \(\eta(g/2)^{2k+1}\). These are conditions on the distribution of the combined, physically verified rounding bound. They allow arbitrary additional positive values and large marginal clouds. No estimate currently forces such clustering in every unresolved full-metric window.
