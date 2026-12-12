# Recovering a shortest vector from noisy scalar objective values

An unmarked price of a randomly perturbed objective can suffice to recover an entire shortest vector. It may be wrong on most queries. The algorithm never needs to recognize an accurate answer, and it tolerates additive error comparable to the perturbation stride. Its cost includes coherent evaluation of the scalar price. A bound on its accuracy frequency for every lattice remains open.

## The value-to-vector reduction

Let \(\mathcal X\subset\mathbb Z^n\) be a nonempty finite set of physical words, with \(\|x\|_1\le B\), \(\|x\|_\infty\le R\), and integer base objective \(a(x)\). Take \(B,R\) nonnegative integers and write
\[
 M(t)=\min_{x\in\mathcal X}(a(x)+t\cdot x).
\]
The input gives a reversible circuit for a scalar reading \(S(t)\), possibly with a distribution of outputs and work registers. Give a declined query a fixed integer value. Suppose that for uniform independent integer tags \(t_i\in[1,H]\),
\[
                 \Pr[|S(t)-M(t)|\le E]\ge\delta ,
\]
averaging over tags and output probabilities. Choose an integer stride \(L\ge1\), a prime \(q>2R\), and put
\[
 K=2\lceil E/L\rceil+1,\qquad G=2BL(q-1),\qquad
 \eta=\frac{nL(q-1)+2nR(2G+3)}H .
\]
Define the circuit through tags \(H+L(q-1)\), using a default outside the original box if desired.

One trial recovers an actual minimizer at the sampled anchor with probability at least
\[
                 \frac1K\big(\delta-\eta-K/q\big)_+^2.
\]
For instance, at \(L\ge\max(1,E)\), \(q\ge4K/\delta\), and \(\eta\le\delta/4\), this is at least \(\delta^2/(4K)\). The density hypothesis applies to the box actually used. A trial uses one coherent price call and its inverse. The arithmetic and Fourier transforms have cost polynomial in the written bit lengths, the dimension and the requested accuracy bits. Any numerical dependence on \(H,L,q,B\) in the price routine must also be paid.

**A neighborhood with a common minimizer.** Fix all coordinates of the anchor \(t\) except \(t_i\). For each possible \(x_i\) keep the least intercept. The lower envelope of these lines has at most \(2R\) breakpoints, since the active slopes are monotone. If a word with a different \(i\)-th digit is within \(G\) of the optimum, move \(t_i\) by \(G+1\) toward the competing slope. Either the optimum started at a tie or the original active slope must cease to minimize somewhere in this interval, by the integer slope gap. Any two different words differ at some site. Thus, except on at most \(2nR(2G+3)/H\) of anchors, there is a unique minimizer \(x\) and the gap to every other word exceeds \(G\). This holds everywhere for a singleton. Since \(\|x-x'\|_1\le2B\), the same \(x\) wins throughout the cube \(t+Lu,\ u\in\{0,\ldots,q-1\}^n\). There \(M(t+Lu)=M(t)+Lu\cdot x\).

For any fixed \(u\), shifting the uniform box by \(Lu\) changes its distribution in total variation by at most \(nL(q-1)/H\), by coupling each coordinate interval. The joint mass of a stable anchor and an accurate reading at a random offset is consequently at least \(\delta-\eta\). This requires no independence of the price errors at neighboring tags.

**The measurement.** Choose an anchor and a uniform \(k\in\mathbb F_q^\times\). Prepare uniform \(u\in\mathbb F_q^n\), using its standard nonnegative representatives in the shifted tags. Compute \(S(t+Lu)\), apply phase \(\exp(2\pi i k\lfloor S(t+Lu)/L\rfloor/q)\), and uncompute. Apply the negative Fourier transform to the offset register. Divide the measured frequency by \(k\) modulo \(q\), take centered integer digits, and verify.

For a stable anchor let \(d_j\) be the distribution modulo \(q\) of \(\lfloor S(t+Lu)/L\rfloor-u\cdot x\) over the uniform offset and ordinary scalar output probabilities. The Fourier amplitude at \(kx\) and zero work registers is \(\sum_j d_j\exp(2\pi i k j/q)\). Indeed, for each offset, computing, phasing and uncomputing a quantum output gives its mean phase on the zero-work component. Orthogonality gives the exact joint probability, averaged over nonzero \(k\),
\[
       \frac{q\sum_j d_j^2-1}{q-1}
        =\frac q{q-1}\sum_j(d_j-1/q)^2.
\]
Dropping the zero-work requirement can only increase verified success. For a deterministic price this is the exact probability of the decoded word. The identity holds for *every* candidate \(x\), even on an unstable anchor or when the price differs from the true minimum at every offset.

Write \(\alpha_t\) for the accuracy probability at a random offset of a stable anchor. On these queries the error residue belongs to at most \(K\) integers modulo \(q\) near the unknown intercept \(M(t)/L\). Cauchy–Schwarz gives \(\sum_j(d_j-1/q)^2\ge(\alpha_t-K/q)_+^2/K\). On unstable anchors set \(\alpha_t=0\). Averaging by convexity and using \(\mathbb E\alpha_t\ge\delta-\eta\) proves the claim. Finite gate errors can be budgeted to a small fraction of this probability using logarithmic accuracy overhead, in addition to the cost of implementing the price at that accuracy.

## Ordinary scalar queries on a short curve

Classical, noncoherent access to the scalar values also suffices under the accuracy-density hypothesis. Use a larger prime \(q\) and let \(u(\lambda)=(\lambda,\lambda^2,\ldots,\lambda^n)\bmod q\) in nonnegative representatives. At one random anchor query \(t+Lu(\lambda)\) for all \(\lambda\in\mathbb F_q\). The shift and stability bounds apply to each offset individually. Let \(\delta_0=\delta-\eta>0\). The expected accurate fraction on stable anchors, counting unstable anchors as zero, is at least \(\delta_0\). Thus with probability at least \(\delta_0/2\) the anchor is stable and at least \(\delta_0/2\) of observed replies are accurate. This also averages stochastic replies with the stated marginal laws.

At such an anchor some polynomial of degree at most \(n\) of the form
\[
                    c+\sum_{i=1}^n x_i\lambda^i
\]
agrees with the floored, reduced replies on at least \(\delta_0 q/(2K)\) positions. Only its constant changes among the at most \(K\) possible error residues. This agreement condition itself suffices for a fixed curve, even for large biases. No intercept is supplied.

Set \(\ell=\lceil\sqrt{q/n}\rceil\). Interpolate a nonzero \(Q(Z,Y)\) vanishing at each observed pair, using monomials of \(Z\)-degree at most \(n\ell\) and \(Y\)-degree at most \(\ell\). There are more than \(q\) coefficients. Substituting a degree-\(n\) candidate gives a polynomial of degree at most \(2n\ell\), so more than \(2n\ell\) agreements force it to vanish identically. Choose \(q>2R\) so \(\delta_0q/(2K)>2n\ell\). Taking \(q\) of order \(n(K/\delta)^2+R+1\) with a sufficiently large constant, then ensuring \(\eta\le\delta/2\), suffices. The density must hold on this tag box.

For extraction remove the common power of \(Z\) from \(Q\). Scan the roots \(y\) of its nonzero specialization at \(Z=0\). For each root substitute \(Y=y+ZY'\), divide by the largest common power of \(Z\), and repeat. If the root had multiplicity \(m\) in the specialization, the removed power is at most \(m\), because the coefficient of \(Y'^m\) begins at order \(m\). The new specialization has degree at most \(m\), since every \(Y'^j\) carries at least \(Z^j\) before division. Hence the list width at every coefficient step is at most \(\ell\). After \(n+1\) steps check the recovered polynomials, decode their signed nonconstant coefficients, and verify the original constraint. All work besides the \(q\) ordinary queries is polynomial in \(n,q\) and written heights. Independent trials yield a classical quasipolynomial reduction for inverse-quasipolynomial accuracy density and affordable queries. The Fourier identity can also detect biased readings below this polynomial-agreement threshold.

## Original lattice objectives

For a native prime kernel take \(\mathcal X=\{x:\|x\|^2=e,\ h\cdot x=0\bmod p\}\) on a nonempty signed grade, with centered integer lifts of \((1,\omega,\ldots,\omega^{n-1})\), and \(a(x)=h\cdot x/p\). Here \(B=e,\ R=\lfloor\sqrt e\rfloor\). At a regular unmarked carry computation a weight supported at residue zero can supply the scalar through its first nonzero raw carry, provided it detects the first occupied carry. A failure to detect it is allowed in the inaccurate fraction. There are no bit-marked or prefix queries. At \(e\le n\), inverse-quasipolynomial \(\delta\) and quasipolynomial \(L\) permit quasipolynomial numerical tag widths. Trying all these grades and retaining the least verified word suffices if the price hypothesis holds on the first occupied grade. [Carry computations](BLIND_RATIONAL_CARRY_SEARCH.md)

For a general positive definite integral Gram matrix \(D\), take a known nonzero basis vector's energy as cap \(U\). In an integral lattice basis, \(|x_i|\le\sqrt{U(D^{-1})_{ii}}\) follows by Cauchy–Schwarz. Encode each coordinate in that interval by an offset and fixed binary digits. The total number \(b\) of bits is polynomial in the input bit length by determinant bounds. Exclude zero, excess energy and invalid encodings. Use the bit vector in the theorem with \(B=b,\ R=1\). After clearing any common metric denominator, multiply the integer energy by a known integer \(A>b(H+L(q-1))\) for the base objective. A difference of one unit in the original integer energy dominates the entire perturbation. A successful query reduction at this cap therefore recovers an original shortest vector without searching all numerical energies. Constructing a weak scalar pricer with the required density and gate cost for these full inputs remains open.

A positive unmarked partition sum gives one sufficient source. With \(C_t(x)=a(x)+t\cdot x\),
\[
 M(t)-\log_2|\mathcal X|
 \ \le\ -\log_2\sum_{x\in\mathcal X}2^{-C_t(x)}
 \ \le\ M(t).
\]
An approximation of this logarithm with additive error \(J\) gives \(E=\lceil\log_2|\mathcal X|+J+1\rceil\) after rounding. On the binary chart \(\log_2|\mathcal X|\le b\). The sum is over the original feasible domain. The cost of computing its logarithm, including its normalization, is part of the price hypothesis.

## A cut from a relaxation and finite comparisons

Let \(Y\) be a relaxed integral grade with an auxiliary congruence, and \(y\in Y\) an attained word. At stride one the raw objective uses the row \(h+p(t+u)\). For a coordinate \(i\), compute
\[
  \min_{\substack{x\in Y\\x_i\ne y_i}}
      (h+pt)\cdot(x-y)+p(q-1)\sum_j\min(0,x_j-y_j).
\]
This is separable on digits, with the same grade and counter as the relaxed search and one mismatch condition. A positive answer certifies that every relaxed minimizer throughout the offset box has \(i\)-th coordinate \(y_i\): for each disagreeing word the expression is its smallest price difference from \(y\) over that box. Different attained words can certify different coordinates. For fixed coordinates \(I\), the relaxed minimum divided by \(p\) and floored then has the form \(\sum_{i\in I}u_i y_i+F(u_{I^c})\). Every Fourier outcome has those certified residues. Alternatively, enumerate only the remaining physical coordinates and test the original energy and congruence. This prices the resulting fiber deterministically. Having a true minimum in some examined fiber remains a coverage condition.

Three computations use degree four, \(p=41,\omega=3\), and phase modulus seven. Independent full signed enumeration gives eight minimum words of squared norm seven and excludes every lower positive grade.

* A min-plus transfer with an original-prime state and a two-color midway restriction returns the correct unmarked least carry on 686 of 2,401 offsets of one stable anchor. Its Fourier probability for the stable minimizing word is \(4/49\), and for any of the eight minima it is \(10/49\). The prime counter is included in the cost. A separately labeled corruption control checks the probability identity. [Scalar readout replay](../code/experiments/perturbed_carry_readout.py)
* A lower price using only a modulus-seven state retains 52 of the 64 grade words, including all eight native words. At a calibrated anchor the lower price is strictly too small at every offset and all its minimizing words are foreign. Its Fourier probability for the stable native minimizer is \(216/16807\), and its probability on any true minimum is \(844/50421\). The anchor was found by consulting the full shell, trying 547 candidates. The uniform frequency baseline is \(8/2401\). [Strict relaxation and search costs](../code/experiments/relaxed_scalar_readout.py)
* A second rule uses only the input and relaxed corner queries during selection. It keeps the first 32 anchors of a fixed seeded sequence whose 16 corners expose two or three distinct relaxed words, all failing the native congruence. It examined 99 anchors using 1,584 corner calls. Averaged over all 32 choices, including 12 with zero native mass, the exact native Fourier probability is \(326831/79060128\), or \(1.24\) times the uniform frequency baseline. All 32 had only foreign relaxed minima throughout the box. Direct uniform sampling of the 64-word physical grade succeeds with probability \(1/8\) and is better on this fixture. The rule and its size were chosen after exploring the fixture. [Input-only anchor selection](../code/experiments/blind_relaxed_anchors.py)

The last replay also applies the fixed-coordinate test before its full-shell audit. It made 280 additional auxiliary gap queries and checked 175 completions across selected fibers with at most two free coordinates. Six fibers returned true minima. At the second retained anchor the certified coordinates were \(x_0=-1,x_3=1\); among 25 completions were \((-1,-1,2,1)\) and \((-1,2,1,1)\), each of squared norm seven. A bound on the remaining dimension for arbitrary inputs is open.

The tag coordinates can themselves preserve the signed rotation and an additional normalizing reflection. A quartic invariant has a polynomial-size inverse even at every truncated dyadic precision. [Rotation-invariant quartic and its inverse](ROTATION_INVARIANT_QUARTIC_TAG.md)

A separate classical replay queries the moment curve and scans grades from one to an input upper bound of ten. On the first occupied grade, 67 of 257 scalar replies gave a common polynomial, above the interpolation threshold of 60. Alternating two raw representative rows at phase modulus 1,021 gave two different unknown intercepts with 138 agreements each, above the threshold of 123. Both runs recovered \((-2,-1,-1,-1)\). The complete grade scans used 1,799 and 7,147 scalar queries. The price routine retains the original modulus-41 state on this finite example. [Classical curve replay](../code/experiments/curve_scalar_readout.py)
