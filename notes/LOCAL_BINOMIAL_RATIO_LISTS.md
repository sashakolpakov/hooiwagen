# Acquire dyadic binomial ratios from separate modular coefficient probes

Let \(n\ge8\) be dyadic, \(R=\mathbb Z[\zeta]\) for \(\zeta\) of order \(2n\), \(K=\mathbb Q(\zeta)\), and \(P=(p,\zeta-\omega)\) for the original odd split prime. Write \(q(f)=\sum_i f_i^2\), \(\sigma(\zeta)=\zeta^5\), and \(\tau(\zeta)=\zeta^{-3}\). The projective pair is

\[
 a(f)=f^2,\qquad b(f)=\sigma(f)\tau(f),\qquad h(f)=a(f)/b(f).
\]

An ordinary coefficient window can fail the single-ratio rank test even when a few ratios suffice. The construction below acquires a short list of exact field ratios from small modular projections of independently priced windows. No dyadic residue or Gaussian line is supplied. The condition is a measured bound on the norm of one coefficient row. [Single-ratio readout](DYADIC_BINOMIAL_READOUT.md)

## Three additive registers per probe

At an auxiliary split prime \(\ell\), take a root \(\alpha\) of order \(2n\), with place \(Q=(\ell,\zeta-\alpha)\). On a written physical digit tape carry the three additive readings

\[
      f(\alpha),\quad f(\alpha^5),\quad f(\alpha^{-3})\pmod\ell.
\]

Form the projective pair from these three readings only at the terminal state. Record the distinct values in \(\mathbb P^1(\mathbb F_\ell)\), omitting the zero pair. For example one further register of size \(s\) enforces a centered raw checksum \(\sum_i w_i f_i\equiv T\pmod s\). A grade cap \(B\), the three reads and that relaxation take at most \((B+1)s\ell^3\) states per layer, with at most \(2\lfloor\sqrt B\rfloor+1\) outgoing digits per state. Additional already priced chart guards can be carried together. This uses the numerical sizes of \(B,s,\ell\). In particular they must be polynomial or quasipolynomial for the claimed time. No register of size \(p\) is required.

Intersect the local lists from any independently priced windows covering one common signed orbit, keeping only their intersection \(S_Q\). The windows may contain different orientations of the orbit. Signed rotation multiplies both pair coordinates by the same power of \(\zeta^2\), a unit at every such place. The actual pair is either zero at \(Q\) or its slope belongs to \(S_Q\). If \(S_Q\) is empty, the actual pair must be zero there; that fact can still contribute to the norm certificate. If a window has no records at all, it fails coverage before any interpolation. Different places may use different windows. For a covering window, the actual target is only needed in the proof of correctness.

## From independent short lists to one exact polynomial

Choose a positive degree \(d\) and form \(H(U,V)=\sum_{j=0}^d c_j U^jV^{d-j}\), with \(c_j\in R\). At each selected place \(Q\), impose that \(H\) vanish on every member of \(S_Q\). These are ordinary linear congruences on the integral coefficient vector. A projective list of size \(l_Q\) has evaluation rank \(\min(d+1,l_Q)\), by Vandermonde interpolation including the point at infinity. Distinct places give independent conditions by CRT, even when they have the same rational residue characteristic. Thus the coefficient lattice has index \(\prod_Q(NQ)^{\min(d+1,l_Q)}\) in \(R^{d+1}\), and integral normal form computes a basis. It is an invariant rank-\((d+1)\) \(R\)-module. At fixed \(d\) the bounded-module short-vector subroutine has quasipolynomial cost. The replay uses exact-Gram LLL and tests its actual output. [Fixed-rank short-vector bound](BINARY_FORM_DESCENT.md) · [Supplied modular projective lists](DENSE_PROJECTIVE_PRICING.md)

For a nonzero row \(c\), let \(\|c\|\) be its Euclidean length in coefficients and \(D=\prod_Q NQ\). On every covered word through \(B\), \(H(a(f),b(f))\) is divisible by all selected places, including the places where the actual pair is zero. At any complex embedding \(\rho\), Cauchy–Schwarz gives

\[
 |\rho H(a,b)|\le\sqrt{d+1}\left(\sum_j|\rho c_j|^2\right)^{1/2}
                         \max(|\rho a|,|\rho b|)^d.
\]

By Parseval, the geometric mean of the middle factor is at most \(\|c\|\). The geometric mean of the last maximum before exponentiation is at most \(2B\): bound the maximum by \(|\rho f|^2+|\rho\sigma(f)|\,|\rho\tau(f)|\), use arithmetic mean, then use Cauchy–Schwarz on the second term. It follows that if

\[
           D^{1/n}>\sqrt{d+1}\,\|c\|(2B)^d,
\]

the polynomial vanishes exactly on every covered \((a(f),b(f))\). This is an integer comparison after squaring and taking the \(n\)-th power. To process partial agreement replace \(D\) in the sufficient threshold by the product of norms over the covered places. The computation of the form uses all listed local conditions and does not guess those places. The direct certificate remains valid even when every window and their common ordinary pair space have dimension too high for a single-ratio cut.

A place with only residue-field reports can also contribute several powers. Choose \(1\le m_Q\le d\). At each listed slope use an affine chart with unit denominator. For a chosen integral lift of the slope impose \(H^{[j]}(r)\equiv0\pmod{Q^{m_Q-j}}\) in that chart for \(0\le j<m_Q\), where superscripts are Hasse derivatives. Taylor expansion gives \(Q^{m_Q}\)-divisibility on any matching slope. If the pair is zero modulo \(Q\), homogeneity gives \(Q^d\)-divisibility directly. The index cost is at most \(\prod_Q(NQ)^{l_Q m_Q(m_Q+1)/2}\), while the certified \(D\) becomes \(\prod_Q(NQ)^{m_Q}\). The powered congruences are constructed from the same residue-field lists, without a higher-precision physical tape. The fixed-rank short-vector bound gives a sufficient input-computable threshold using this index upper bound and the approximation factor. The measured vector criterion can be stronger.

Since \(b(f)\ne0\) in the field for nonzero \(f\), factor the nonzero polynomial \(H(U,1)\) over \(K\). It has at most \(d\) field roots. Keep dyadic units, reduce each to the precision required by the dyadic readout, and solve the verified original Gaussian leaves. Exact number-field factorization and arithmetic cost polynomial in the written form data. Any chart-specific energy or raw constraint can also be enforced on a returned Gaussian line as an affine rank-two integer problem. When no root can produce a covered word, the measured norm gap is an exclusion certificate for that chart. [Polynomial-time field factorization](https://ir.cwi.nl/pub/2541/2541D.pdf) · [Dyadic inversion and original line tests](DYADIC_BINOMIAL_READOUT.md)

## What a complete ratio distinguishes

Two nonzero field words with the same exact \(h\) differ by a root of unity and a nonzero Gaussian field scalar. In fact let \(u=f/g\). The group-ring Bézout identity in the dyadic readout implies that \(\sigma(u)/u\) is a root of unity, say \(\zeta^j\). Its norm to \(\mathbb Q(i)\) is one by telescoping. For \(m=n/2\), the sum \(1+5+\cdots+5^{m-1}\) has 2-adic valuation \(\log_2 m\), since \(v_2(5^m-1)=2+\log_2 m\). Thus \(4\mid j\). Dividing \(u\) by \(\zeta^{j/4}\) makes it fixed by \(\sigma\), whose fixed field is \(\mathbb Q(i)\). Conversely both factors leave \(h\) invariant. Thus one exact ratio represents one rotation orbit of Gaussian lines. The dyadic decoder may manage several lines in that orbit.

This class separation already holds at modulus \(M=2^A>4B^2\) on words with \(q(f),q(g)\le B\). Equal ratios modulo \(M R_2\) make \(a(f)b(g)-a(g)b(f)\) divisible by \(MR\), since both denominators are integral. With normalized embedding magnitudes for \(f,g\) obtained by dividing by their respective square roots of energy, bound the normalized cross product pointwise by

\[
 (|f_\rho|^2+|g_\rho|^2)
 (|f_{\sigma\rho}|\,|f_{\tau\rho}|+|g_{\sigma\rho}|\,|g_{\tau\rho}|).
\]

Each factor has arithmetic mean at most two. Restoring energies, the nonzero cross product would have normalized absolute norm at most \(4q(f)q(g)\le4B^2\), below its divisibility bound. This is a separation threshold. The dyadic decoder has its own precision and approximation requirements.

## Finite native replay

Run `python3 experiments/local_binomial_ratio_lists.py` with python-flint and SymPy. At \(n=8,p=449,\omega=35\), ordinary LLL supplies cap seven. The replay tries every positive first digit through the cap, every positive grade and all allowed integer carries for the input-centered row. Any nonzero native word can be signed and rotated into this union. The raw moduli \(173,223\) and auxiliary primes \(17,97,193\) were selected during fixture exploration and are fixed before computing any tape in the replay. It makes 296,736 transitions, with at most 3,081 reachable states on a single layer. Among 29 chart queries, 14 are empty on at least one raw relaxation. All 15 remaining forms pass the exact norm test and are processed. The final minimum is seven, independently verified with a half-ball check in the original lattice.

At the chart with first digit one, grade seven and raw carry zero, each raw mask admits five physical records, four genuine and one foreign. Both ordinary pair spaces and their intersection have rational dimension twelve. The single-ratio rank test returns no reading. The modular solver instead acquires exactly two projective slopes at each of the 24 auxiliary places. The quadratic form has squared coefficient length 7,114. Its gap follows from \((17\cdot97\cdot193)^2>3\cdot7114\cdot14^4\). It splits into two exact dyadic unit ratios. Original readout returns eight verified shortest representatives, four per ratio. The rational-space comparison and physical record counts are a separate audit. The modular acquisition does no literal enumeration of raw-compatible words and uses no supplied word or ratio. [Exact acquisition and audit](../code/experiments/local_binomial_ratio_lists.py)

The bound still depends on finding useful modular lists or a short form on an unknown winning orbit. When local lists fill the field, positive interpolation gain is absent. The observed successful window gives a strict alternative to a rational rank-one pair test on this input.
