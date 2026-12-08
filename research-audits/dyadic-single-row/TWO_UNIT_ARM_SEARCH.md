# Searching for a shortest word as a sum of two unit multiples

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(F=K^+\), \(d=n/2\), with \(n\ge2\) a power of two. Let \(I\) be any fractional \(R\)-ideal with a positive rational invariant quadratic form \(q\). Write \(G\) for its Gram matrix, \(g=(\det G)^{1/n}\), and \(E=R^\times\). In an ideal chart, take one embedding from each conjugate pair and write
\[
 q(x)=\operatorname{av}_i\alpha_i|\sigma_i x|^2,\qquad
 \gamma_a=\operatorname{GM}_i(\alpha_i|\sigma_i a|^2)=g D_a^{2/n},
 \qquad D_a=[I:aR].
\]
Here and below \(a\in I\) is nonzero. The identity follows by taking determinants of the Gram matrix in the signed orbit basis of \(aR\). In particular \(D_a^{2/n}\le q(a)/g\). Minkowski's cube bound gives \(\mu(I)\le ng\), where \(\mu\) is the squared minimum.

**Two-term search.** From the written \(G,J\) of any marked unary input one can find nonzero \(a,b\in I\) with \(aR+bR=I\), \(q(a),q(b)\le n^{O(1)}g\), and \(a\bar b-\xi\bar a b\ne0\) for every root of unity \(\xi\) in \(K\). This step takes expected quantum \(n^{O(\log n)}\operatorname{poly}(S)\) time for input bit length \(S\). For these anchors the search below lists all words through \(ng\) of the form \(au+bv\), subject to the stated circular-unit cosets for \(u,v\). Every output is checked in the original metric. If a shortest word has this form in the searched cosets, the least returned word solves exact SVP. This applies to nongenerating words in nonprincipal ideals as well.

The qualification on the representation matters. For a natural random choice of two short generating elements, we prove on every input that both elements individually generate the ideal together with a fixed unknown winner with constant probability. For the very same choice, the probability of representing **any** winner as one or two unit multiples is \(\exp(-\Omega(n\log n))\), even allowing the entire unit group.

## Obtaining the two elements

The input may be an abstract lattice with its integral scalar \(J\). Take any nonzero written column \(c\). Its orbit matrix \(P=(c,Jc,\ldots,J^{n-1}c)\) is rationally invertible by irreducibility of \(X^n+1\). In the chart \(c\mapsto1\), \(I=P^{-1}\mathbb Z^n\) in power-basis coordinates. The Gram matrix on the power basis is \(P^tGP\). Its Fourier eigenvalues are the \(\alpha_i\) in this chart. Rational arithmetic, including \(P^{-1}\), has polynomial bit size in \(S,n\). Thus even an ideal of unknown class requires no principal-ideal solver or supplied generator.

The canonical filtration of a unary ideal has one slope. Its first term is canonical, hence preserved by \(J\), and any nonzero rational \(J\)-stable subspace is the whole space. Theorem B(b) therefore returns \(a\ne0\) of length at most \(\Phi_n\sqrt g\), with \(\Phi_n=(\sqrt n+7)^2/(2\pi)\). Retry recognized failures. In particular \(D_a\le\Phi_n^n\). [Theorem B(b) and its output guarantee](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423)

Sample a uniform \(b_0\in I/aR\) by Smith form and test \(aR+b_0R=I\) by Hermite form on the two orbit matrices. Put \(A=(a)I^{-1}\). Locally at each \(\mathfrak p\mid A\), \(I/aR\) is free of rank one over \(R/\mathfrak p^{v_{\mathfrak p}(A)}\) on that component. Thus a uniform class generates with probability \(\prod_{\mathfrak p\mid A}(1-1/N\mathfrak p)\). There is one dyadic prime. Every odd prime ideal has norm \(p^f\equiv1\bmod 2n\), hence at least \(2n+1\). There are \(O(n)\) such factors of \(A\) by the bound on \(D_a\). The probability is bounded below by an absolute constant, including the trivial quotient. This computation needs no factorization.

Subtract a multiple of \(a\) by independently rounding the rational coefficients of \(b_0/a\) to nearest integers. The resulting \(b\) has length at most \(n\|a\|/2\), since the \(n\) rotations of \(a\) have equal length. If \(b=0\), then \(I=aR\), and we may set \(b=a\). Pick \(c_1=1\) or \(\zeta\) so that \(b/a\notin c_1F\). Each condition \(a\bar b'-\xi\bar a b'=0\) describes an \(F\)-line in the variable \(b'/a\). The affine line \(b/a+c_1F\) misses the origin and meets each of these at most once. Try \(b'=b+t c_1a\), \(0\le t\le2n\). At least one passes all \(2n\) exact tests. This preserves ideal generation and gives \(\|b'\|\le(1+5n/2)\|a\|\). We use the resulting element as \(b\). Exact norms, membership, and both indices can be independently checked.

## Why cancellation has a bounded logarithmic cost

At each embedding let \(\theta_i\) be the angle between the complex numbers \(\sigma_i(au)\) and \(\sigma_i(bv)\). Kronecker's theorem shows that \(u/\bar u\) is a root of unity, since it is an algebraic integer with modulus one everywhere. Set \(\xi=(v/\bar v)/(u/\bar u)\). Then
\[
 2|\sin\theta_i|=
  \frac{|\sigma_i(a\bar b-\xi\bar a b)|}{|\sigma_i(ab)|}.
\]
The field element in the numerator is nonzero and belongs to \(I\bar I\). The norm of its principal ideal is at least \(N(I\bar I)\). Since \(|N_K(ab)|=D_aD_b N(I)^2\), multiplication over conjugate pairs gives
\[
                  \operatorname{GM}_i|\sin\theta_i|
                  \ \ge\ \frac{1}{2(D_aD_b)^{1/n}}.                  \tag{1}
\]
The conclusion concerns the geometric mean. Individual angles may be small.

Write \(x=au+bv\) with \(q(x)\le ng\). Projection perpendicular to the second summand gives \(|\sigma_i(au)|\,|\sin\theta_i|\le|\sigma_i x|\). Let \(l_{a,i}(u)=\frac12\log(\alpha_i|\sigma_i(au)|^2/\gamma_a)\). Its sum over \(i\) is zero. Jensen's inequality and (1) give
\[
 \begin{split}
 \operatorname{av}|l_{a,i}(u)|
  &=\operatorname{av}\log^+(\alpha_i|\sigma_i(au)|^2/\gamma_a)\\
  &\le \log(1+q(x)/\gamma_a)-2\operatorname{av}\log|\sin\theta_i|\\
  &\le L:=\log(1+n)+2\log\!\big(2(D_aD_b)^{1/n}\big)=O(\log(2n)).
 \end{split}                                                        \tag{2}
\]
The same bound holds for \(l_{b,i}(v)\). For later use, \(\operatorname{av}|l_{a,i}(1)|\le\log(1+q(a)/\gamma_a)\) and the corresponding inequality holds for \(b\). Thus for short anchors both units themselves satisfy \(\operatorname{av}|\log|\sigma_i u||,\operatorname{av}|\log|\sigma_i v||=O(\log(2n))\). These estimates are uniform in the metric and its condition number.

**Actual list and time.** Let \(C\le E\) be the roots and the circular units. Supply units \(v_a,v_b\) and positive integers \(e_a,e_b\). For the first list require \(u^{e_a}\in v_a C\), for the second \(v^{e_b}\in v_b C\). The log-grid proof for one principal ideal uses only an \(\ell^1\) log bound before its final energy test. Apply it to the two centers \(l_a(1),l_b(1)\), using (2). For clarity, if \(K_0\) is the inverse circular log matrix on the zero-sum subspace, then \(d\max_{ij}|(K_0)_{ij}|=O(\log^3(2n))\). A vector of \(\ell^1\) norm at most \(dL\) is the mean of a distribution on \(0,\pm\lceil dL\rceil e_i\). Enumerating all sequences of \(O(e^2(1+L)^2\log^7(2n))\) such atoms includes a mean for which every inverse-log coordinate is accurate within \(1/(4e)\), by Hoeffding and a union bound. Round after applying the known log center and the chosen coset shift, try every torsion factor, and factor \(Z^e-w\) over \(K\) to recover the candidate units. The cited proof supplies the precision and coefficient-height estimates even for spurious rounded candidates. [Circular log search, exponent extraction and arithmetic bounds](CIRCULAR_COSET_GENERATOR_SEARCH.md#enumerating-exponent-vectors-and-extracting-roots) · [CDPR on circular log coordinates](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf)

Keep the individual candidate units without imposing an individual energy cutoff on \(au\) or \(bv\). Take the Cartesian product and test \(0<q(au+bv)\le ng\) in the written lattice. Equivalently the upper comparison is \(q(au+bv)^n\le n^n\det G\). Include the analogous one-term lists if desired. The total exponent for the list product is
\[
 O\big((e_a^2+e_b^2)(1+L)^2\log^8(2n)\big).
\]
The remaining factor is polynomial in \(S,n,e_a,e_b\), including the written coset representatives. Even large individual arm energies have polynomial bit length. For supplied polylogarithmic exponents this is broad quasipolynomial time. At \(e_a=e_b=1\) the displayed bound is \(\exp(O(\log^{10}(2n)))\), above the desired \(n^{O(\log n)}\). Degree two has four units and can be done directly.

Taking \(v_a=v_b=1\) and trying all \(e_a,e_b\le H\) covers unknown winning cosets of orders at most \(H\). Covering all cosets by representatives at \(e_a=e_b=1\) instead uses \([E:C]=h^+(2n)\) lists on each side and charges their product, and the cost of obtaining the representatives. A uniform polylogarithmic exponent of this quotient remains unproved. The probability bounds below allow *all* units. [Coset acquisition, regulator bound, and class number scope](CIRCULAR_COSET_GENERATOR_SEARCH.md#what-one-needs-to-know-about-the-full-unit-group)

There is also a directly computable constraint on the cofactor \(B=(x)I^{-1}\). Ideal divisibility gives
\[
 B+\bar B\ \mid\ (a\bar b-\xi\bar a b)(I\bar I)^{-1}.                \tag{3}
\]
Indeed \(a\bar b-\xi\bar a b=(x/u)\bar b-\xi(\bar x/\bar u)b\). The \(2n\) ideals on the right are nonzero and integral and have polynomial bit size. Factoring their integer norms and factoring the defining ring polynomial at the resulting rational primes, with the unique ramified prime handled directly, lists all possibilities for the prime support of \(B+\bar B\) whenever a representation exists. This incurs polynomial quantum factoring time; (1)–(2) and the log search do not need those factorizations. Also \(aR+xR=bR+xR=I\), because both coefficients are units.

## Listing over the entire unit group without computing it

For a numerical upper bound \(H\ge1\) on \(\operatorname{av}|\log|\sigma_i u||\), the following algorithm finds a superset of all such units. Enumerate integer tuples \((k_1,\ldots,k_d)\) with \(\sum|k_i|\le64dH+d\), retaining those with \(-1/64\le\operatorname{av}c_i\le0\), where \(c_i=k_i/64\). The bounds may be rounded upward. There are at most \(2^d\binom{d+\lfloor64dH+d\rfloor}{d}\le[C(1+H)]^d\) tuples for an absolute \(C\). The floors of \(64\log|\sigma_i u|\) occur in this list, since the log coordinates sum to zero.

For each tuple, target the algebraic integer \(h=u\bar u\in R\). Use target values \(t_i=\exp(2c_i)\) and metric eigenvalues \(W_i=\exp(-4c_i)\), each duplicated on its conjugate pair. The intended coefficient lattice is \(R\), with marking multiplication by \(\zeta\). In the box of \(u\),
\[
  \sqrt{W_i}\,|\sigma_i h-t_i|\le e^{1/32}-1,\qquad
  (\operatorname{GM}W)^{1/2}=e^{-2\operatorname{av}c_i}\ge1 .
\]
Make rational coefficient approximations to the target and symmetric negacyclic Gram so that \(\sqrt{W_i}|\widetilde t_i-t_i|\le1/100\) and \(|\widetilde W_i/W_i-1|\le1/100\) in every embedding. One implementation takes inverse Fourier transforms, rounds coefficients with a fine uniform dyadic denominator, and pairs conjugate coefficients to preserve reality. It suffices to take absolute coefficient error below the desired minimum spectral tolerance divided by \(2n\). Since \(|c_i|\le d(H+1)\), this costs \(O(d(H+1)+\log(2n))\) precision bits beyond routine guard bits. The weighted distance is then less than \(0.1\) times the determinant radius. Unary semistability identifies this with the smallest normalized determinant. Theorem B(a) with \(\gamma=3\) returns a list of at most one word covering a radius of at least one third the determinant radius. For each result \(h\), factor \(Z^2-\xi h\) over \(K\) for every root of unity \(\xi\), and retain actual integral units \(u\) satisfying \(u\bar u=h\). The matching phase is \(\xi=u/\bar u\). Retry recognized failures. [The guaranteed list radius and size](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L412)

For the anchors above, (2) and the one-anchor bounds before the coset search give a public \(H=O(\log(2n))\) for both multipliers. An integer upper estimate of that size suffices. The resulting common unit list, followed by exact testing of all pairs, costs at most
\[
                [C(1+H)]^n n^{O(\log n)}\operatorname{poly}(S,n).
\]
This fully prices unknown unit cosets independently of the real class number. It is slower asymptotically than applying a general singly exponential SVP algorithm to the original lattice. For a small number of known circular cosets, the preceding sparse log grid gives the better guarantee.

## A random pair can pass both coprimality tests and miss every shortest word

Start with the short generators \(a_0,b_0\) constructed above. Let \(Q=2048n^2\). Independently draw \(T,T'\) in \(R\) by drawing each of the \(n\) power-basis coefficients uniformly from \(\{0,\ldots,Q-1\}\). Form
\[
                  a=a_0+b_0T,\qquad b=b_0+aT'.
\]
These two elementary changes preserve \(aR+bR=I\). Each output length is bounded by a fixed polynomial in \(n\) times \(\sqrt g\), by the triangle inequality. If \(a=0\) or transversality fails one may redraw. We first count those trials unconditionally.

Fix any unknown shortest \(w\) and let \(B=(w)I^{-1}\). Hadamard gives \(NB\le n^{n/2}\), so \(B\) has at most \(n/2\) distinct odd prime divisors. At a prime \(\mathfrak p\mid B\) with \(b_0\in\mathfrak p I\), the residue of \(a\) in \(I/\mathfrak p I\) is automatically nonzero. Otherwise its vanishing specifies one residue for \(T\); for \(N\mathfrak p=p^f\), the first \(f\) powers of \(\zeta\) form a residue-field basis. Conditional on the remaining digits the probability is at most \((1/p+1/Q)^f\). If \(p\le Q/(64n)\) this is at most \(e^{1/64}/p^f\). Otherwise it is at most \((64n+1)/Q\le1/(2n+1)\). Each odd prime thus costs at most \(e^{1/64}/(2n+1)\). The dyadic prime costs at most \(1/2\), since \(Q\) is even. The union bound proves \(\Pr(aR+wR=I)>0.24\). The same conditional argument gives \(\Pr(bR+wR=I\mid a)>0.24\) for every first choice, using \(aR+b_0R=I\). Consequently both co-generations hold with probability exceeding \(0.24^2\).

Given \(a\ne0\), each condition \(a\bar b=\xi\bar a b\) restricts \(T'\) to a rational affine space of dimension \(d\). Fixing \(d\) suitably chosen coordinates leaves at most one solution in the other \(d\) coordinates. Thus the unconditional probability that \(a=0\) or the output fails transversality is at most \(Q^{-n}+2nQ^{-d}\).

To quantify the remaining loss, put \(\lambda(u)=(\log|\sigma_i u|)_i\). For any nontorsion unit, \(\eta=u\bar u\) is a totally positive integral unit distinct from one. Each \(\eta_i-1\) is nonzero. Its nonzero integer norm and the identity \(|e^{2t}-1|=e^t2\sinh|t|\) give
\[
 0\le\operatorname{av}_i\log(2\sinh|\lambda_i(u)|)
    \le\log\!\left(2\sinh\big(\operatorname{av}_i|\lambda_i(u)|\big)\right).
\]
The second inequality uses concavity on the positive real axis. Thus distinct log-unit vectors have mean \(\ell^1\)-distance at least \(c_0=\operatorname{arsinh}(1/2)=\log((1+\sqrt5)/2)\). Pack disjoint balls of radius \(c_0/2\) in the zero-sum hyperplane and multiply by the \(2n\) torsion choices. The number of units with mean \(\ell^1\) log size at most \(H\) is at most
\[
                        U(H)=2n(1+2H/c_0)^{d-1}.                      \tag{4}
\]
This count does not assume any bound on a class number.

For all sampled short transverse pairs, (2) and the anchor bounds give a common \(H=C\log(2n)\) for any two units representing any shortest word. For a single arm this follows directly from Jensen applied to that arm and its anchor. The number of shortest words is at most \(3^n\), by packing balls of radius half the minimum length. For fixed nonzero \(a\), a triple \(w,u,v\) determines \(b=(w-au)/v\) and hence at most one \(T'\). A pair \(w,v\) similarly determines the single-arm case \(w=bv\). In the first draw, \(w,u\) determine at most one \(T\) for \(w=au\). Therefore the unconditional success probability for any of these representations is at most
\[
 Q^{-n}+2nQ^{-d}
      +\frac{3^n\left(U(H)^2+2U(H)\right)}{Q^n}
       =\exp(-\Omega(n\log n)).                                     \tag{5}
\]
Conditioning on successful public transversality changes this by a factor tending to one. Conditioning also on the hidden pair of co-generations costs at most a constant. This estimate holds even if the desired winner and its two full-unit cosets are chosen after seeing the pair. It applies to these independent random coefficient draws. Deliberately constructing anchors from specific metric information constitutes a different selection rule.

A small fixed example exhibits the residue obstruction already in the second-generator step. In the coefficient metric on \(I=R\) take \(a=3+\sqrt2\), whose squared length is \(11\) and whose coefficients are primitive. For every dyadic \(n\ge8\), \((a)\) consists of one conjugate prime pair above \(7\). Indeed \((3+\sqrt2)(3-\sqrt2)=7\), \(N_K(a)=7^{n/2}\), and \(7\) has order \(n/4\) modulo \(2n\), as \(v_2(7^{2^j}-1)=j+3\) for \(j\ge1\). No power of \(7\) equals \(-1\bmod16\). Thus \(R/(a)=k\times k\) with \(|k|=7^{n/4}\) and conjugation interchanges the two factors. For a uniform generator \(b_0\bmod(a)\), \(b_0/\bar b_0\) is uniform in a group of size \(|k|-1\). Every shortest \(w\) is a scalar root. If \(w=au+bv\) or \(w=bv\), then \(b_0\) is the reduction of the unit \(w/v\); its phase has at most \(2n\) choices. Success probability is at most \(2n/(7^{n/4}-1)\), unchanged by any adjustment to \(b\) modulo \(aR\). The anchor \(a\) alone generates no shortest word. Choosing \(a=1\) solves this same lattice immediately.

**More terms.** In a search that explicitly restricts every multiplier to mean log size at most \(H\), (4) still prices the coverage of random anchors. If each of \(r\) anchors, conditional on its predecessors, has \(Q^n\) equally likely distinct values, take the last occupied anchor in a proposed representation. A chosen nonempty support, a word and its unit tuple determine that anchor once its predecessors are fixed. Thus the probability of representing any winner is at most \(3^n((1+U(H))^r-1)/Q^n\). For \(H=O(\log n)\) and \(r=o(\log n/\log\log n)\) this is \(\exp(-\Omega(n\log n))\). The unconditional angle bound (1) uses two vectors in a real plane. With additional terms, large subsums can cancel: for instance \(at+bt-(a+b)t+w=w\) for every unit \(t\). An extension to unrestricted unit coefficients would require a bound on at least one representation for each desired word. Neither random co-generation nor the two-term logarithmic estimate establishes that bound.
