# Walsh measurements of a physical address

Let the address be \(a\in\mathbb F_2^b\). A valid address specifies a physical integer point \(x(a)\in\mathbb Z^n\). Assume the assignment is injective on valid addresses. Let \(\pi_a\) be an input-specified probability on those addresses, extended by zero elsewhere. The operations needed below are clean preparation of \(\sum_a\sqrt{\pi_a}|a\rangle\), reversible evaluation of the address and its additive prime syndrome \(s(a)=\sigma(x(a))\), and ordinary verification of a physical difference. The preparation cost enters once per sample. Computing the syndrome and uncomputing the physical evaluation leaves exactly the two registers

\[
             \sum_a\sqrt{\pi_a}\,|a,s(a)\rangle .
\]

Ancillas distinguishing two equal-syndrome paths would change the following law. Read the address after its binary Walsh transform, and call the result \(k\). The interference here is the period measurement in Simon's algorithm. Simon's original discussion also treats an XOR period obeyed by a fraction \(1-O(1/b)\) of a uniform input cube. [Simon, *On the Power of Quantum Computation*, 1997](https://doi.org/10.1137/S0097539796298637)

## What a measured subspace certifies

For an address shift \(d\), write

\[
 C_d=\sum_{a:\,a,a+d\;\mathrm{valid},\;s(a)=s(a+d)}
                    \sqrt{\pi_a\pi_{a+d}}.
\]

Expanding the Walsh measurement gives \(\mathbb E(-1)^{k\cdot d}=C_d\). For any linear subspace \(D\) of shifts, possibly chosen using earlier samples, let \(\alpha_D\) be the conditional chance that a **fresh** row lies in \(D^\perp\). Character orthogonality gives

\[
 \alpha_D=|D|^{-1}\sum_{d\in D}C_d
     =|D|^{-1}\sum_{U,s}
           \left(\sum_{a\in U:\,s(a)=s}\sqrt{\pi_a}\right)^2 ,
\]

where \(U\) ranges over cosets of \(D\). This measures an agreement on the current window, using the full prime syndrome before the Walsh measurement.

**Physical readout.** Suppose all valid physical points belong to one Euclidean ball of squared radius \(B/2\), with \(B\) a positive integer. Put \(r=\min(n+1,B+1)\). Draw \(a\sim\pi\) and \(d\) uniformly in \(D\), independently. Return \(x(a)-x(a+d)\) if both addresses are valid, the difference is nonzero, its syndrome vanishes and its squared norm is at most \(B\). The probability of returning a verified word is at least

\[
                        \alpha_D/r-1/|D|.
\]

To prove this, fix one group \((U,s)\). Join distinct points by an edge when their squared distance exceeds \(B\). In a clique, vectors about the ball center have pairwise strictly negative inner products. There are at most \(n+1\) such vectors. Indeed if more than \(n+1\) vectors occur, affine dependence gives disjoint positive and negative parts of a nonzero relation of coefficient sum zero. The common vector represented by its two positive combinations would have negative squared norm. Also for \(m\) clique points centered at the ball center, the sum of all squared pair distances equals \(m\sum_i\|x_i\|^2-\|\sum_i x_i\|^2\le m^2B/2\). Each of the \(\binom m2\) distances is at least \(B+1\), so \(m\le B+1\).

With nonnegative vertex weights of sum \(W\), the ordered weight on edges is at most \((1-1/r)W^2\). For a direct proof take two nonadjacent positive-weight vertices and transfer their combined weight to the one having greater neighbor weight. This preserves the total and weakly increases edge weight. Repeating leaves a clique with at most \(r\) vertices, where Cauchy bounds the diagonal weight below by \(W^2/r\). Apply this bound to each group with weights \(\sqrt{\pi_a}\). Sum, divide by \(|D|\) and subtract the physical diagonal of weight \(1/|D|\). Finally the acceptance predicate is symmetric in the addresses. Its actual probability, weighted by \((\pi_a+\pi_{a+d})/2\), dominates its geometric-mean weight. This proves the claim. For at most \(A\) valid aliases per point the physical diagonal contributes at most \(A/|D|\), by Cauchy.

The entire argument also works for radius squared \(\lceil B/2\rceil\), including odd \(B\), with \(r=2n+1\). A bad clique then has nonpositive off-diagonal inner products about the center. Normalize its \(m\) nonzero centered vectors to unit length. Their Gram matrix has trace \(m\) and squared Frobenius norm at most \(2m\), since \(t^2\le -t\) for \(-1\le t\le0\) and the sum of all entries is nonnegative. Its rank is at least \(m/2\) and at most \(n\). At most one further vector is the center itself.

## Learning the next address window

Start with \(D=\mathbb F_2^b\). As long as \(|D|>4r\), run \(\lceil4r\log 2\rceil\) physical readout trials. If none succeeds, sample a fresh Walsh row \(k\), store it and intersect \(D\) with \(k^\perp\). Each round has conditional probability at least \(1/2\) of finding a verified word or halving \(D\). For \(\alpha_D\ge1/2\) this follows from the physical readout. For \(\alpha_D<1/2\) it follows from the fresh row. The expected time to a word or \(|D|\le4r\) is at most \(2b\) rounds by summing waiting times. Stopping after \(t=8(b+1)\) rounds loses probability at most \(1/4\).

The reduced space might have lost the useful shift. The following recovery bound charges that event. Suppose there exists \(d_*\ne0\) with

\[
       1-C_{d_*}\le (h+1)/(2t).
\]

Suppose further that a physical trial at this *one particular shift*, using \(a\sim\pi\), passes the explicit affordability and nonzero tests with probability at least \(\gamma>0\). Neither the shift nor a physical point realizing it is supplied. One sufficient condition for the second hypothesis is geometric-mean mass at least \(\gamma\) on affordable pairs at \(d_*\), by the same symmetry argument.

For \(t\) independent pre-drawn rows the expected number of violations of \(k\cdot d_*=0\) is at most \((h+1)/4\). Markov bounds the chance of more than \(h\) violations by \(1/4\). The adaptive process uses only a prefix of these rows. On reaching a reduced space, try each possible set of at most \(h\) omissions among the stored rows. The kernel of the remaining rows has size at most \(4r\,2^h\), since each omitted row costs at most one binary rank. Compute its basis and enumerate the shifts. Test each by independent physical trials at that fixed shift. The union bound for the two possible failures above leaves probability at least \(1/2\) for an early word or inclusion of \(d_*\). With \(\lceil\log(2)/\gamma\rceil\) trials per listed shift the overall success probability is at least \(1/4\). Every output passes the original norm and syndrome tests.

For \(0\le h\le t\) the number of shifts tested, with duplicates charged, is at most \(4r2^h\sum_{i=0}^h\binom ti\). This is quasipolynomial for polylogarithmic \(h\), inverse-quasipolynomial \(\gamma\), and polynomial \(b,B\) and preparation cost. All prime calculations are reversible arithmetic at bit cost polynomial in the input. If a bounded-error implementation prepares each two-register state to trace distance \(\eta\), at most \(t\eta\) must be subtracted from the success guarantee for the quantum measurements, by coupling those rows. Classical physical draws and validations have been taken exact.

Two charts may use different address maps by adding one chart bit, preparing both with equal amplitude, and writing their syndromes in the same output register. A candidate shift with chart bit one then compares different charts. The readout proof applies whenever their union lies in the stated ball, with any repeated physical points charged as aliases. On opposite disjoint coordinate blocks of caps whose sum is at most \(B\), all cross-chart syndrome matches between nonzero points automatically have affordable distance.

## The assumption on a product of signs

For an ordinary independent bit source let \(x(a)=c+\sum_i a_i v_i\). Write \(p_i=\Pr(a_i=1)\). Directly factoring \(\sqrt{\pi_a\pi_{a+d}}\) over coordinates gives

\[
 C_d=\prod_{i\in\operatorname{supp}d}2\sqrt{p_i(1-p_i)}\;
   \Pr_{\text{independent fair signs}}\!
       \left[\sum_{i\in\operatorname{supp}d}\pm\sigma(v_i)=0\right].
\]

If one active generator has nonzero label at the odd prime, its two signs produce distinct values with all other signs fixed. Consequently \(C_d\le1/2\). Thus a signed product source with native-informative generators requires an additional physical correlation or an alternative addressing rule to satisfy the near-period hypothesis. The rank process can reduce its space to the zero mask. Its unconditional progress bound accounts for this outcome and supplies no empty-shell certificate.

## Physical weights under an arbitrary change of address

Suppose \(X\) is a fixed set of physical words, \(\nu\) fixed physical weights, and \(\epsilon_p\) their total mass on points with at least one distinct partner in \(X\) at the same prime syndrome. A prime-dependent permutation of addresses can be chosen freely. If the physical weights are \(\nu\), the reduced density of the address after writing the syndrome has trace distance at most \(\epsilon_p\) from the diagonal matrix of its weights. Indeed the two densities coincide on every singleton fiber. On the orthogonal sum of the remaining fibers each is positive of trace \(\epsilon_p\). The same bound holds if the preparation attaches arbitrary phases to the amplitudes. Thus every Walsh outcome distribution has total variation distance at most \(\epsilon_p\) from the uniform distribution on the entire address cube. This holds even when the physical support uses only a fraction of the addresses.

More generally allow input-dependent physical weights \(\pi_{p,t}(x)\le L\nu(x)\) at every queried history \(t\), as well as arbitrary history-dependent injective address assignments. The probability of seeing any distinguishing event in \(T\) successive dephased Walsh draws changes by at most \(TL\epsilon_p\) when those draws are replaced by independent uniform bits. Couple each next pair of conditional draws while the histories agree. This estimate concerns the measured addresses. It permits other prime-dependent arithmetic during the algorithm and makes no indistinguishability claim about that arithmetic. A menu of fixed dominating laws can use the same proof with the largest exceptional mass, or a union bound over laws.

The native hard-prime family gives an explicit scale. For dyadic \(n\), take \(X\) to be the entire physical ball of energy \(.0338n+O(1)\), which includes the half-cap for the published uniform first-shell bound \(\mu\le.0676n+O(1)\). [Finite harmonic bound](FINITE_HARMONIC_JOIN.md) At \(z=1/56\), signed coefficient counting gives

\[
 |X|\le 56^{.0338n+O(1)}
       \left(1+2z+\frac{2z^4}{1-z^5}\right)^n
        < 2^{.247 n+O(1)}.
\]

The last comparison is the rational inequality \(56^{169}(1+2z+2z^4/(1-z^5))^{5000}<2^{1235}\). For fixed \(x\), each potential distinct partner \(y\) can share its syndrome only at a prime dividing the nonzero norm \(N(x-y)\). At most \(O(\log n)\) primes \(p\ge2^{n/4}\) divide each such norm, since \(\log|N(x-y)|\le(n/2)\log q(x-y)=O(n\log n)\). Consequently, for any fixed physical weights \(\nu\), summing over the split primes \(2^{n/4}\le p<2^{n/4+1}\) gives

\[
                \sum_p \epsilon_p\le O(\log n)|X|.
\]

This is the weighted one-sided incidence bound. There are \(2^{n/4-o(n)}\) eligible split primes by Siegel–Walfisz with modulus \(2n\), and the norm test works simultaneously for every choice of the root at each prime. Thus outside a fraction \(2^{-.001n+o(n)}\) of these primes, \(\epsilon_p\le 2^{-.002n}\). A quasipolynomial menu of fixed weight laws, quasipolynomial changes of density and quasipolynomially many adaptively reordered address measurements all retain exponentially small deviation from the uniform Walsh transcript. Prime-dependent physical preparation can escape the estimate by concentrating on a sufficiently rare part of every fixed dominating law. [Incidence argument for the native half sampler](DILUTE_ONE_SIDED_NATIVE.md)
