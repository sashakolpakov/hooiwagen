# Competing with the best unknown Walsh state on the legal grade

Let the physical source be an exact grade of signed words, with a magnitude DAG and a sign cube on each legal magnitude \(a\), as in [the integrated-mask construction](PHYSICAL_WALSH_INTEGRATED_MASKS.md). Write \(M_a\) for the number of distinct legal signs on this cube, \(N=\sum_a M_a\) for the physical word count, and \(d\) for the padded sign-address dimension. Assume \(N>0\). Fix the linear magnitude feature row \(v(a)\), including the constant in its span, and let \(r\) be its attained rank. Its products and additive-prime or small-modulus twists must be priced on the actual path source.

Use a discrepancy \(D(y)\) that vanishes on native words and lies in \([1/2,1]\) on foreign words. For the original prime, center its row coefficients, write \(S(y)\) for the integer reading, and include all possible multiples \(jp\), \(|j|\le H\), with \(H\) obtained from the coefficient energy bound. Use \(D\) equal to the fraction of a written list of small primes on which \(S\) differs from every one of these multiples. On a foreign word the nonzero integer \(\prod_{j=-H}^H (S-jp)\) has at most its bit length in distinct prime factors. A list of twice that many distinct small primes gives the claimed bounds. Each term needs one small counter. [Discrepancy filters and conditional counts](CYCLIC_CHARACTER_FILTER_STATE.md)

For a padded address \(u\in\mathbb F_2^d\) define

\[
   T(a,u)=\sum_{\lambda\in S} c_\lambda(a)(-1)^{\lambda\cdot u},
   \qquad c_\lambda(a)=v(a)\theta_\lambda,
   \qquad R(a,u)=1-D(y(a,u)) T(a,u).
\]

Average over independent uniform padding signs when assigning squared weight to each actual physical word. This gives every native word weight exactly one. It has a direct transfer even for sign indices numbered by the order of occupied sites. A parity on an unused bit averages to zero. One can count the used positions in the parity support to perform this test, or use the suffix length when all active sign positions come first. Thus averages of products of two candidate Walsh terms are charged by ordinary parity and a counter of size \(O(d+1)\). The physical prefix concerns the actual word.

Let \(E^*_K\) be the minimum total foreign squared weight among all such \(R\) using at most \(K\ge1\) unknown frequencies. A minimum exists since there are finitely many supports and the corresponding objectives are linear least squares. In particular \(E^*_K\le N\). There is an input algorithm that, with probability at least \(1/2\), outputs a verified native word in the grade or constructs a physical state with foreign squared weight

\[
                             E_{\rm out}\le C E^*_K+C'
\]

for absolute constants \(C,C'\). The trial support has \(O(r^2 K^2)\) candidate frequencies for the scalar case here, with repetitions merged. The number of point queries and transfers is polynomial in \(r,K,d\), the feature-transfer cost, and input bit lengths. Every returned state has an independently testable leakage bound. Hence the algorithm discovers a useful state whenever this best unknown correction has quasipolynomial leakage. There is no assertion that the optimum is small on every input.

One can eliminate padding altogether by splitting the grade according to the number \(t\) of occupied sites and using the ordered \(t\) actual signs in that branch. There are at most \(n+1\) disjoint cases. Each can use unrelated unknown frequencies and magnitude coefficient features. Repeat each randomized fit \(O(\log((n+1)/\epsilon))\) times and retain its smallest independently measured discrepancy-weighted mass. This costs at most a further factor two in the leakage guarantee. With probability at least \(1-\epsilon\), the summed physical leakage is at most \(2C\sum_t E^*_{K,t}+2C'(n+1)\), or some legal query returned a native witness. The branch counts and all counters use the original grade graph. This variant compares against ordinary physical sign functions with no dummy-address choices.

### Magnitudes sampled according to their leverage

Choose independent feature columns and define the real positive-definite matrix and leverage

\[
        w_a=M_a/N,\qquad G=\sum_a w_a v(a)^T v(a),\qquad
        l_a=v(a)G^{-1}v(a)^T .
\]

Here \(\sum w_a l_a=r\), and \(l_a\ge1\) by the constant feature and Cauchy–Schwarz. Sample \(L=\lceil64r^2\rceil\) independent actual magnitudes with probabilities \(w_a l_a/r\) using prefix Gram sums on the magnitude DAG. The factor \(M_a\) is the product of the local sign multiplicities. For analysis set \(z_a=G^{-1/2}v(a)^T/\sqrt{l_a}\). Its sampled outer product has mean \(I/r\) and norm one. Therefore

\[
 \mathbb E\left\|\frac rL\sum_h z_{a_h}z_{a_h}^T-I\right\|_F^2
       =(r^2-r)/L .
\]

With failure probability at most \(1/16\), the sampled Gram dominates \(I/2\). This event can also be checked by a rational semidefinite comparison in the original coordinates. On the event, every scalar feature \(c(a)=v(a)\theta\) satisfies

\[
        \sum_a w_a |c(a)|^2\le \frac{2r}{L}
                             \sum_h\frac{|c(a_h)|^2}{l_{a_h}}.       \tag{1}
\]

Choose an optimal hidden correction \(T_*\) with support \(S\). On foreign sign addresses set \(F=1/D\), and on native addresses set \(F=T_*\). No native fill is required by the algorithm. With \(e_a(u)=F(a,u)-T_*(a,u)\) put \(\eta_a^2=\mathbb E_u|e_a(u)|^2\). Then \(\Delta=N\sum w_a\eta_a^2\le4 E^*_K\). The definition of the sampling probabilities gives

\[
       \mathbb E\frac rL\sum_h\frac{\eta_{a_h}^2}{l_{a_h}}=\Delta/N .
\]

Thus the sampled quantity is at most \(16\Delta/N\), except with probability \(1/16\), including the case \(\Delta=0\). In particular no magnitude-by-magnitude bound on the errors is required.

### Recovering sign coefficients with square-summable errors

Use a random linear Walsh hash with \(8K^2\) to \(16K^2\) buckets. The full sign transform can be used directly when its size is smaller. With failure probability at most \(1/16\), all frequencies in \(S\) occupy distinct buckets. Keep the hash fixed, and at each sampled magnitude use \(T_0=O(\log(2LdK))\) independent uniform shifts. For each shift evaluate the quotient on the hash plane and its \(d\) unit translates. A native query gives a verified word immediately. Otherwise compute \(1/D\), which is at most two. The alias formula then applies to the arbitrary unobserved completion \(F\). [Shifted Walsh hashing](PHYSICAL_WALSH_INTEGRATED_MASKS.md)

Fix a bucket \(b\) of an isolated true frequency \(\lambda\), and set

\[
   s_{h,b}^2=\sum_{\nu:M\nu=b}|\widehat{e_{a_h}}(\nu)|^2 .
\]

For each of the shifts \(v=0,e_i\), the error contribution to its bucket has mean squared modulus \(s_{h,b}^2\) over the random plane translation. This is Walsh orthogonality on the translation variable, even when \(e\) has coefficients inside \(S\). The two errors have modulus at most \(4s_{h,b}\) simultaneously with probability at least \(7/8\). Numerical errors in each combined bucket may be bounded by \(\gamma\), where take \(\gamma\le1/\sqrt{rKN}\). Independent repetitions and the elementary binomial tail bound give, with failure probability at most \(1/16\), a strict majority of such good pairs for each of the \(LKd\) tests. This probability is computed on the fixed hypothetical completion. If a queried native address was encountered the witness branch already succeeded.

For each bucket take the majority, separately for every bit \(i\), of the signs of \(\operatorname{Re}(c(e_i)\overline{c(0)})\) over the repetitions, breaking ties arbitrarily. If \(|c_\lambda(a_h)|>4(4s_{h,b}+\gamma)\), these bits identify \(\lambda\). Add the decoded frequency to the candidate set at each bucket of each anchor. For the set \(U\) of true frequencies omitted everywhere, distinctness of their buckets gives, simultaneously on each sampled magnitude,

\[
            \sum_{\lambda\in U}|c_\lambda(a_h)|^2
                \le 512\eta_{a_h}^2+32K\gamma^2 .
\]

Using (1) and the sampled error bound proves

\[
   \sum_{\lambda\in U}\sum_a w_a |c_\lambda(a)|^2
       \le 16384\Delta/N+64rK\gamma^2 .                         \tag{2}
\]

On each sign cube Parseval identifies the left side with the weighted mean squared error in dropping these true terms. The retained comparison polynomial therefore differs from \(F\) in physical root-mean-square by at most \(\sqrt\Delta+\sqrt{16384\Delta+64rKN\gamma^2}\), measured without dividing by the number of physical records. Since \(D\le1\) and \(1-D F=0\) on all foreign words, this proves the desired scale for its foreign weight.

### Pricing and verifying the learned state

To control finite precision without a coefficient-height assumption, the same good shifts give \(|c_\lambda(a_h)|\le 2+\gamma+4s_{h,b}\) by the shift-zero bucket, since no observed quotient exceeds two. Using (1), \(l_a\ge1\), and \(\Delta/N\le4\), the sum of \(\mathbb E_w |c_\lambda(a)|^2\) over all true frequencies is bounded by \(36rK+4096\) for \(\gamma\le1\). Indeed before applying (1) their squared sum at each anchor is at most \(18K+32\eta_{a_h}^2\). Consequently a ridge penalty on \(\sum_\lambda\theta_\lambda^\dagger G\theta_\lambda\) with multiplier \((1+36rK+4096)^{-1}\) costs the comparison at most one.

Minimize the total actual physical squared mass of \(1-D T\) plus this ridge on all acquired frequencies. Every fitted state leaves exactly unit weight on all native words. The normal equations require at most two simultaneous small counters for \(D^2\) and local parity factors. The regularizer gives an explicit eigenvalue lower bound using the full-rank rational Gram \(G\). All bit lengths, including those of \(G\) and the transfer entries, are charged. An additive-one approximate optimum gives the asserted oracle inequality via (2). On every trial a further measured sum \(\sum D |R|^2\) gives an upper bound on foreign weight after multiplying by two. Its price is at most three simultaneous small counters. Randomized hashing is used to acquire candidate rows. Native verification, unit weight on native words, and this final measured bound hold even on a bad hash.

### Integrating an auxiliary child or selecting an unknown combination

With one point-queryable integrated response \(H\) of modulus at most one and native value one, use \(F=(1-H)/D\) on foreign signs. In (2) replace \(\Delta\) by the actual squared modeling loss for this \(F\) and set the fill equal to the comparison at native words. If \(E\) is the total squared foreign mass of \(H\), the output foreign square root is bounded by \(\sqrt E+O(\sqrt\Delta+1)\), up to the ridge and numerical constants. One can take the trivial comparison \(T=0\) if needed to bound the best \(\Delta/N\) by an absolute constant. No marginal spectral sparsity premise on the auxiliary-child records is used.

An unknown combination of \(s\) integrated responses with \(\sum\alpha_j=1\) and \(\|\alpha\|_1\le A\) is handled by the Hermitian hyperplane enumeration in the [point-query construction](PHYSICAL_WALSH_INTEGRATED_MASKS.md). Include tests for every repetition and report all componentwise-majority strings over the regions. An identically zero individual test may be assigned either fixed sign. A material coefficient has a strict correct majority, so perturbing the control away from the finitely many other walls preserves that majority. The number of possible bit strings per bucket is \((1+dT_0)^{O(s^2)}\). With precision \(\gamma/A\) on the individual queries, (2) still holds for that fixed combination. The bounded quotient becomes \(4A\) and the ridge is scaled accordingly. If an unknown cylinder of acquired parities has the controlled physical leakage, enumerate it as in the grade-local construction; the spectral modeling loss in (2) is charged over the grade used to obtain the supports. A uniform upper bound on the optimum for dense native inputs is open.
