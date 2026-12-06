# Exponentially small mass for a one-sided native half sampler

Let \(n\) be dyadic and consider primes \(p\equiv1\pmod{2n}\) in \([2^{n/4},2^{n/4+1})\). For any \(\omega\) of order \(2n\) modulo \(p\), write \(\sigma(f)=f(\omega)\bmod p\) and let \(\mu\) be the least squared length of a nonzero \(f\in\ker\sigma\). The following bounds grant a free ideal decoder for the opposite half of a sampled word. They concern the mass that reaches the decoder at a useful key. A failed empirical test still supplies no emptiness certificate.

## Both half-words in the full coordinate space

Put \(\mathcal H_h=\{x\in\mathbb Z^n:q(x)\le h\}\) and \(V_h=|\mathcal H_h|\). A sampled \(u\in\mathcal H_h\) is useful if there exists any \(v\in\mathcal H_h\setminus\{u\}\) with the same syndrome. This test even permits a difference of energy greater than the desired first shell. At fixed \(h\), define \(C_{p,h}\) to be the number of ordered pairs \(u\ne v\) in \(\mathcal H_h^2\) for which \(p\) divides the nonzero cyclotomic field norm of \(u-v\). It bounds the number of useful first words for every \(\omega\). No selection of \(\omega\) affects this bound.

For a nonzero physical word \(f\), Parseval over the complex conjugates and the arithmetic–geometric mean give \(|N(f)|\le q(f)^{n/2}\). Therefore a fixed pair in \(\mathcal H_h\) contributes to at most \(2\log_2(4h)\) primes in the interval, using \(q(u-v)\le4h\). If \(\mathcal P_n\) is the set of primes in the interval and progression, this gives the finite incidence estimate
\[
 \sum_{p\in\mathcal P_n} C_{p,h}\le2\log_2(4h) V_h^2 .
\]
For every fixed \(\epsilon>0\), Markov's inequality removes at most a fraction \(2^{-\epsilon n}\) of primes for each named \(h\). Union over the polynomial range of \(h\)'s. The remaining primes obey, simultaneously for all those \(h\) and all primitive roots,
\[
 \frac{C_{p,h}}{V_h}\le
 \frac{2^{\epsilon n}\,2\log_2(4h)\,V_h}{|\mathcal P_n|}.
\]
Here \(h=0\) is empty of useful pairs. The Siegel–Walfisz theorem gives \(|\mathcal P_n|=2^{n/4-o(n)}\), since the modulus \(2n\) is logarithmic in the interval endpoints. [Prime count in the native progression](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum) · [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

Asymptotically \(\mu\le .067310n\) by the signed Johnson bound. For \(h\le\lceil .067310n/2\rceil\), exponential weighting by \(z^{q(x)}\) with \(z=1/57\) gives \(V_h\le 2^{(.2460593+o(1))n}\). Thus the uniform one-sided mass at the balanced half-cap is at most
\[
 2^{(-.0039407+\epsilon+o(1))n}.
\]
The bound covers every integer allocation, including overlapping supports and cancellation, because the incidence estimate included all unequal pairs in the full half-ball. The native sign conventions, orientation and choice of a cost-minimizing opposite decoder cannot enlarge this mass. [Energy cap](SIGNED_JOHNSON_JOIN.md) · [Half-ball entropy calculation](BALANCED_SPLIT_SHELL_COUNT.md#quotient-fibers-and-entropy)

A sampling law bounded pointwise by \(K/V_h\) has useful-word mass at most \(K C_{p,h}/V_h\). This includes an exponential tilt with log-weight range \(o(n)\), or uniform sampling on a conditioned set of size at least \(V_h2^{-o(n)}\). The estimate holds conditional on prior history whenever the new law has the stated bound. Thus quasipolynomially many such proposals, even from adaptive arms with exact opposite decoders, have exponentially small total success. A procedure that concentrates more sharply at input-selected keys is outside this estimate.

The same bound also tests overshoot decoding without requiring a pair to meet the original balance. For first cap \(h\) and decoder cap \(E\), count all distinct native pairs across \(\mathcal H_h\times\mathcal H_E\). Each fixed pair now contributes to \(O(\log n)\) primes when \(h,E=O(n)\), since \(q(u-v)\le 2(h+E)\). After union over all named cap pairs, the useful-word mass under the \(K/V_h\) bound is at most \(K V_E 2^{-n/4+\epsilon n+o(n)}\). In particular \(E=h+o(n)\) at the original balanced cap preserves the same exponential upper bound. A polylogarithmic-radius overshoot probe therefore helps only when the anchor is selected by a sufficiently concentrated source, even if any nonzero native difference from its complete list is accepted.

## Sharper bound for separated fixed-grade halves

Let \(W_e=\{f:q(f)=e\}\). For each \(p,e\), let \(D_{p,e}\) count words in \(W_e\) with norm divisible by \(p\). For \(e>0\) the same norm argument gives \(\sum_p D_{p,e}\le 2\log_2(\max(e,2))|W_e|\). Another Markov bound and union over \(e\le .067310n\) therefore gives
\[
 D_{p,e}\le 2^{\epsilon n+o(n)}|W_e|\,2^{-n/4}
\]
outside a fraction \(O(n2^{-\epsilon n})\) of primes. This controls every primitive root and every input-selected coordinate split with no union over splits.

For a fixed split into disjoint coordinate sets, each useful sampled child at a prescribed grade injects into a native full word of the combined grade by choosing one verified partner. The same assertion holds for separately constrained carry arms and pivot pins where the sampled record is uniquely determined by the full word within the arm. Thus the number of useful child words is at most \(D_{p,e}\). For a child of \(m\) sites at grade \(k\le m\), an unrestricted signed child contains at least \(2^k\binom{m}{k}\) words. A nonnegative child contains at least \(\binom{m}{k}\). These give directly measured denominators for shapes with unbalanced sizes or grades. A restricted chart uses its own denominator.

For example let \(m=n/2\) and \(k=e/2+O(1)\), so both coordinate halves are light and balanced in grade. Define \(F(t)=H_2(t)+t\) with \(t=e/n\). The ternary denominator is at least \(2^{nF(t)/2-O(\log n)}\) by the binomial entropy bound. To bound \(|W_e|\), take \(z=t/[2(1-t)]\) in the full signed theta sum. The ternary terms give \(z^{-e}(1+2z)^n=2^{nF(t)}\), and the nonternary terms increase the log per site by at most \(10^{-5}\) for \(0<t\le .067310\). Indeed \(z\le .037\) and the added theta terms are at most \(2z^4/(1-z^5)\). Since \(F\) increases on this range and \(F(.067310)<.42312\), the one-sided mass is at most
\[
 2^{(-.03843+\epsilon+o(1))n}.
\]
This uses the mass upper bound at a fixed arm. Sampling the arm from an input-dependent distribution has the same estimate when each member meets the displayed balance and denominator conditions.

## Limits of deleting rejected exact keys

At \(h\le\lceil\mu/2\rceil\), distinct words of one exact syndrome have squared distance at least \(\mu\). Their integer inner product is at most \(h-\mu/2\le1/2\), hence nonpositive. The Gram matrix of normalized nonzero words has trace \(s\), squared Frobenius norm at most \(2s\) and rank at most \(n\). There are at most \(2n\) nonzero words per key, plus a possible zero word. Therefore \(Q\) certified rejected exact keys delete at most \((2n+1)Q\) words, or another factor of \(2n\) if retaining all their signed rotations. On an exponential half domain, quasipolynomially many such deletions leave the uniform law nearly unchanged. This conclusion covers exact-key feedback alone. Geometric certificates may discard neighborhoods of keys using a larger named fiber, and compact nonlinear features can define a different prior. [Overshoot transport and cuts](PHYSICAL_OVERSHOOT_CUTS.md) · [Quadratic child weights](QUADRATIC_KEY_TILTS.md)

A supply of exact fiber probes still needs substantial dependence on the prime, even when the probes are coherent. [Anchor information bound](NATIVE_ANCHOR_INFORMATION.md) · [Coherent query bound](COHERENT_ANCHOR_PROBE_BOUND.md)
