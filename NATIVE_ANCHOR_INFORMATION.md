# Prime information needed by an overshoot proposal

Let \(n\) be dyadic and let \(P\) be a uniform prime from
\[
 \mathcal P_n=\{p\text{ prime}:2^{n/4}\le p<2^{n/4+1},\
                                  p\equiv1\bmod 2n\}.
\]
For each \(p\), use any primitive \(2n\)-th root \(\omega_p\) and the associated syndrome \(\sigma_p(u)=u(\omega_p)\). The choice of root may depend on the input. Put \(V_E=\#\{y\in\mathbf Z^n:q(y)\le E\}\), where \(q\) is the squared coefficient norm. A physical anchor \(u\) is useful for overshoot cap \(E\) if a complete named fiber through \(E\) has an entry \(y\ne u\) at its key. This condition also counts differences whose energy exceeds the first minimum. It gives a necessary event for the geometric recovery in [overshoot transport](PHYSICAL_OVERSHOOT_CUTS.md).

## Any fixed anchor has few useful primes

Suppose \(\max_i|u_i|\le 2^H\), with no bound on \(q(u)\) besides this coefficient height. Every \(y\ne u\) through cap \(E\) produces a nonzero element of \(\mathbf Z[X]/(X^n+1)\). Its absolute field norm is bounded by
\[
  |N(u-y)|\le q(u-y)^{n/2}
       \le \bigl(2(n2^{2H}+E)\bigr)^{n/2}.
\]
The first inequality is AM–GM over the conjugates, whose average squared magnitude is the coefficient norm by Fourier orthogonality. The norm is nonzero because \(X^n+1\) is irreducible and the physical coefficient length is \(n\). If the two words have the same syndrome at any primitive root modulo \(p\), then \(p\) divides the norm. Each \(y\) can therefore make \(u\) useful at at most
\[
           D_H(E)=\left\lfloor
                  2\log_2\bigl(2(n2^{2H}+E)\bigr)\right\rfloor
\]
primes of the band. Consequently the uniform-prime success of every individual anchor of the stated height is at most
\[
      \delta_H(E)=\min\left(1,{D_H(E)V_E\over|\mathcal P_n|}\right).
\]
This counts all primitive-root choices and includes cases where the only ordinary output of the named oracle would be the anchor itself. Increasing the cap only enlarges the event, so a prime-dependent cap bounded by \(E\) is covered as well.

At \(E\le .033655n+o(n)\), the elementary theta bound at \(z=1/57\) gives \(V_E\le2^{(.2460593+o(1))n}\). The split-prime count is \(2^{n/4-o(n)}\). Thus for \(H=\operatorname{poly}(n)\),
\[
                  \delta_H(E)\le2^{(-.0039407+o(1))n}.
\]
The same exponent holds for \(D_H(E)=2^{o(n)}\). These caps include a balanced half of the native first shell and its polylogarithmic-squared-radius overshoot. [Native cap and volume](DILUTE_ONE_SIDED_NATIVE.md) · [Split-prime estimate](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Concentration inside a universal menu does not suffice

Conditioning on a single anchor proves the same average-prime bound for **any** prime-independent law of \(U\) with the stated height, regardless of its concentration. More generally give an algorithm a universal menu of \(M\) such laws. The algorithm may look at the entire prime and root before selecting its law. Write \(r_j(p)\) for the useful-anchor probability under law \(j\). Then
\[
         \mathbb E_P \Pr[\text{useful}\mid P]
       \ \le\ \mathbb E_P\max_j r_j(P)
       \ \le\ \sum_j\mathbb E_P r_j(P)
       \ \le\ M\delta_H(E).
\]
A random universal menu independent of the prime has the same bound after conditioning on its draw. This allows learned mixing probabilities, nonuniform Gibbs laws, singular measures concentrated on a few points, and a selector using the whole native input. The laws themselves must be chosen independently of that input. In particular even an arbitrarily strong tilt within a fixed menu of \(2^{o(n)}\) laws has exponentially small average success at these caps. Markov's inequality gives exponential rarity on all but an exponentially small fraction of the primes.

The same classical argument allows adaptive named probes if access to the prime is restricted to a menu index and the replies. Before the first useful reply, a complete named fiber equals \(\{u\}\) for \(q(u)\le E'\) and is empty for \(q(u)>E'\), where \(E'\le E\) is the queried cap. This answer follows from the queried anchor and cap alone. For each fixed index and random tape, generate the at most \(T\) anchors on this trivial-answer transcript, independently of \(P\). The event of a first useful reply is contained in the union of that list's useful-anchor events. Averaging and summing over the indices bounds success by \(MT\delta_H(E)\). This statement concerns transcript-limited proposals. Exact arithmetic on the full prime in the proposal phase falls outside this restriction.

## Universal references for continuous weight families

The finite-menu hypothesis can be replaced by pointwise domination by one prime-independent law. Two examples are relevant to the weighted child proposals.

* Fix a prime-independent finite anchor domain, positive base masses \(w_u\), and written features \(\phi(u)\). A learned quadratic weight may depend arbitrarily on the full prime through its positive semidefinite matrix \(M\). Its normalized law is
  \[
   \nu_M(u)=\frac{w_u\phi(u)^*M\phi(u)}{\operatorname{Tr}(MG)},
   \qquad G=\sum_u w_u\phi(u)\phi(u)^* .
  \]
  Put \(\ell_u=w_u\phi(u)^*G^+\phi(u)\) and \(d=\operatorname{rank}G\). On the range of \(G\), whitening gives \(w_u\phi(u)^*M\phi(u)\le\ell_u\operatorname{Tr}(MG)\), since a positive semidefinite matrix has operator norm at most its trace. Also \(\sum_u\ell_u=d\). Thus every quadratic law is pointwise dominated by \(d\) times the single fixed reference \(\ell_u/d\). This also covers features of the form \(A(p)\phi(u)\), because varying the written linear coefficients only changes the matrix of the same quadratic form. Arbitrary nonlinear input dependence of the feature dictionary or exponentially small conditioned support may evade the bound. [Quadratic child weights](QUADRATIC_KEY_TILTS.md) · [Leverage under direct native hit tests](DIVISOR_AGREEMENT_SEARCH.md)

* Fix a prime-independent order \(u_1,\ldots,u_m\) of an anchor domain. For any learned nonincreasing nonnegative weight law in this order, its \(j\)-th probability is at most \(1/j\), since the first \(j\) probabilities are each at least that value. Thus the law is dominated by \(H_m=\sum_{j=1}^m1/j\) times the single reference with mass \(1/(jH_m)\). Reversing the order covers the opposite monotone direction. A prime-independent menu of at most \(M\) physical orders gives a factor at most \(2M(1+\log m)\). This holds at arbitrary weight ratios and arbitrary dependence of the learned weights on the native input within each fixed order. At polynomial coefficient bit height \(\log m\) is polynomial in \(n\). An order formed from the actual modular keys can depend on the prime. [Monotone weights](MONOTONE_SHARED_KEY_TILTS.md)

In both cases, apply the fixed-anchor incidence bound to the dominating law. Quasipolynomial rank, or quasipolynomially many fixed orders, leaves exponentially small overshoot success at the balanced hard-prime cap. This is a bound on the specified physical proposal families even if their optimization and state preparation are given for free.

## An information form

For any prime-dependent joint law of \((P,U)\) with the height bound, let \(s\) be its useful-anchor probability and \(\Delta=I_\infty(P;U)\) the logarithm to base two of its maximum density relative to its product marginals. The product law gives the event probability at most \(\delta_H(E)\), so
\[
                          s\le 2^\Delta\delta_H(E).
\]
For ordinary mutual information, applying the binary relative entropy bound to the event and its complement gives
\[
             I(P;U)\ \ge\
                    s\log_2(1/\delta_H(E))-h_2(s).
\]
Thus constant success requires linearly many bits of prime information in the anchor law, and inverse-quasipolynomial success already requires a linear maximum-density exponent. Ordinary mutual information gives the weaker averaged requirement shown above for rare successes. These bounds isolate an arithmetic requirement on choosing the proposal. They give no obstruction to a dense, genuinely prime-dependent proposal or to a preserving cut proved by other means.

The same incidence estimate bounds algorithms with coherent access to complete enlarged fibers and a limited input advice state. [Coherent probe bound](COHERENT_ANCHOR_PROBE_BOUND.md)
