# What affine strides and nonlinear row measurements can certify

Alexander Kolpakov

The signed-row search bounds the number of exceptional equations by comparing a word's energy with a packing of row bases. Three questions matter for a general input. How much can exact congruence strides improve the packing? What if the row readings are nonlinear but still determine a short list of physical words? On the actual shortest shell, can a complete marked orbit of readings agree with an affordable reference word except at a few positions? The first two bounds use ordinary Euclidean geometry. The last uses the class group of the dyadic field. [Signed-row search](SIGNED_ROW_BASIS_SEARCH.md)

Let \(L\) have ordinary rank \(n\), physical inner product \(\langle\ ,\ \rangle\), squared norm \(q\), squared minimum \(\mu(L)\), and dual \(L^\#\). Write \(g=\operatorname{covol}(L)^{2/n}\). A packing assigns weights \(\lambda_A\ge0\) to sets \(A\) of \(n\) rows, with \(\sum_{A\ni e}\lambda_A\le c_e\) for the available row capacities \(c_e\). Its value is \(\nu=\sum_A\lambda_A\). All row collections below are finite.

## Exact strides on a common affine class

Let the guard be \(b+M\), where \(M\subset L\) has full rank and index \(H\). A nonzero integral row \(u_e\in L^\#\) takes values in a translate of \(d_e\mathbb Z\), where \(d_e\) is the positive generator of \(\langle u_e,M\rangle\). These strides are computable by taking gcds on a basis of \(M\). Replacing \(u_e\) by \(v_e=u_e/d_e\in M^\#\) replaces a physical quadratic lower-bound coefficient \(w_e\) by \(c_e=w_e d_e^2\). Assume \(\sum_e c_e v_e v_e^*\preceq I\), where \(v_e v_e^*x=\langle v_e,x\rangle v_e\), and pack only linearly independent row sets. After any exact choice of congruences, offsets and rows, the resulting packing satisfies
\[
 \nu\le
 \frac{n}{2\lfloor n/k\rfloor(1-H/2^k)\,\mu(L^\#)}
 \qquad(1\le k\le n,\quad 2^k>H).
 \tag{1}
\]

To prove (1), take any \(k\) rows \(v_1,\ldots,v_k\) from one packed basis. Let \(X=\sum_i\epsilon_i v_i\) with independent uniform bits, and conditionally redraw \(X'\) independently given the class of \(X\) in \(M^\#/L^\#\). The \(2^k\) subset sums are distinct. In a bucket of size \(m\) the conditional probability of equality is \(1/m\). Summing over the occupied buckets gives \(\Pr(X=X')\le H/2^k\). Otherwise \(X-X'\) is a nonzero vector of \(L^\#\). The conditional variance identity gives
\[
 (1-H/2^k)\mu(L^\#)\le {\mathbb E}\|X-X'\|^2
 =2{\mathbb E}\|X-{\mathbb E}(X\mid X\bmod L^\#)\|^2
 \le \tfrac12\sum_i\|v_i\|^2 .
\]
Partition each packed basis into \(\lfloor n/k\rfloor\) disjoint groups of \(k\) rows and discard the remainder. Sum with weights \(\lambda_A\) and take the ordinary trace of the physical lower bound, which gives \(\sum_e c_e\|v_e\|^2\le n\).

For \(H=1\), \(k=1\) gives \(\nu\le1/\mu(L^\#)\). A stronger bound at growing index also returns a physical dual word. In a whole packed basis choose \(X\) as the uniformly signed sum of a uniformly random \(t\)-element subset. There are \(N_t=2^t\binom nt\) distinct sums. The signs give \({\mathbb E}X=0\) and \({\mathbb E}\|X\|^2=(t/n)\sum_i\|v_i\|^2\). Resampling conditional on the quotient label as above gives
\[
 \nu\le \frac{2t}{(1-H/N_t)\mu(L^\#)}
 \qquad(N_t>H).                                           \tag{1a}
\]

When \(H\) is quasipolynomial in \(n\), choose the smallest \(t\ge1\) such that \(N_t\ge2H\), for sufficiently large \(n\). Then \(N_t\le4nH\), since \(N_t/N_{t-1}\le2n\), and \(t=O(1+\log H/\log n)\), since \(\binom nt\ge(n/t)^t\) and the needed \(t\) is polylogarithmic. Among the bases of an explicitly available nonzero packing, choose one minimizing \(\sum_i\|v_i\|^2\). The trace bound makes this sum at most \(n/\nu\). Enumerate the \(N_t\) sums, group by Smith coordinates in \(M^\#/L^\#\), and price every nonzero difference in each bucket. The same second-moment inequality guarantees a dual word of squared norm at most \(4t/\nu\). The search uses \(O((nH)^2)\) polynomial-bit operations after reading the packing; a single supplied row basis costs the same and gives the bound \(4t\sum_i\|v_i\|^2/n\). For self-dual \(L\) the output belongs to the primal lattice. This procedure does not assume that the dual minimum is known.

In particular, when \(\mu(L)=\mu(L^\#)\ge\alpha n\) and \(H\) is quasipolynomial, even a winning affine class satisfies \(\mu(L)/\nu=\Omega_\alpha(n^2/(1+\log H/\log n))\). The usual bound for departures from the nearest affine reading can incur a further factor of four, since each departure has absolute stride-normalized reading at least \(1/2\). These statements bound the energy-based exception estimate. A particular word can satisfy many more equalities. [Related affine projection floors](AFFINE_GUARD_FLOORS.md)

## Nonlinear measurements with bounded lists

Let \(f_e:b+M\to\mathbb Z\) be arbitrary functions. On the domain being searched suppose
\[
 q(x)\ge \sum_e c_e f_e(x)^2,
 \qquad \#\{x:(f_e(x))_{e\in A}=z\}\le K
 \tag{2}
\]
for every packed set \(A\) and integer tuple \(z\). The list bound counts physical words in this domain. A uniformly efficient procedure returning those lists would have to pay for their size. These statements need no linearity, continuity or common coordinate system for the \(f_e\).

If (2) holds on the entire affine class, then
\[
 \nu\le \big(K\operatorname{covol}(M)\big)^{2/n}
      =g(KH)^{2/n}.                                      \tag{3}
\]
For \(\nu>0\), apply Hölder with weights \(\lambda_A/\nu\) to the sum of the Gaussian majorant obtained from (2). For \(t>0\) this gives
\[
 \sum_{x\in b+M}e^{-\pi t q(x)}
 \le\prod_A
 \left(\sum_{x\in b+M}e^{-\pi t\nu\sum_{e\in A}f_e(x)^2}\right)^{\lambda_A/\nu}
 \le K\left(\sum_{j\in\mathbb Z}e^{-\pi t\nu j^2}\right)^n .
\]
Multiply by \(t^{n/2}\) and use the Gaussian Riemann-sum limit as \(t\downarrow0\).

There is a finite version on a single class containing a winner \(w\). Set \(T=(\sqrt{\mu(L)}+2\sqrt{ng})^2\) and impose (2) only through \(T\). Averaging translations of an orthonormal cube of side \(2\sqrt g\) over a fundamental domain of \(M\) gives a translate containing at least \(2^n/H\) points of \(M\). Subtract one of these points from every point in the translate and add \(w\). This puts the same number of distinct words in the winning class through \(T\). For any such word, a random packed basis drawn with probability \(\lambda_A/\nu\) has expected squared reading norm at most \(T/\nu\). By Markov's inequality and (2),
\[
 \frac{2^n}{H}\le
 2K\,\#\{z\in\mathbb Z^n:\|z\|_2^2\le 2T/\nu\}.          \tag{4}
\]
For \(\ell=\lfloor n/10\rfloor\), the integer ball of squared radius \(n/10\) has at most \(2^\ell\binom{n+\ell}{\ell}<2^{0.59n}\) points, by \(\|z\|_1\le\|z\|_2^2\) and stars and bars. If \(\log(KH)=o(n)\), (4) gives \(T/\nu>n/20\) for all sufficiently large \(n\). When \(\mu(L)\ge\alpha n g\), we have \(T/\mu(L)\le(1+2/\sqrt\alpha)^2\), so \(\mu(L)/\nu=\Omega_\alpha(n)\). This bound applies when the measurement and list guarantees extend through that fixed multiple of the first grade. It leaves a test specialized to the first grade open.

## The exact first grade for a complete orbit of linear rows

Put \(R=\mathbb Z[\zeta_{2n}]\), \(n\) dyadic, \(Jx=\zeta_{2n}x\). Take the coefficient metric on a fractional ideal \(I\) with \(I\bar I=R\). Its ordinary dual is \(I\). Fix \(C>0\) and \(0<\varepsilon<\min(1,1/(4C))\). Outside a fraction at most
\[
 \exp\!\big(-(1/4-C\varepsilon)n\log n+O_C(n)\big)
\]
of the unitary classes \(\operatorname{im}(1-\mathrm{conj})\), **every** pair of nonzero words \(v,y\in I\) with \(q(v),q(y)\le n^C\) has more than \(\varepsilon n\) nonzero pairings among \(\langle J^j v,y\rangle\), \(0\le j<n\). The claim holds simultaneously for all such unitary representatives of a retained class.

Indeed these pairings are the power-basis coefficients of \(a=v\bar y\in R\), up to signs and permutation. Each coefficient has absolute value at most \(n^C\) by Cauchy–Schwarz. At support at most \(\varepsilon n\) there are at most \(2^n(2\lfloor n^C\rfloor+1)^{\varepsilon n}\) choices of \(a\). We have \(|N(a)|\le(n^{C+1})^n\). Every odd prime ideal has norm at least \(2n+1\), and there is one dyadic prime. Hence \((a)\) has \(\exp(O_C(n))\) integral ideal divisors. One such divisor is \((v)I^{-1}\), since \((\bar y)I\) is integral. It gives the inverse class of \(I\). Divide the count by \(h^-\ge n^{n/4}\exp(-O(n))\). The same classes may be intersected with the proportion \(1-\exp(-\Omega(n))\) having linear canonical minimum. [Class number, divisors and canonical metrics](../../IDEAL_CLASS_MINIMUM.md)

In particular, let \(w\) be any actual shortest word, \(y\ne0\) any polynomial-energy dual row, and \(z\ne w\) a polynomial-energy physical reference in \(I\). Applying the theorem to \(v=w-z\) shows that \(\Omega(n)\) readings in the complete orbit differ from their predicted values at \(z\). The constant depends on the energy exponents. The same holds for a rational reference when some integer \(1\le m\le n^{O(1)}\) satisfies \(mz\in I\), by taking \(v=m(w-z)\). All these choices may use the entire public Gram and marking. A bank of unrelated rows, a predictor lifted with a large denominator, or a nonlinear arithmetic rejection of a candidate from the first grade calls for a different argument. In particular none of these estimates gives a lower bound for unrestricted exact SVP.
