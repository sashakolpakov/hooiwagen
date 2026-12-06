# A tensor state from a sweep of the original prime character

Let \(x\in\mathbb Z^n\), \(q(x)=\sum_i x_i^2\), and fix an integer shell \(q(x)=e\), with \(1\le e\le B\). Let \(p\) be an odd prime and let \(\omega\) have order \(2n\bmod p\). A word is native when \(x(\omega)=0\bmod p\). The results here apply to the coefficient metric. They also apply to arbitrary nonzero modular coefficient rows with distinct entries after scaling, with the same proof. All computations below use rational arithmetic.

## An exact zero on each native word

Choose \(t\ne0\bmod p\) from the input. Order the sites by decreasing \(w_i=[t\omega^i]_p\), using representatives in \([0,p)\), and put \(a(x)=\sum_i w_i x_i\). Start at the integer height zero and visit the cumulative digit sums in this order. At a digit \(b\), take \(|b|\) unit steps with its sign. Write \(H_0=0,H_1,\ldots,H_m\) for the visited heights, including repetitions. Here \(m=\|x\|_1\le q(x)\le B\). Define
\[
                 A(x)=\prod_{\nu=0}^{m}(a(x)-pH_\nu).
\]
Then **\(A(x)=0\) if and only if \(x\) is native**. In fact, the threshold sum \(S(s)=\sum_{w_i/p>s}x_i\) has integral \(a(x)/p\) over \(0\le s\le1\). This average lies between two heights of the walk. Every integer in that interval is visited. Conversely any zero factor makes \(a(x)\) a multiple of \(p\), which is precisely the original congruence. The proof includes arbitrary signed integer digits.

The same walk can carry a separate observation at every step. At the initial height or an edge of the digit graph, give each visited unit step a written affine shift \(c_\nu(\theta)\) in \(d\) common parameters. It may depend on the site, digit, local step number, current height, and already tracked finite state. Put
\[
                 D_\theta(x)=\prod_{\nu=0}^{m}
                         (a(x)-pH_\nu+c_\nu(\theta)).
\]
Thus two paths with the same raw score can have different probe responses. A constant shift \(p(2B+1)\) makes every denominator positive, since \(|a(x)|<pB\) and \(|H_\nu|\le B\). Other shifts will be useful only if they distinguish more paths.

## The contraction

For an integer \(k\ge1\) form the vector \(v(x)\) of all coefficients in \(\theta\) of
\[
               \bigl(A(x)^hD_\theta(x)^{k-h}\bigr)_{0\le h\le k}.
\]
Put \(K=k(B+1)\). For fixed \(d\), both a basis of actual word responses and the exact Gram matrix \(\sum_x v(x)v(x)^\mathsf T\) take polynomial time in \(n,B,k,\log p\) and the written probe size. With varying \(d\) a bound is \((n+B+k+d+2)^{O(d+1)}\) times a polynomial in the input bit lengths and any additional written graph size. The same bound holds for physical digit pins. A graph supplied for this calculation must accept the chosen ordering. The ordinary coefficient shell has such a graph unconditionally.

To see the cost, hold a formal variable \(Z\) in place of the final raw reading. After a prefix \(\pi\), let \(a_\pi\) be its partial raw sum and let \(P_{\pi,h}(Z,\theta)\) be the partial product of the unshifted factors to power \(h\) and shifted factors to power \(k-h\). At each vertex keep a vector with entries
\[
               a_\pi^j[Z^b\theta^\alpha]P_{\pi,h},
               \qquad 0\le j,b\le K,\quad |\alpha|\le K .
\]
Keep the initial factor even on the empty prefix. A digit updates \(a_\pi\) by a known translation and multiplies \(P_{\pi,h}\) by a known polynomial. These are linear updates on the displayed entries by the binomial formula and coefficient convolution. The vertex records energy and current height, so all the new factors are known there. The degree caps hold on every prefix with energy through \(B\). At the terminal vertex, summing the entries with \(j=b\) evaluates at the path's own \(a(x)\). This diagonal contraction retains the correlation between the denominator, all threshold heights, and the prime reading.

Linear updates propagate actual path representatives by retaining independent rows. They also propagate Gram matrices by \(G\mapsto LGL^\mathsf T\) per outgoing map \(L\), adding contributions at a merge. Pinning a digit removes other edges at its position. The graph has one path per word and polynomially many energy and height states. Integers in an expanded entry have polynomial bit length in \(K,n,\log p\) and the input coefficient bit lengths, by the product formula. Rational shifts can be cleared with a common denominator of polynomial bit length. Gram sums add at most the logarithm of the number of words to the bit bounds. Exact rational linear algebra consequently has the claimed cost.

## Preparing a state before choosing any target

Take \(G=\sum_x v(x)v(x)^\mathsf T\) on the chosen shell and \(R=\operatorname{rank} G>0\). Define
\[
         w(x)=R^{-1}v(x)^\mathsf T G^+v(x).
\]
Here \(G^+\) is the Moore–Penrose inverse. The weights are nonnegative and sum to one. For a prefix \(\pi\), its mass is \(\operatorname{tr}(G^+G_\pi)/R\), where \(G_\pi\) uses the same transfer with those digits pinned. Prefix probabilities therefore prepare \(\sum_x\sqrt{w(x)}\,|x\rangle\). A circuit can compute a required pinned contraction reversibly on the current prefix in superposition. This uses polynomial overhead per level and precision logarithmic in the desired inverse state error, in addition to the bit cost above. The zero-rank case is detected before preparation. A positive constant-shift denominator avoids it on any occupied shell. [Grover and Rudolph, preparation from computable conditional masses](https://arxiv.org/abs/quant-ph/0208112)

For any subset \(H\) of the shell write \(G_H=\sum_{x\in H}v(x)v(x)^\mathsf T\). The prepared mass satisfies
\[
   \Pr(H)=\frac1R\operatorname{tr}(G^{+1/2}G_HG^{+1/2})
   \ \ge\ \frac1R\sup_{c:\,c^\mathsf T G c>0}
             \frac{\sum_{x\in H}|c^\mathsf T v(x)|^2}
                  {\sum_x |c^\mathsf T v(x)|^2}.
\]
This follows from trace dominating the top eigenvalue on the image of \(G\). Only the full-shell and pinned full-shell Grams enter preparation. In particular, any unknown linear probe with large relative native mass is exploited by this same circuit.

There is also an exact readout. Suppose at a common specialization of the probe, a native word has \(D_\theta\ne0\) and the nonzero pairs \((A,D_\theta)\) of all foreign words occupy at most \(k\) projective directions. Multiply one linear factor vanishing on each foreign direction. Each factor is nonzero at \([0:1]\), since \(A\ne0\) on a foreign word. Pad to degree \(k\) with the second coordinate. This homogeneous polynomial gives a linear functional on \(v(x)\) which vanishes on every foreign word and is nonzero on that native word. One actual path in the retained response basis is therefore native. Testing all its representatives against the original prime recovers a word without finding the parameters or the functional. On a nonempty first native shell this also gives \(\Pr(\text{minimum})\ge1/R\). Excluding lower shells in a full optimizer requires its own proof or a readout guarantee on every occupied shell through the claimed cap.

## A computable bound for the remaining search

There is a certificate that an input-chosen probe is good enough, measurable before learning the minimum. Fit \(c\) by exact rational least squares on the *full* shell and compute
\[
      r(x)=1-A(x)c^\mathsf T v(x),\qquad U=\min_c\sum_{q(x)=e}r(x)^2.
\]
In this formula use a minimizing \(c\) in the definition of \(r\). The transfer prices the normal equations by adjoining the constant and multiplying the probe coordinates by one more copy of \(A\). Every native word has residual exactly one. This makes \(U\) an input-computable upper bound on the number of native words at this energy. When \(0<U\), the squared-residual state has native probability **exactly** that number divided by \(U\). Each nonempty native shell of positive energy contains a free signed rotation orbit of \(2n\) words, since multiplication by any nonidentity power of \(X\) fixes no nonzero element in the field. In particular \(U<2n\) certifies an empty native shell.

For arbitrary \(U\), price the residual mass of a prefix with the **same fitted coefficients**. Discard it if its mass is strictly below one. Every native word survives all its prefixes. At each depth the prefix masses sum to \(U\), so at most \(\lfloor U\rfloor\) prefixes survive. Testing all their next physical digits and checking the original prime at the leaves lists **all** native words in \(O(1+n(2\lfloor\sqrt B\rfloor+1)\lfloor U\rfloor)\) pinned contractions, including the case of an empty native shell. A cap on \(U\) can be checked before this enumeration. Adding further polynomial probes to the fit can only reduce \(U\). At a first shell with \(U\le 2nC\), the prepared state's minimum probability is at least \(1/C\). If a quasipolynomial bound on \(U\) holds through an input cap containing a minimum, this deterministic search certifies the exact optimum. No bound of that order on all native inputs has been proved.

## Several multipliers sharing the same raw register

Let \(M<p\) be a positive integer, and let \(\mathcal L\) be any subset of its positive divisors. For every \(\ell\in\mathcal L\) use multiplier \(\ell t\) in the construction above on the **same** physical word. Write \(u_i=w_i/p\), \(\sigma_i=\lfloor Mu_i\rfloor\), \(v_i'=\{Mu_i\}\). Process sites by decreasing \(v_i'\), which are distinct since \(p\nmid M\). Guess the total digit sum \(b_s\) in each sector \(\sigma_i=s\), track its running sum, and enforce the guessed totals at the end. Empty or impossible choices contribute zero and every word has exactly one accepted choice.

For \(q_\ell=M/\ell\) one has
\[
 \{\ell u_i\}=\frac{\sigma_i\bmod q_\ell+v_i'}{q_\ell},
 \qquad
 a_\ell(x)=\ell a(x)-p\sum_{s=0}^{M-1}\lfloor s/q_\ell\rfloor b_s .
\]
In the order for \(\ell t\), a site follows all residue levels larger than \(\sigma_i\bmod q_\ell\), and all earlier sites of its own level in the global \(v_i'\) order. Its previous height is therefore the sum of guessed totals at the larger levels plus the current running sums at its own level. Each local factor is known on the shared graph. Substitute the second displayed affine expression, with \(Z\) for \(a(x)\), into every factor from multiplier \(\ell t\). The order of multiplication can be changed because the factors are scalar polynomials. Probe shifts may use the data available at this step, including the reconstructed current height for any of these orders.

For a written product of responses across multipliers of total power \(k\), the formal degree remains at most \(k(B+1)\). The graph, including all failed guesses, grows by at most \((2B+1)^{2M}\) times a polynomial in \(n,M,B\). A written list of such products gives its joint Gram with quadratic overhead in list length, using pair products or the same linear maps. Thus polylogarithmic \(M\), shared parameter dimension and total power are affordable at polynomial \(B\). The number of physical words and the magnitude of \(p\) do not enter as table sizes.

The contraction is unconditional on this native shell. An inverse-quasipolynomial lower bound for the best relative native mass in the displayed feature space, or an affordable alternative when that mass is small, would give the remaining state-preparation step there. The identity \(A=0\) by itself supplies neither estimate. [Input hyperplanes from the same threshold order](SINGLE_CHARACTER_KERNEL_COVER.md) · [Norm contractions on other window graphs](ASSIGNED_SITE_NORM_TRANSFER.md)
