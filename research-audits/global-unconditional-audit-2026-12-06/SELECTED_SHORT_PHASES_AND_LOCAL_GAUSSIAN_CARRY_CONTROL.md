# A selected short phase and locally conditioned Gaussian carry control

Analytical addendum · 11 December 2026

This is an explicit strengthening of the root-authored Gaussian-seam control. It changes the phase distribution deliberately. It does not change the frozen proof of the uniform-parameter law, and it is not an acquisition theorem for useful phases on arbitrary ideals.

## 1. Input, exact phase and independent factors

Let \(b\ge8\) and \(n\ge b\) be powers of two, put
\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta],\quad
 \theta=\zeta^{n/b},\quad \pi_b=1-\theta,
\]
and take the original weighted ideal
\[
 I=R,\qquad \alpha=(\pi_b\bar\pi_b)^{-1}.
 \tag{1}
\]
Its entire first shell is \(\{\pi_b\zeta^j:0\le j<2n\}\), at original squared norm one. Indeed, the other coset of \(\pi_b^{-1}\mathcal O_{\mathbb Q(\theta)}/\mathcal O_{\mathbb Q(\theta)}\) has all \(b\) coefficients half-integral and squared norm at least \(b/4>1\); the extension is an orthogonal sum of these coefficient packets.

Choose an even integer \(m\ge16\), put \(s=m/2\), \(F=m+i\), and \(q=m^2+1\). Then
\[
 V=F^{-1}R,\qquad W=(\bar F/F)R.
\]
Instead of a uniform phase parameter, prepare the single known physical phase
\[
 \gamma_*=\frac{\bar F}{F}\sum_{\ell=0}^{b/2-1}\theta^\ell\in W.
 \tag{2}
\]
This word has exact squared coefficient norm \(b/2\). It is obtained by field arithmetic from the written model parameters. In the orthogonal Gaussian decomposition
\[
 R=\bigoplus_{j=0}^{n/2-1}\zeta^j\mathbb Z[i],
\]
the active factors are \(j=\ell n/b\). Their phase is \(\bar F/F\); the phase in every other factor is zero. The actual conditional Fourier distribution is therefore a product. Every inactive output character is deterministically zero.

For each active factor, write
\[
 d_0=1,\qquad d_1=1-s(1+i).
\]
The exact finite Gaussian-seam calculation gives
\[
 p_{\bar F/F}(d_0)\ge\frac14,\qquad
 p_{\bar F/F}(d_1)\ge\frac{4m^2}{q^4}.
 \tag{3}
\]
These are probabilities in the actual zero-offset law. They are imported from the fully reviewed seam proof, not from a continuous Fourier approximation.

Take two independent conditional samples at the fixed phase (2). The event that their active outputs are respectively \(d_0\) and \(d_1\) in every active factor has probability at least
\[
 p_{\rm sel}=\left(\frac{m^2}{q^4}\right)^{b/2}.
 \tag{4}
\]
There is no uniform-phase penalty \(q^{-b/2}\), and no outside-packet tail loss.

## 2. Exact projected ideal, with a constant-scale pair cutoff

On this event the sampled difference and its multiplier are
\[
 \Delta=-s(1+i)\sum_{\ell<b/2}\theta^\ell,\qquad
 c=\bar\Delta \pmod{FR}.
\]
Since \(mi=1\bmod F\),
\[
 c=\frac{1+i}{2}\sum_{\ell<b/2}\theta^{-\ell}
   =\frac{-i\theta}{\pi_b}\pmod{FR}.
 \tag{5}
\]
All denominators in this congruence are invertible modulo \(FR\): \(F\) has odd norm and \(\pi_b\) is dyadic. Write \(u=-i\theta\), a root of unity.

For the protected original first \(x_0=\pi_b\), its preimage \(x=\pi_b/F\) has centered tag exactly
\[
 v=u/F.
 \tag{6}
\]
Both sides of (6) have all coefficients in \((-1/2,1/2)\); all inactive tag coordinates vanish. This statement uses the exact multiplier orientation in (5).

Use the unweighted actual paired module
\[
 L_c=\{(z,v)\in V^2:v-cz\in R\},\qquad
 q_{\rm pair}(z,v)=q_0(z)+q_0(v).
 \tag{7}
\]
Its ordinary covolume is \(q^{-n/2}\), and its squared normalized determinant is \(q^{-1/2}\). The actual pair in (6) has squared norm
\[
 q_{\rm pair}(x,v)=\frac3q<\frac1{\sqrt q}.
 \tag{8}
\]
Thus the complete canonical prefix through the rational cutoff \(3/q\) has native rank at most one and contains this pair. Its line is \(K(1,T)\), with \(T=u/\pi_b\). Neither the universal quantile cutoff nor its polynomial lower bound on \(m\) is needed for this particular event.

Exact saturation and projection produce
\[
 C=\{z\in V:Tz\in V,\ (T-c)z\in R\}=\pi_bV.
 \tag{9}
\]
For the equality, the first condition gives \(z\in\pi_bV\), because \(u\) is a unit. Conversely, write \(z=\pi_b w/F\) with \(w\in R\). Equation (5) says \(u-c\pi_b\in FR\), so \((T-c)z=(u-c\pi_b)w/F\in R\).

The returned original ideal is therefore
\[
 FC=\pi_bR\subsetneq R,\qquad [R:\pi_bR]=2^{n/b}.
 \tag{10}
\]
Its original \(\alpha\)-metric contains the entire original first shell. The properness and index in (10) are exact. This sharper equality would not follow in the uniform-parameter construction with unrestricted outside tags; zero outside phase is essential here.

For fixed \(b,m\), (4) is a positive constant independent of \(n\). The method still has only fixed native rank in its canonical call. Total variation and recognized-call failure budgets at most \(p_{\rm sel}/8\) each retain at least \(3p_{\rm sel}/4\) success. In general the precision cost is \(O(b\log q+\log(1/\varepsilon))\) bits, in addition to the written arithmetic input.

## 3. Local conditioning instead of joint postselection

The exact product structure permits a distinct procedure. In each active Gaussian factor, draw a pair of conditional samples repeatedly until it equals the known ordered pair \((d_0,d_1)\). Keep successful local outputs and resample only the unfinished factors. This does not preserve the unconditioned joint Fourier law; it deliberately conditions each factor.

Each local trial succeeds with probability at least \(m^2/q^4\). Consequently the expected number of local trials is at most
\[
 \frac b2\,\frac{q^4}{m^2}.
 \tag{11}
\]
A bounded version uses \(O((q^4/m^2)\log(b/\varepsilon))\) trials per factor and reports a declared failure if any factor remains unfinished. Exact labels identify the local success event. Allocate total sampling variation over this finite schedule at most a specified \(\varepsilon\); all accepted label patterns obey (5) exactly, independently of any probability approximation.

After the local labels are assembled, one canonical paired call proves (9). Hence every \(b\le n\) is affordable in polynomial time apart from the fixed-rank canonical primitive when \(m\) is fixed. No exponential product postselection is being charged to this altered procedure.

There is also a classical measured-law implementation for this model. Each active Gaussian quotient has numerical order \(q\). Computing all its finite Fourier amplitudes to the declared accuracy and sampling the resulting dyadic probability table costs polynomial time in \(q\), the precision and \(b\). The inactive labels are exactly zero. This is a claim about this factored measured distribution, not a classical preparation of its coherent pure state.

In fact (5) allows the target residue \(c\) to be written directly. Thus the source family needs no Fourier sampling to solve its shortest-word problem or to produce (10). The value of the example is a fully priced demonstration of proper capture in the actual conditional law and of the difference between independent local conditioning and global postselection.

## 4. What local conditioning does not automatically preserve

The factorized law and recognizable local target labels are both acquired in this model without specifying an unknown shortest word: \(F,m,b\) determine them. But the proof that their assembled pair retains an original minimum uses the separately established first-shell description (1).

More generally, suppose a supplied phase gives independent local laws and recognizable target sets with local probabilities \(p_j>0\). Local resampling prices formation of their Cartesian product by \(\sum_j p_j^{-1}\), up to confidence factors. It does not by itself prove that the resulting conditioned labels retain a first. A tail estimate for the original unconditioned product law cannot be transferred to this conditioned law without paying its conditioning probability or proving a new uniform cap certificate on the accepted product.

A sufficient separate certificate is that every accepted assembled label determines an actual pair of a common original first inside the written proper-prefix cap. Then the canonical reader retains that first on every accepted pattern. This is a statement of the additional certificate needed, not an algorithm for acquiring it on arbitrary input. In the present example equations (5)–(8) supply it explicitly.

An arbitrary short word of \(W\) need not have the Gaussian factorization, recognizable favorable targets, or cap certificate used here. No universal short-\(W\) phase supplier, nonprincipal-class coverage, or arbitrary-input proper-capture bound is inferred.

## 5. Provenance

The Gaussian amplitude and original family are from the root-authored [Proper actual-pair capture from one Gaussian carry seam](PROPER_FOURIER_PAIR_CAPTURE_FROM_A_GAUSSIAN_CARRY_SEAM.md), SHA-256 8e7470656957366f09a15da4e94c6cc320e05eff0c946e94f35c1cfe656ab3f2, independently fully audited. The parent proposed fixing the known phase and independently conditioning the factors. This addendum supplies the zero-outside-phase specialization, the exact ideal equality, and the constant-scale unweighted pair cutoff.

Only static source reading and analytical proofs were used. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
