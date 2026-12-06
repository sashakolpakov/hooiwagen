# Isolating a minimum shell with logarithmic score weights

A separated finite set of integer points can be isolated by a linear score
whose independent integer weights have two-sided geometric laws. The
isolation estimate depends on the ratio of squared radius to squared
separation, rather than on coordinate ranges. On a native minimum shell,
weights of magnitude \(O(\log n)\) suffice with constant probability.
This supplies a singleton native ball slice at a strictly positive score.
It does not compute that slice's native count or supply a readout algorithm.

## The probability translation bound

Let \(\varnothing\ne F\subset\mathbb Z^N\) be finite, with
\[
 \|x\|^2\le B\quad(x\in F),\qquad
 \|x-y\|^2\ge\Delta>0\quad(x\ne y\in F).
\]
For \(0<\rho<1\), sample independent weights with
\[
 \Pr[w_i=t]=\frac{1-\rho}{1+\rho}\rho^{|t|},
 \qquad t\in\mathbb Z.
\]
Then the probability that \(w\cdot x\) has more than one maximizer in
\(F\) is at most
\[
                    2(\rho^{-1}-\rho)\frac B\Delta.       \tag{1}
\]
By symmetry of the weight law, the same estimate holds for minimization.

Here is a proof including ties. Choose any deterministic maximizer \(x(w)\).
Let \([a_i,b_i]\) be the coordinate range of all maximizers at \(w\), and put
\(d_i=b_i-a_i\). Every maximizer at \(w+e_i\) has coordinate at least
\(b_i\): comparison with a maximizer at \(w\) attaining \(b_i\), together
with \(w\cdot x\le\max_F w\cdot x\), proves this. Similarly every
maximizer at \(w-e_i\) has coordinate at most \(a_i\).

The increasing function \(G(t)=t|t|\) satisfies
\[
 (b-a)^2\le2\bigl(G(b)-G(a)\bigr)\quad(a\le b).
\]
For \(a\le0\le b\) this is \((|a|+|b|)^2\le2(a^2+b^2)\);
on either side of zero the stronger inequality without the factor two
holds. Consequently
\[
 d_i(w)^2\le
 2\bigl(G(x_i(w+e_i))-G(x_i(w-e_i))\bigr).                 \tag{2}
\]
If the optimum is not unique, two distinct maximizers have squared
distance at least \(\Delta\), so \(\sum_i d_i(w)^2\ge\Delta\).

Write \(p(w)\) for the product geometric mass. Translating the two sums
in the expectation of (2) gives
\[
\begin{aligned}
 &\mathbb E\bigl[G(x_i(w+e_i))-G(x_i(w-e_i))\bigr]\\
 &=\sum_z p(z)
   \left(\frac{p(z-e_i)}{p(z)}-\frac{p(z+e_i)}{p(z)}\right)
      G(x_i(z))\\
 &=(\rho^{-1}-\rho)\,
       \mathbb E\bigl[\operatorname{sgn}(w_i)G(x_i(w))\bigr]\\
 &\le(\rho^{-1}-\rho)\,\mathbb E[x_i(w)^2].
\end{aligned}
\]
The ratio difference is zero when \(z_i=0\), positive
\(\rho^{-1}-\rho\) when \(z_i>0\), and its negative when \(z_i<0\).
All sums converge absolutely because \(F\) is bounded. Sum over \(i\)
and use (2) and the radius bound to obtain (1). Integrality is not needed
for this inequality; it makes the score and its strict winning gap integral.

## Exact bounded sampling

Fix \(\rho=31/32\). For \(t\ge1\),
\[
 \Pr[|w_i|\ge t]=\frac{2\rho^t}{1+\rho}.
\]
Let
\[
 k=\lceil\log_2(32N)\rceil,\qquad W=32k,\qquad
 {\cal A}=\{\max_i|w_i|\le W\}.
\]
These parameters use integer bit lengths only. Bernoulli's inequality
gives \((32/31)^{32}>2\), hence \(\rho^{32}<1/2\). A union bound yields
\[
 \Pr[{\cal A}^c]\le\frac{2N\rho^{W+1}}{1+\rho}<\frac1{16}. \tag{3}
\]

Sample the product law conditioned on \({\cal A}\) exactly. A coordinate
\(t\in[-W,W]\) has integer weight
\[
                 a_t=31^{|t|}32^{W-|t|}.
\]
Precompute the cumulative sums and \(Z_W=\sum_ta_t\). Draw a uniform
integer below \(Z_W\) by rejection from a power-of-two interval, then
use those sums to select \(t\). Each rejection trial succeeds with
probability greater than \(1/2\). Capping each coordinate at
\[
                  R=\lceil\log_2(N/\varepsilon_{\rm sam})\rceil
\]
trials gives an explicit failure flag with probability at most
\(\varepsilon_{\rm sam}\). Conditional on no flag, the output is exactly
the truncated product law: acceptance is independent of the selected value.
All integers have \(O(W)\) bits, so the sampler has polynomial worst-case
bit cost in \(N,\log(N+1)\), and \(\log(1/\varepsilon_{\rm sam})\).
It outputs no substitute weights on failure.

If the untruncated failure bound in (1) is \(f\), the exact truncated law
has failure probability at most \(16f/15\). With
\(\varepsilon_{\rm sam}\le1/16\), the probability of returning an
isolating vector is therefore at least
\[
                         \frac{15}{16}-f.                \tag{4}
\]

## A positive-score native ball slice

Let
\[
 P=\{x\in\mathbb Z^n:\sum_{i<n}\omega^i x_i=0\bmod p\},
 \qquad
 \mu=\min_{0\ne x\in P}\|x\|^2.
\]
Here \(p\) is odd and \(\omega\) has order \(2n\). Put
\(F=\{x\in P:\|x\|^2=\mu\}\). Its radius squared is \(\mu\).
For distinct \(x,y\in F\), \(x-y\) is a nonzero lattice vector, so its
squared norm is at least \(\mu\). Thus (1) applies with
\(B=\Delta=\mu\), independently of coefficient bounds or the numerical prime.
At \(\rho=31/32\) the untruncated tie probability is at most
\[
                         f=\frac{63}{496}.
\]
The bounded exact sampler above consequently isolates with probability
at least
\[
                  \frac{15}{16}-\frac{63}{496}
                    =\frac{201}{248}>\frac45.             \tag{5}
\]

Let \(f_*\) be the unique maximizing minimum and \(s=w\cdot f_*\).
Since \(F=-F\), necessarily \(s>0\): a zero winning score would tie
\(f_*\) and \(-f_*\). Therefore the ordinary ambient ball slice
\[
       X_{\mu,s}=\{x\in\mathbb Z^n:\|x\|^2\le\mu,\ w\cdot x=s\}
\]
contains exactly one native word, namely \(f_*\). A native word below
\(\mu\) can only be zero, which the positive score excludes. This
conclusion is at the true threshold \(B=\mu\); it does not assert
singleton coverage at every larger ball threshold.

For every word through a supplied coefficient-energy cap \(B_0\),
\[
                  |w\cdot x|\le W\sqrt{nB_0}.             \tag{6}
\]
The same bound holds for each physical prefix, whose spent energy is at
most \(B_0\). An energy/score digit transfer may therefore restrict its
score index to this interval safely, including negative scores. At
\(B_0=O(n)\) this is an \(O(n\log(n+2))\) numerical range. Sampling weights
and trying all positive scores in (6) do not require knowledge of \(\mu\).
The true threshold must still be reached, and pricing or reading the
singleton native slice remains a separate task.

## Arbitrary invariant metrics and nonfree modules

The same argument applies through an integer frame. If
\[
        \alpha G\preceq U^{\mathsf T}U\preceq\beta G
\]
and \(F\) has physical radius squared at most \(B\) and separation squared
at least \(\Delta\), apply (1) to \(UF\). The failure bound becomes
\[
             2(\rho^{-1}-\rho)\frac{\beta}{\alpha}
                       \frac B\Delta.                    \tag{7}
\]
The score \(w\cdot Ux\) is integral. The frame image retains its original
membership constraints; it is not replaced by the whole ambient integer lattice.

For completeness, a sufficiently tight frame is constructible with polynomial
written height after two released fixed-ring-rank calls. Write \(D=rn\).
[Theorem B(b)](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean:424)
returns \(D\) independent integer vectors with lengths at most
\(\Phi_D\lambda_j\), where
\(\Phi_D=(\sqrt D+7)^2/(2\pi)\le16D\). Apply it to \((G,J)\) and
\((G^{-1},J^{-\mathsf T})\). The latter is a module lattice of the same
field rank, including when the module is nonfree. Its action is integral
because \(J^{-1}=-J^{n-1}\). Rational Grams are allowed by the
[input definition](research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean:35).
The [zero-error interface](research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean:138)
has a hard time/qubit cap, a correct output or explicit failure, and success
probability at least one half. Repetition supplies any fixed confidence.

Let \(a\) be the first primal output, \(A=q_G(a)\), and \(v_j\) the dual
covectors. Set \(L^2=\max_jv_j^{\mathsf T}G^{-1}v_j\).
[Transference](research_sources/formal-math/lattices/proof/QL/Lattice/Geometry/Transference.lean:24)
gives
\[
                     AL^2\le D^2\Phi_D^4.                 \tag{8}
\]
No shortest length is needed to compute either side's actual data.

Choose dyadic \(s\) with \(64D^2L\le s<128D^2L\). Rationally
orthogonalize covectors in the \(G^{-1}\) metric, and scale the resulting
orthogonal targets to lengths in \([s,65s/64]\), using rational bisection
and squared comparisons. Write \(V=[v_1\ \cdots\ v_D]\), and round each
target \(t_i\) to \(u_i=V\operatorname{round}(V^{-1}t_i)\).
These are integral covectors. Each physical row error is at most \(DL/2\);
the combined operator error is at most \(D^{3/2}L/2\le s/128\).
The matrix \(U\) with rows \(u_i^{\mathsf T}\) consequently satisfies the
conservative exact certificates
\[
 (15s/16)^2G\preceq U^{\mathsf T}U\preceq(17s/16)^2G.      \tag{9}
\]
The short probes need only span rationally; they need not generate the dual.
This is the [orthogonalize-and-round construction](RELEVANT_AGREEMENT_CLOSURE.md)
applied dually with a finer scaling interval.

Matrix inversion, orthogonalization, squared comparisons and rounding have
polynomial written bit cost. The released outputs also have polynomial
coordinate height: \(\lambda_D(L)^2\le\max_iG_{ii}\) and
\(\lambda_D(L^*)^2\le\max_i(G^{-1})_{ii}\), followed by coordinate
Cauchy--Schwarz, give explicit polynomial-bit bounds.
Moreover (8) implies \(\beta A=\operatorname{poly}(D)\).
Thus scores through the known cap satisfy
\[
              |w\cdot Ux|\le W\sqrt{D\beta A}
                          =\operatorname{poly}(D)\log(D+2).
\]
For a general Boolean verifier, encode this bounded computed score in
output bits; expanding against huge original coordinate bits need not give
a small intermediate score range.

On the homogeneous minimum shell, (7) and (9) give
\[
 f\le\frac{63}{496}\frac{289}{225}
       =\frac{18207}{111600}<\frac16.
\]
The bounded sampler therefore succeeds with probability greater than
\(15/16-1/6=37/48>3/4\), with the same logarithmic frame weights.
This full-metric extension preserves the isolation and height bounds.
It supplies no additional normalization, native-count, or readout guarantee.
