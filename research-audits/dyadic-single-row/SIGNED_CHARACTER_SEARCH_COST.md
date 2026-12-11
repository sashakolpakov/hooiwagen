# Preparing a signed filter on residual characters

Alexander Kolpakov

On the graph $y=Hx$ modulo $Q$, consider the residual $y-Hx$ and its finite group of $N$ characters. Let $F_i(a)$ be the Fourier coefficient at character $a$ of a probability distribution on residuals. Then $|F_i(a)|\le1$. A signed combination can cancel the background. This also changes the success probability of the usual uniform-character preparation.

Put $A(a)=\sum_i c_iF_i(a)$, $C=\sum_i|c_i|$ and $E=\sum_a|A(a)|^2$, with $C,E>0$. Start in the uniform superposition of characters and implement the signed sum by a linear combination of unitaries with normalization $C$. Its flagged component has amplitude $A(a)/(C\sqrt N)$ at $a$. This accounting grants the controlled coefficient evaluations.

## Sampling a winning character

For a set $W$ of acceptable answers let $E_W=\sum_{a\in W}|A(a)|^2$. Preparation succeeds with probability $E/(NC^2)$. Conditional on success, measurement returns an acceptable character with probability $E_W/E$. The standard amplitude-amplification cost scale for these two steps is
$$
\sqrt{NC^2/E}\,\sqrt{E/E_W}=\sqrt{NC^2/E_W}\ \ge\ \sqrt{N/|W|}.
$$
The inequality uses $E_W\le |W|C^2$. If $E_W=0$ the preparation has zero winning mass. The product of probabilities is the same if the two flags are tested together. This estimate grants a predicate recognizing $W$.

## Exhausting the character buckets

Suppose a search partitions the full character set into terminal buckets. A bucket may terminate at a singleton or when its squared mass is at most $\tau^2$, for $0\le\tau\le C$. Every terminal bucket has mass at most $C^2$. Put $u=E/C^2$. The search must produce at least $u$ terminal buckets. Preparing its input by standard amplified uniform-character preparation costs order $\sqrt{N/u}$. At least one of these two cost scales is $N^{1/3}$. This holds even when the subsequent bucket masses are free.

The estimates apply to the stated preparation and readout. A direct contraction on prefixes, or an independently certified early exit, has a different cost analysis. Computing signed cross terms can itself require a coupled calculation. For two trial laws on physical words, the character inner product divided by $N$ is the sum of products of their weights over pairs with equal residual. Evaluating either trial at one character leaves that sum to be priced.

A separate signed operation on physical words recovers a word at a specified grade when a matrix computed from the trial features has a positive direction. It remains open whether features obtained from the full input can guarantee such a direction at the first occupied grade in quasipolynomial work. [Residual pencil construction](../../RESIDUAL_PENCIL_STATE.md)

## Direct estimation from uniform physical words

Let $G=(\mathbb Z/Q)^n$ with $Q$ a power of two. Sample $X,Y$ independently and uniformly in $G$ and put $T=Y-HX$. A score $f(X,Y)$ may use the full input $H$. Assume $|f|\le1$ and that its values can be computed to a specified absolute precision. Write $g(t)=\mathbb E[f(X,Y)\mid T=t]$, using the conjugate character in the normalized forward Fourier transform. Then $\sum_a|\widehat g(a)|^2\le1$.

For a subgroup $W$ of the character group, orthogonality gives
$$
\sum_{b\in a+W}|\widehat g(b)|^2
=\mathbb E_{t\in G,\ h\in W^\perp}
   g(t+h)\overline{g(t)}\,\overline{\chi_a(h)} .
$$
The right-hand variables are uniform and independent. Conditional samples for the two factors cost two independent uniform inputs $x',x$. Evaluate the scores at $(x',Hx'+t+h)$ and $(x,Hx+t)$. The real part of their phased product is bounded by one and has the indicated expectation.

Refine the character group one binary coordinate bit at a time, using subgroups specified by the low bits of each coordinate. Their annihilators can be sampled by modular arithmetic. Estimate every bucket to additive error $\tau^2/4$ and retain estimates at least $\tau^2/2$, where $0<\tau\le1$. Every character of magnitude at least $\tau$ survives on simultaneous accuracy. Every surviving bucket has mass at least $\tau^2/4$. Thus at most $4/\tau^2$ survive per level. Cap the list at that size and flag overflow. With $d=n\log_2 Q$, bounded-variable concentration and a union bound charge $O(d\tau^{-6}\log(2d/(\delta\tau)))$ joint samples for success probability at least $1-\delta$, including discarded buckets. Reserving $\tau^2/8$ for statistical error and bounding each score and phase error by $\tau^2/100$ keeps total error below $\tau^2/4$. This applies significant Fourier coefficient search to residuals using explicitly sampled conditional scores. [Akavia, overview of significant Fourier coefficient algorithms](https://people.csail.mit.edu/akavia/encyclopediaHFC.pdf)

## Sign symmetries at the true minimum

Write $H^*$ for the adjoint of the modular multiplication matrix under the coefficient dot product. The character $a$ of $T$ pulls back to physical frequency $v=(-H^*a,a)$, so $\widehat g(a)=\widehat f(v)$. Suppose $f(z)=\chi_c(z)f_0(z)$ where $|f_0|\le1$ and $f_0$ is invariant under independent coordinate sign changes on one physical arm. If $s$ entries of $v-c$ on that arm are neither zero nor $Q/2$ modulo $Q$, the sign changes give at least $2^s$ distinct physical frequencies of equal Fourier magnitude. Parseval on the full physical group gives $|\widehat g(a)|\le 2^{-s/2}$. The other frequencies in this argument can lie outside the residual character group.

Take the native dyadic family with $Q=n^2$, $H$ uniform above $1+2X\bmod 4$, and $B=1.8nQ/(\pi\mathrm e)$. With probability tending to one, the minimum is at most $B$ and every nonzero word through $B$ has squared cost strictly greater than $B/80$ outside every set of at most $n/16$ coordinates of either arm. For a centered shortest word $(x,y)$ take $a=\bar x$ modulo $Q$. The physical frequency blocks $(-\bar y,\bar x)$ are signed permutations of the source blocks. [Tail estimate, equation (4)](ALL_SYNDROME_PREDECESSORS_IN_NATIVE_GRAPHS.md) · [Adjoint character readout](NATIVE_RESIDUAL_SYNDROME_TRANSFERENCE.md)

Choose the phase center $c$ after seeing all of $H$. It suffices that its centered block on the sign-invariant arm has squared norm at most $B/80$. Agreement with a winning frequency outside at most $n/16$ entries contradicts the tail estimate. Moreover $\sqrt B+\sqrt{B/80}<Q/2$ at large $n$, so every nonzero difference on that arm is non-antipodal. Every winning character therefore has $|\widehat g(a)|\le 2^{-n/32}$. The unshifted case includes arbitrary bounded weights on the exact centered physical squared energy. For sums of such scores, multiply the bound by the sum of the absolute coefficients. Scores breaking the stated sign symmetries can still be evaluated by the conditional sampler. Finding one with a winning coefficient of inverse-quasipolynomial size on every input remains open.

## Total probability under physical Fourier sampling

The same argument bounds the probability of *any* winning character in one physical Fourier measurement, including all ties. It also allows scores that depend on signs. In the preceding native ensemble $H$ is a unit modulo $Q$. Either block of $(-H^*a,a)$ therefore determines $a$. Modulate by the same center $c$ as above. A translated orbit of independent sign changes in one arm fixes the other block. It contains at most one residual frequency.

Let $f_0$ have Walsh degree at most $k$ for the coordinate sign action on the chosen arm. This means that on each orbit in its physical input, the function of the signs has Walsh expansion supported on subsets of at most $k$ coordinates. Coefficients may be arbitrary functions of the absolute coordinates and the other arm. The physical Fourier transform commutes with each coordinate reflection. Hence it commutes with every signed average of reflections projecting to a Walsh component, and $\widehat f_0$ has the same degree bound on frequency orbits.

An orbit with $s$ non-antipodal nonzero entries is a Boolean cube of size $2^s$. Evaluation of a degree-$k$ Walsh polynomial at a vertex satisfies
$$
 |p(v)|^2\le
 \left(2^{-s}\sum_{j=0}^{\min(k,s)}\binom{s}{j}\right)
 \sum_{z\text{ in the orbit}}|p(z)|^2
$$
by orthogonality and Cauchy–Schwarz. Each orbit meeting the translated shortest-character set has $s>n/16$ on the tail event. Sum the inequality over the disjoint orbits. For $k\le n/64$ the prefactor is at most $e^{-s/8}$ by the binomial lower-tail bound. Thus the total squared Fourier mass of *all* shortest characters is at most $e^{-n/128}\mathbb E|f_0|^2$. For $k=0$ the sharper factor is $2^{-n/16}$. In particular even an exactly prepared, normalized physical state proportional to $\chi_c f_0$ has exponentially small probability of directly measuring a shortest residual frequency. The bound concerns this measurement on physical words. A procedure that supplies and normalizes the projected residual state separately must account for that operation.
