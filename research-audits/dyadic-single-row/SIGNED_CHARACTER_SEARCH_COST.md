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
