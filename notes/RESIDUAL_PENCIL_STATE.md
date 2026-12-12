# Choosing a graph-state filter over a family of projections

Take the full-input graph \(e\equiv Hx\bmod Q\), its feasible cap \(T\) and the independent trial boxes for \(x,e,w\). Omit \(x=0\). Every graph word through \(T\) occurs with a unique wrap. Write \(E=\|x\|^2+\|e\|^2,\ r=e-Hx-Qw\). [Graph reduction](DYADIC_GRAPH_LIFT.md) · [Trial boxes and exact moments](PACKED_GRAPH_STATE.md)

## A continuum of input projections

Let \(c_j(t)\) be known integer polynomials of degree at most \(D\), for example \(c_j(t)=t^j\) for the \(j\)-th residual coordinate, indexed from zero. Set \(Y(t)=\sum_j c_j(t)r_j\). Consider the span of every \(E^aY(t)^b\) with \(a+b\le k\) and real \(t\). Each feature is a polynomial in \(t\) of degree at most \(Db\) on every trial. By interpolation its evaluations at integers \(0,\ldots,Db\) span the entire family. Call the finite feature column \(\phi\). It admits linear combinations using different projections, with no parameters supplied. The sampled coefficients have polynomial bit lengths in the input, \(D\), and \(k+1\).

Compute the rational matrices
\[
 G=\sum \phi\phi^t,\quad G_E=\sum E\phi\phi^t,\quad
 G_{EE}=\sum E^2\phi\phi^t,\quad R=\sum_j\sum r_j^2\phi\phi^t .
\]
One entry uses the two additive scalar projections from its two features and at most one individual scalar \(r_j\) for a summand of \(R\). Maintain joint moments of these at most three scalars and the separable energy. A coordinate adds a multiple of one digit to each scalar and adds zero or the square of that digit to the energy. Multinomial expansion uses exact signed-interval power sums. The number of scalars is bounded absolutely, so the number of entries, work per coordinate and bit lengths are polynomial in \(k+1\) and the input size. Summing over \(j\) adds one factor equal to the number of residual rows. This proves polynomial bit cost in \(k+1,D\), and input size, also on each prefix of \(x\). For bit-dependent centered projections one more scalar holds the unfinished digit. Remove dependencies via the rational kernel of \(G\).

## Selecting a state and recovering a physical word

For any threshold \(a\ge0\) test
\[
       B_a=(a+1)(G-R)-G_E .
\]
A positive direction \(c\) gives a positive sum of \(\bigl((a+1)(1-\|r\|^2)-E\bigr)(c^t\phi)^2\). For integer \(a\), all positive terms have \(r=0,\ E\le a\). Bisect the free-coordinate intervals and retain a child with positive signed sum. Once \(x\) is fixed, its centered graph completion gives an affordable witness if \(a\le T\). Positivity implies \(c^t(G-R)c>0\), since \(G_E\) is positive semidefinite. Thus some positive direction continues to exist at every larger \(a\). Binary search gives the least threshold certified by this feature space, a verified upper bound on the true minimum.

For exactly \(a\) use
\[
             F_a=(1-a^2)G+2aG_E-G_{EE}-R .
\]
A positive direction yields a physical word at \(a\) by the same prefix search. The state with free-coordinate prefix weights \(\sum(c^t\phi)^2\) has probability at least \(c^t F_a c/(c^tGc)\) on that graph shell. Positive terms require \(r=0,E=a\), and the signed factor is at most one. An exact prefix search can therefore use a positive direction of arbitrarily small weight. To find all candidate integers, compress multiplication by \(E\) to the real feature span. If \(c^t F_a c>0\) then \(\|(E-a)c^t\phi\|<\|c^t\phi\|\), also after orthogonal projection. A compressed eigenvalue lies strictly within one of \(a\). Exact rational characteristic polynomials and real root isolation give only \(O(\dim\phi)\) candidates.

At an occupied shell \(a\le T\) the feature vector on every true trial is the same explicit \(v(a)\). Its terms with \(b>0\) vanish, and the others equal the corresponding powers of \(a\). The \(2n\) signed rotations on that shell imply \(2n\,v(a)^tG^{-1}v(a)\le1\) on an independent feature basis. Isolating the roots of this univariate inequality can certify whole intervals of lower energies empty.

One state requires neither a selected energy nor a selected filter. Use \(W(x)=\sum_{e,w}\phi^tG^{-1}\phi\) on the independent features. Its total weight equals their rank \(h\). Prefix Grams prepare amplitudes \(\sqrt{W(x)/h}\) on \(x\), followed by its reversible centered graph completion. For any set of graph outputs \(C\), let \(G_C\) sum over all trials mapping to that set. The output probability \(\operatorname{tr}(G^{-1}G_C)/h\) is at least the best fraction \(c^tG_Cc/(h\,c^tGc)\) on the entire family. This follows by bounding the largest eigenvalue of the whitened positive matrix by its trace. Computing the state takes only the input \(G\) and its prefix Grams. The missing uniform step is to prove enough ground weight or a useful cut when the masked second moments are large. [Preparation and precision](JOINT_ORTHANT_PREPARATION.md)

A positive signed total also prepares a pure state entirely on the certified shell. At a free-coordinate prefix of positive price \(s\), compute its child prices \(s_0,s_1\) with the same filter and trial boxes. They sum to \(s\). Prepare bit \(b\) with probability \(\max(s_b,0)/(\max(s_0,0)+\max(s_1,0))\). The denominator is positive and every visited child has positive price. At a complete \(x\), positivity guarantees a true trial on the shell. Reversible centered completion produces a graph word there with unit probability in exact arithmetic. The distribution need not be uniform. Rational signs and ratios are computed exactly before synthesizing the rotations. The bit cost to desired accuracy is polynomial in the input and feature sizes and the logarithm of the inverse error. The same argument applies to the sublevel guard.

On the \(Q=8,\ H=1+9X\) graph, free word \((1,1)\) gave incumbent 6. A degree-six space combining seven projections certified energy 3. A determinant and sign calculation showed that every single real direction in the projective family failed at that degree. The positive-prefix state had two free words in its support, both of energy 3. A separate original graph search verified optimality. [Exact replay](../code/experiments/residual_pencil_state.py)
