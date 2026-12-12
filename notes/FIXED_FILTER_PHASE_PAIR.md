# A degree-eight filter with two full-degree minimum phases

For every dyadic \(n\ge256\), take the free rank-one module \(R=\mathbb Z[X]/(X^n+1)\). Give it squared norm \(q(x)=\|Gx\|_{\rm coeff}^2\), where \(G\) has the following coefficients in ascending order:
\[
  (386,220,220,-41,-95,-189,-108,-54,51).
\]
The minimum is \(276744\). Its entire shell consists of the signed scalar shifts of \(f=1-X+X^3\) and its reversal \(f^\#=1-X^2+X^3\), altogether \(4n\) vectors. This is a separate filter and exact verification of the phase phenomenon in [the width-ten example](FULL_DEGREE_PHASE_PAIR.md).

Let \(H\) have coefficients \((678,-386,-166,386)\). Then \(\|H\|_1=1616\) and \(|(GH)_0|-\sum_{j>0}|(GH)_j|=158352\). Pointwise on the unit circle, \(|G|\ge158352/1616>0\). Parseval proves positive definiteness and bounds \(\|x\|_{\rm coeff}^2\le28\) whenever \(q(x)\le276744=q(f)\). Such a word has at most 28 occupied sites. Since \(n>8\cdot28\), it has a circular gap of at least eight zeros. After a signed rotation, ordinary linear convolution therefore computes its energy. Further gaps of eight zeros separate components with disjoint output support.

The [standard Python certificate](../code/experiments/fixed_filter_phase_pair.py) computes the complete component ball, using integer arithmetic. Start at the first positive digit after allowing a global sign. For a prefix ending at position \(j-1\) with convolution-prefix cost \(S\), the next digit \(a\) must satisfy
\[
 \left|386a+\sum_{k=1}^8 G_k x_{j-k}\right|
   \le \lfloor\sqrt{276744-S}\rfloor,\qquad
 a^2\le28-\sum_{i<j}x_i^2 .
\]
Try each permitted integer. At eight successive zeros or exhaustion of the coefficient mass, price the ordinary convolution to its end. The recursion visits 34 prefixes and returns exactly \(f,f^\#\), both at the stated cap. Every component of a cyclic word through the cap costs at most the cap, so a nonempty such word has exactly one component.

The Hermitian profiles of the two words coincide. Write \(z=\zeta_{2n}\) and \(u=f(z)/\overline{f(z)}=z^3 f(z)/f^\#(z)\). Every \(z^j u\) has degree \(n\) over \(\mathbb Q\). To see this, first the involution \(\tau:z\mapsto-z\) cannot fix it, since \(f(-X)f^\#(X)\ne\pm f(X)f^\#(-X)\), a polynomial test of degree six. Thus its stabilizer intersects \(\langle5\rangle\) trivially: every nontrivial subgroup of that cyclic Galois factor contains \(\tau\). The stabilizer has order at most two. The remaining possible involutions are conjugation and conjugation composed with \(\tau\). The first would make \(z^j u\) real, hence \(\pm1\), which the first test rules out. The second would make \(u\tau(u)\) a root of unity. Up to a root factor, this is \(A(z)/A^\#(z)\), where \(A(X)=f(X)f(-X)=1-X^2+2X^4-X^6\). Its coefficient vector and that of its reversal are not signed cyclic shifts for \(n\ge16\): matching the sole coefficient of magnitude two would shift the support by two, which does not match its endpoints. The stabilizer is trivial.

If only the marked Gram and scalar action are given for this family, the submodule \(f(J)L\) isolates one of its two orbits without using the hidden generator. The identity \((X+1)f^\#-Xf=1\) implies coprimality. If \(f\) were a unit, \(f^\#/f\) would be an integral element with every conjugate of modulus one, hence a root of unity, contradicting the field degree. The orbit of \(f^\#\) is therefore excluded. The [hidden band metric algorithm](HIDDEN_BAND_METRIC_RECOVERY.md) gives exact search for more general unknown positive profiles.
