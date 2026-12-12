# What changing the Arakelov metric can buy in exact ideal SVP

Two formulas price the best possible archimedean change on an ideal class. They apply even if the change is chosen after inspecting every previous competitor. In most dyadic classes no metric brings even one nonzero word within a constant multiple of the squared determinant root.

## Optimizing over the entire component

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), \(R=O_K\), and \(d=n/2\). Write \(\sigma_i\) for one embedding from each conjugate pair. For a full fractional ideal \(I\), positive real weights \(h_i\), and \(A(a)=d^{-1}\sum_i|\sigma_i a|\), put
\[
 q_h(x)=d^{-1}\sum_i h_i|\sigma_i x|^2,\qquad
 \mu_h(I)=\min_{0\ne x\in I}q_h(x),\qquad
 g_h(I)=N(I)^{2/n}\bigl(\prod_i h_i\bigr)^{1/d}.
\]
With the normalized coefficient trace, \(g_h(I)\) is the \(n\)-th root of the Gram determinant. The trace dual at \(h=1\) is \(I^\#=(\bar I)^{-1}\), because the coefficient power basis of \(R\) is orthonormal. Under physical scaling by \(h^{1/2}\), the dual weights become \(h^{-1}\). The degree-zero Arakelov component has real dimension \(d-1\) after quotienting the logs of the weights by constant scaling and the unit lattice. [Schoof, *Computing Arakelov Class Groups*, §§3–4](https://library.slmath.org/books/Book44/files/14schoof.pdf)

For a class \(c\) let \(m(c)\) be the smallest absolute norm of an integral ideal of class \(c\). Then
\[
 \min_h\frac{\mu_h(I)}{g_h(I)}=m([I]^{-1})^{2/n},\qquad
 \min_h\mu_h(I)\mu_{1/h}(I^\#)
 =\min_{\substack{0\ne a\in R\\ (a)\text{ has an ideal divisor of class }[I]^{-1}}} A(a)^2 .
\]
For the first formula, fix \(x\), apply AM–GM and choose \(h_i\) proportional to \(1/|\sigma_i x|^2\) for equality. The integral ideals \((x)I^{-1}\) run over precisely the class \([I]^{-1}\). For the second, fix \(0\ne x\in I\) and \(0\ne y\in I^\#\). Cauchy–Schwarz gives \(q_h(x)q_{1/h}(y)\ge A(x\bar y)^2\), with equality at \(h_i=|\sigma_i y|/|\sigma_i x|\). The algebraic integer \(a=x\bar y\) has \((x)I^{-1}\) as a divisor. Conversely if \(C\mid(a)\) has class \([I]^{-1}\), take \((x)=IC\) and \(\bar y=a/x\in I^{-1}\). The admissible \(a\) in any bounded \(A\)-ball form a finite set, so both minima are attained. Restricting weights to totally positive elements of \(K^+\) gives the same infima by density.

For a particular nonzero \(x\), the same argument gives \(\min_h q_h(x)/g_h(I)=[I:xR]^{2/n}\) and \(\min_h q_h(x)\mu_{1/h}(I^\#)=\min_{0\ne y\in I^\#} A(x\bar y)^2\). The subsequent bounds therefore cover the cost of acquiring just one unknown winner.

The counting theorem for integral linear measurements proves that in a proportion \(1-e^{-\Omega(n)}\) of ordinary classes every such \(a\) has \(A(a)>c n^{3/4}\) for an absolute \(c>0\). Its hypothesis is \(tI\subseteq R\) for the linear measurement \(tx\), which holds here with \(t=\bar y\) separately for each candidate pair. Its conclusion is uniform over the choice of \(t,x\) and representative \(I\). It gives the same proportion within the image \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\), whose classes admit polynomial-bit canonical self-dual ideal presentations. Clearing the common denominator gives honest integral ideals in \(R\), preserves the two scale-invariant quantities, and uses only polynomially many bits. Thus on each of these entire components even the **minimum** primal–dual product is at least \(c^2 n^{3/2}\). [Class count and polynomial-height inputs](IDEAL_CLASS_MINIMUM.md)

## Changing the finite ideal class

The single primal formula gives \(\min_h\mu_h(I)/g_h(I)\ge c'\sqrt n\) outside an exponentially small proportion of classes, both in the whole group and in \(\mathcal H\). To see this, set \(s=1+1/\log n\). For the dyadic field,
\[
 \log\zeta_K(s)\le O(1)+
 n\sum_{j\ge1}(1+2nj)^{-s}=O(\log n).
\]
The ramified Euler factor above 2 contributes \(O(1)\). Each odd prime power in the logarithmic Euler product has the form \(p^{fk}\equiv1\bmod 2n\), where \(f\) is the residue degree, and coefficient \(n/(fk)\le n\). It appears just once in this sum over rational prime powers. The final bound follows by comparison with \(n(2n)^{-s}\zeta(s)\). Consequently the number of integral ideals of norm at most \(X\) is at most \(X^s n^{O(1)}\). Compare with \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\) and take \(X=n^{n/4}e^{-C n}\) for a sufficiently large constant \(C\). [Relative class number estimate](IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

More generally, allow any sequence of class changes whose total multiplier has a representation \(B/C\) for integral ideals \(B,C\) satisfying \(N(BC)\le H\). The number of possible multipliers is at most \(H^s\zeta_K(s)^2\), by summing over all such pairs. The number of destination classes with \(\min_h\mu_h/g_h\le b\), for any **fixed** \(b\ge1\), is \(e^{O_b(n)}\) by the first formula. The number of destination classes with best primal–dual product at most \(n\) is also \(e^{O(n)}\). For the latter, the second formula gives \(A(a)\le\sqrt n\). The complex embedding volume estimate gives \([C(1+A_{\max}/\sqrt n)]^n=e^{O(n)}\) possible integers at this cap. Each has \(|N(a)|\le n^{n/2}\). All odd prime-ideal divisors have norm at least \(2n+1\), so the sum of their exponents is \(O(n)\). At the unique prime over two, there are \(O(n\log n)\) exponent choices. Together these give \(e^{O(n)}\) divisors per integer. [Volume and divisor estimates](IDEAL_CLASS_MINIMUM.md#counting-integral-values-of-small-mean)

Each destination and multiplier determine at most one initial class. Thus the number of starting classes admitting either destination is at most \(H^s e^{O_b(n)}\). Take \(H=n^{n/4}e^{-C_b n}\); the extra factor \(H^{1/\log n}\) costs at most \(e^{n/4}\). Dividing by \(|\mathcal H|\), or by the larger full class number, gives an exceptional fraction \(e^{-\Omega(n)}\) for sufficiently large \(C_b\). Outside this exception, every path to either destination has \(N(BC)>H\) even after cancellation and even after choosing the most favorable representatives of its total class change.

For coprime \(B,C\) and \(I'=IB/C\), the intersection \(I\cap I'=IB\) has indices \(NB,NC\) in the two ideals. Thus \(N(BC)\) is exactly the product of the two neighbor indices. Over multiple steps cancellations only lower the final product. The lower bound permits many small steps, and the threshold has only \(O(n\log n)\) binary digits. An algorithm that transports a particular winning word without enumerating this index remains a possible approach.

## An exact global nearest-log test

For a known cofactor \(C\), choose a generator \(g\) of \(IC\). Every eligible word is \(gu\) for a unit \(u\). Write \(z_i(g)=\log|\sigma_i g|-d^{-1}\sum_j\log|\sigma_j g|\). The objective on this unit translate is exactly
\[
 q_1(gu)=|N(g)|^{2/n}\,d^{-1}\sum_i\exp(2z_i(gu)).
\]
At degree eight, take \(\zeta=\zeta_{16}\), \(g=3+\zeta-2\zeta^2-\zeta^3\), \(u=1+\sqrt2\), with \(\sqrt2=\zeta^2-\zeta^6\). Every minimizer in both rows generates its input ideal, so a correct cofactor oracle can supply \(C=R\) in advance.

| Input | Unique multiplier orbit at the minimum | Squared minimum | Specific alternative |
|---|---|---:|---:|
| \(gR\) | \(1\) | \(15\) | \(q_1(gu)=17\) |
| \(g^{-1}R\) | \(u^{-1}\) | \(1367/8641\) | \(q_1(g^{-1})=1617/8641\) |

Despite its larger physical energy, \(gu\) has strictly smaller Euclidean log distance to zero than \(g\). Number the embeddings by \(1,3,5,7\). The products of \(|g_i|^2\) at the pairs \((1,7)\) and \((3,5)\) are respectively \(287-192\sqrt2\) and \(287+192\sqrt2\). The logs of the absolute values of \(u\) are \((l,-l,-l,l)\) with \(l=\log(1+\sqrt2)\). Expanding the two squared log distances reduces their strict comparison to
\[
 287+192\sqrt2>(1+\sqrt2)^4(287-192\sqrt2)
                 =271+180\sqrt2 .
\]
The decision remains wrong with an exact nearest-log oracle. Cramer, Ducas, Peikert and Regev study typical bounded-distance inputs and prove an approximation for arbitrary principal ideals. [CDPR, *Recovering Short Generators of Principal Ideals in Cyclotomic Rings*](https://eprint.iacr.org/2015/313)

More generally, a selector of a unit modulo torsion that commutes with inversion must lose a squared factor of at least \(17/15\) on one of these inputs. A nonwinning unit in the first row has odd integral energy at least \(17\), since \(g\) and every unit reduce to \(1\) modulo \(1-\zeta\), and the squared coefficient norm modulo two is the coefficient sum. If the selector returns a scalar root in the first row, inversion forces the second row's alternative. For randomized reciprocal output laws the two probabilities of exact success sum to at most one.

Even arbitrary tie breaking cannot make any **fixed strictly convex norm** on log space work on every input. Also test the reciprocal pair generated by \(g'=g(100000+\sqrt2)\) and its inverse. Placewise squared distortion of this multiplier, up to a common scale, is less than \(1368/1367\). The next distinct grade in the first row is \(16\) and reciprocal grades have denominator dividing \(8641\). Both physical winning multiplier orbits therefore persist. Put \(v=z(u)\). Then \(z(g')=z(g)+t v\) with \(t>0\), since the extra factor has just two conjugate values. Correct nearest-norm answers in each of the two reciprocal pairs force
\[
 \|z(g)+j t v\|=\|z(g)+(j t+1)v\|\qquad(j=0,1).
\]
On a line missing the origin the restriction of a strictly convex norm is strictly convex, so its increments over intervals of length one are strictly increasing. On a line through zero the midpoint is the only solution of the displayed equality. The two required ties are impossible. Rational scaling clears denominators of reciprocal generators without changing normalized logs. In all higher dyadic degrees the coefficient lattice is an orthogonal direct sum of shifted copies of the degree-eight lattice. Every shortest vector occupies one copy. The same four-input test thus rules out a fixed strictly convex norm chosen separately for each degree.

The replay constructs the multiplication Gram \(G\) of \(gR\), verifies \(5G-9I>0\) by exact principal minors, and tests all 21,697 integral words of squared coefficient norm at most eight. The first two shells have 16 and 32 words. It prices the reciprocal shell independently by rational LDL enumeration for \(8641G^{-1}\). Run `gp -fq experiments/arakelov_log_nearest.gp` from the repository root. [Exact replay](../code/experiments/arakelov_log_nearest.gp)

An all-input exact algorithm could still choose an asymmetric objective or input-dependent metric, acquire the right cofactor, and price its winning unit without enumerating a large ball. The class formulas and finite test identify what a class computation and a symmetric distance query leave to be solved.
