# Algebraic integer division from short seeds

Alexander Kolpakov

Let \(K\) be a CM field with integers \(R\) and complex conjugation denoted by a bar. Suppose \(x,c,z\ne0\) have the same Hermitian value \(x\bar x=c\bar c=z\bar z\). For a two-term operation
\[
                         ax+bc=Dz,\qquad a,b,D\in R,\quad D\ne0 ,
\]
put \(r=c/x\) and \(t=\bar a b r\). Taking the relative norm after division by \(x\) gives
\[
        t+\bar t=D\bar D-a\bar a-b\bar b,\qquad
        t\bar t=a\bar a b\bar b.
\]
Both are integral, so their monic quadratic makes \(t\) integral as well. Thus the denominator ideal \(\mathrm{den}(r)=\{s\in R:sr\in R\}\) divides \((\bar a b)\). The proof also works after localization at any conjugation-stable set of primes. If both coefficients are units, \(r\) is integral and \(r\bar r=1\). All its conjugates have absolute value one, so \(r\) is a root of unity. Consequently two parents in distinct root-of-unity orbits of the same Hermitian value cannot produce **any** word of that value with unit coefficients, even if the integral divisor can be selected after the parents. Their numerator cannot vanish either, since \(r=-a/b\) would give the same contradiction. Equal ordinary energies alone do not give the relative norm identity. The prior conductor-plane result treats affine lines of phases for a relative quartic extension. [Conductor-plane comparison](../../QUARTIC_CONDUCTOR_PLANES.md)

## A sharp pair of shell transitions

For every dyadic \(n\ge64\), take \(K=\mathbb Q(X)\), where \(X\) is a primitive \(2n\)-th root, and the integral metric on \(R=\mathbb Z[X]\) from the full-degree phase-pair example. Its only shortest orbits are those of \(f=1-X+X^3\) and \(\bar f\), of grade \(63\). The only orbit on its next shell is that of \(g=1-X\), of grade \(66\), and \(q(1)=67\). The two first orbits have equal Hermitian value. [Metric, shell classification and exact certificate](../../FULL_DEGREE_PHASE_PAIR.md)

For a mixed pair of first-shell parents, every source word obtained by the displayed operation with algebraic-unit coefficients has grade at least \(66\). Equality occurs: take \(a=1,b=-1,x=f,c=\bar f\), and \(D=(f-\bar f)/(1-X)\). The numerator is nonzero, and \(D\) is integral since both parents reduce to one modulo \(1-X\). The output is \(g\).

For a single grade-\(66\) orbit take two **root-of-unity** coefficients and arbitrary rotated parents from that orbit. Every nonzero numerator is a root times \(g(1-\xi)\), where \(\xi\ne1\) is a \(2n\)-th root. Its ideal is supported only over two, since the norm of \(1-\xi\) in its cyclotomic field is a power of two. Neither \((f)\) nor \((\bar f)\) divides this numerator: both are odd nonunit ideals, as shown below. An integral quotient leaving the grade-\(66\) orbit must therefore cost at least \(67\). This bound is attained by \((g-Xg)/g^2=1\). The downward return is also explicit: \(1-X=g\) and \(g+X^3=f\). Equivalently \(f-g=X^3\) escapes to grade \(67\).

The same two-root argument gives the sharp first escape when both parents come from the orbit of \(f\). Every nonzero numerator then generates \((f)\) times a dyadically supported ideal, so coprimality below excludes the other shortest orbit. The quotient \((f-Xf)/f=g\) attains \(66\). Conjugation gives the companion assertion for \(\bar f\).

The restriction to roots in these single-orbit assertions matters. For example \(u=1+\sqrt2\) is a nontorsion algebraic unit. Take any positive \(k\) with \(u^k=1\bmod(f)\), which exists in the finite residue unit group. Then \(g-u^kg\) divided by the nonzero integral \(D=g(1-u^k)/f\) gives \(f\). This existence statement uses the target ideal and imposes no height bound on \(u^k\).

## Ideal criterion and three-term search

Write \(f^*=X^3\bar f=1-X^2+X^3\). The identity
\[
                  1=f-(X+1)(f-f^*)=-Xf+f^*+Xf^*
\]
exhibits coprimality and also produces a grade-\(67\) axis as a sum of three first-shell words. For \(x\) a rotation of \(f\), \(c\) a rotation of \(\bar f\), one has \(\mathrm{den}(c/x)=(f)\). Thus any equal-profile quotient with \(ab\ne0\) requires \((f)\mid(\bar a b)\). In particular \(|N(ab)|\ge |N(f)|\). If \(-\rho\) is the real root of \(T^3-T+1\), then \(\rho>1\) satisfies \(\rho^3=\rho+1\), and its other two roots \(\gamma,\bar\gamma\) have modulus \(\rho^{-1/2}\). The resultant with \(T^n+1\) gives
\[
     |N(f)|=(1+\rho^n)|1+\gamma^n|^2
      \ \ge (1+\rho^n)(1-\rho^{-n/2})^2 .
\]
This grows as \(\rho^n\) and exceeds one for the stated degrees. Also \(f(1)=1\) makes \(f\) a unit at the dyadic prime. Even after inverting two, coefficients supported only at that prime cannot produce an equal-profile output from this mixed pair.

For the actual source there is an exact coefficient test if the divisor may be chosen freely. Provided \(ax+bc\ne0\), this numerator admits a shortest quotient by some nonzero \(D\in R\) **if and only if** \(f\mid b\) or \(\bar f\mid a\). Indeed any such quotient is a rotation of \(x\) or \(c\), which by coprimality forces the respective divisibility. Conversely choose \(D=a+bc/x\) or \(D=b+ax/c\), respectively. For a prescribed divisor one must also test its actual quotient.

Three root taps reach a minimum directly from any grade-\(66\) seed \(s\): use
\[
                      \frac{s-Xs+X^3s}{1-X}.
\]
Since \(s\) is a rotation of \(g\), the output is the corresponding rotation of \(f\). Even without the minimizing taps, enumerate \(1\pm X^j\pm X^k\), \(0\le j,k<n\), divide their products with \(s\) by the public \(1-X\), test membership, and compare exact physical costs. Common rotations preserve the ideal and metric. The \(O(n^2)\) trials, with polynomial bit cost per trial, contain a global minimum on this family. From \(f\) itself, three root taps of multiplier \(f^*\) and divisor \(f\) similarly reach the other first-shell orbit. The supplied shell classification certifies these conclusions. On an arbitrary unary source the same scan prices its named seeds and divisor; a proof that the scan contains an optimum, and the cost of obtaining those seeds, have to be supplied. [Related use of phase ideals in orbit isolation](../../PHASE_IDEALS_AND_UNIQUE_ORBIT_SEARCH.md)
