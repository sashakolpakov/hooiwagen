# A native conductor fold with a proper intersection

At degree 64 and prime 67073, a finite input search produces 137 native anchors of squared energy six. Two give the same shortest vector of squared energy four on their fixed conductor child. For the displayed involution \(T\), the lattice intersection has index **48,779,777**, and the averaged metric differs from the original coefficient metric even on that intersection. The index and its prime-ideal root can be recovered from the anchors before testing any child word. [General intersection fold](ISOMETRIC_INTERSECTION_FOLD.md) · [Standalone exact replay](../code/experiments/native_intersection_fold.py)

## Search from the native row

Let \(K=\mathbb Q(X)\), \(X=\zeta_{128}\), \(Y=X^2\), \(F=\mathbb Q(Y)\), \(R=\mathbb Z[X]\), and \(\sigma X=-X\). Use the ordinary squared coefficient norm \(q\). The original ideal \(P\) consists of integral polynomials vanishing at \(\omega=1266\bmod p\), where \(p=67073\). For each \(1\le d\le16\) search

\[
                  v=A(Y)+X(1-Y^d),\qquad q(A)=4 .
\]

Compute the 16 required residues of \(A\) in advance. A single pass visits \(64+16\binom{32}{4}=575424\) even-coordinate words, consisting of one digit \(\pm2\) or four digits \(\pm1\). Dictionary lookups retain 137 native anchors. Every anchor costs six.

For each retained anchor first compute its absolute norm by a resultant, remove the entire power of two, and divide by \(p\) once. In 43 cases the residual is a prime \(Q\ne p\). The gcd of \(v\) with \(X^{64}+1\) modulo \(Q\) gives its unique root \(\beta\). There are 42 distinct residual primes. The only repeated pair \((Q,\beta)\) is \((48779777,27635174)\), attained at \(d=9,10\). This first pass costs 137 norm calculations and primality checks, followed by 43 polynomial gcds. It uses no shortest word and no supplied list of foreign factors.

The replay then checks **all 137** divisions \(v/(1-Y^d)\) for integrality, original membership and energy at most four. Exactly two succeed, at the two exponents above, returning the same word

\[
                        f=X-Y^2-Y^{12}-Y^{21}.
\]

Independent enumeration of the signed words supported on one, two or three distinct sites gives zero native words at each of energies one, two and three. These are all nonzero words below four. This certifies the original minimum.

## The induced symmetry

At \(d=9\) the anchor is \(v=X^{60}-X^{24}+X^{22}-X^{19}-X^4+X=(1-Y^9)f\). Put \(c=v/\sigma v\), \(T=c\sigma\) and \(M=P\cap TP\). Then \(T^2=1\), the fixed rational line is \(vF\), and \(Tf=f\). Direct field arithmetic gives

\[
 \operatorname{den}(c)=3271805982721=pQ,\qquad
 \operatorname{den}(T(p))=Q,\qquad
 q(c)=\frac{35827749491871}{3271805982721}\ne1 .
\]

Here the denominator is the least positive common denominator of all power-basis coefficients. Since \(p\in P\) and \(T(p)\) is nonintegral, \(p\notin M\).

For the exact index, the anchor has \(|Nv|=8pQ\). Its \(Q\)-gcd is \(X+21144603\), giving precisely \(\beta=27635174\bmod Q\). With \(\pi=1-X\) and \(\mathfrak q=(Q,X-\beta)\) this proves \((v)=(\pi)^3P\mathfrak q\): the dyadic prime is unique, and each listed odd prime contributes once. The conjugate \(\sigma\mathfrak q\) has the distinct root \(-\beta\). Therefore

\[
             TP=(c)\sigma P=P\mathfrak q/(\sigma\mathfrak q),
             \qquad M=P\mathfrak q,\qquad [P:M]=Q .
\]

Both \(pQ\) and \(T(pQ)\) belong to \(M\), and \(q(T(pQ))/q(pQ)=q(c)\). This verifies the metric change on the actual restricted lattice. The averaged metric \(q'(z)=(q(z)+q(Tz))/2\) is \(T\)-invariant on \(M\). Both entries in this average cost at least four for nonzero \(z\in M\). At \(f\) the average equals four. Thus the fixed child \(P\cap vF\) attains the true original minimum.

This is a previously studied native input. The anchor family, energy bound and repeated-prime comparison were chosen during exploration. The replay runs the whole specified family without a supplied witness. On this input the explicit divisions already read the child word, so the example establishes simultaneous lattice restriction and metric symmetrization without establishing an asymptotic speedup or uniform coverage.

## Eight held-out primes

Before viewing the outcomes, we fixed the next eight primes \(p\equiv1\bmod128\) above 67073 and took the smallest positive root \(\omega\) of order 128 at each one. For every input the search used the same 575,424 even words, \(1\le d\le16\), the same repeated \((Q,\beta)\) rule and the same energy-four cap. Every retained anchor was also divided to check whether the repeated-key rule lost a solution. A separate signed-support count over the original 64 coordinates certifies energies one through five. [Held-out replay](../code/experiments/native_intersection_holdout.py)

| \(p\) | \(\omega\) | Anchors | Repeated keys | Anchors on repeated keys | Successful divisions, repeated / all | Words at energy 4 | Exact minimum |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 68737 | 1846 | 123 | 2 | 6 | 2 / 2 | 128 | 4 |
| 68993 | 1133 | 146 | 2 | 4 | 0 / 0 | 0 | 5 |
| 69761 | 2815 | 120 | 0 | 0 | 0 / 0 | 0 | 5 |
| 70529 | 1003 | 120 | 2 | 4 | 0 / 0 | 128 | 4 |
| 70657 | 315 | 129 | 0 | 0 | 0 / 0 | 0 | 5 |
| 70913 | 376 | 127 | 1 | 2 | 0 / 0 | 128 | 4 |
| 71809 | 357 | 125 | 2 | 6 | 0 / 0 | 128 | 4 |
| 72577 | 53 | 139 | 3 | 6 | 0 / 0 | 0 | 5 |

The selector found a minimum on **one of the four** inputs with a word through the cap. The two successful divisions at 68737 give the same normalized word. All three eligible misses persisted when every anchor was tried. The energy-four words at 70529 and 71809 split as \(2+2\) between even and odd coordinates, whereas division by \(1-Y^d\) fixes the odd part to \(X\). At 70913 the minima do have the \(1+3\) split seen at 68737, yet the fixed template still misses the entire shell. The other four inputs have minimum five, outside the stated budget.

These misses concern the explicit divisions. Pricing the entire saturated \(F\)-line of every anchor succeeds at 70529 and 71809. At 70913 all those lines miss, and intersecting the two sublines defined by a pair of anchors supplies a new minimizing line. A further eight-prime panel tests this refined rule. [Two-anchor construction and full results](TWO_ANCHOR_SUBLINE_RENEWAL.md)
