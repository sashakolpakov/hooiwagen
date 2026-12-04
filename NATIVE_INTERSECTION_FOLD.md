# A native conductor fold with a proper intersection

At degree 64 and prime 67073, a finite input search produces 137 native anchors of squared energy six. Two give the same shortest vector of squared energy four on their fixed conductor child. For the displayed involution \(T\), the lattice intersection has index **48,779,777**, and the averaged metric differs from the original coefficient metric even on that intersection. The index and its prime-ideal root can be recovered from the anchors before testing any child word. [General intersection fold](ISOMETRIC_INTERSECTION_FOLD.md) · [Standalone exact replay](experiments/native_intersection_fold.py)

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
