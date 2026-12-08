# A polynomial label can miss the first shell at every proper divisor

Alexander Kolpakov

Take the Gaussian integer lattice \(L=\mathbb Z[i]\) with its coefficient norm, and the pencil \(F_t=t+i\). For every positive even \(t\ge2\), set \(Q=t^2+1\). The cyclic cube generator is \(u=(t,-1)\bmod Q\), since \(QF_t^{-1}=t-i\). The true source word \(1\) has the **constant label polynomial** \(k(t)=1\). Multiplication by a Gaussian unit gives the four global shortest words. This is a legal specialization of the [same-rank cyclic construction](SAME_RANK_CYCLIC_CUBE.md) with \(d=1\), \(W=i\), and the local basis \(i\). The parameters below permit \(t=0\bmod 24\).

**Theorem.** Fix integers \(K,h\ge1\). There are a computable progression and a positive-lower-density set of positive integers \(t\) in it such that \(Q\) has at least \(h\) different prime factors, each prime divisor of \(Q\) exceeds \(4K\), and the following holds simultaneously for **every** divisor \(1<q<Q\). Reduce the given generator \(u\) and the global labels modulo \(q\), with the local cost equal to the squared length of the centered representative in \(\mathbb Z^2\). Every global winner has local cost greater than \(K\) times the local minimum. At least
\[
       \#\{0\ne v\in\mathbb Z[i]: |v|^2\le K\}=\Omega(K)
\]
different unit labels at \(q\) have strictly smaller cost. The conclusion includes composite divisors, prime powers, and choices of divisors made after reading \(t\) and \(Q\).

## What local survival requires

For \(q\mid Q\), the inverse image of the cyclic line \((t,-1)\mathbb Z\bmod q\) is an index-\(q\) Gaussian ideal \(I_q\). Its index follows from the second coordinate, and stability under \(i\) follows from \(t^2=-1\bmod q\). As \(\mathbb Z[i]\) is a PID, \(I_q=\gamma_q\mathbb Z[i]\) with \(|\gamma_q|^2=q\). Thus its minimum is \(q\). At the full modulus it is \((t-i)\mathbb Z[i]\), with squared minimum \(Q\). For each of the four global winning labels the local centered energy equals \(a^2+1\), where \(a=|[t]_q|\) and \([\,\cdot\,]_q\) is the least absolute residue. This follows from the signed rotation taking \(u\) to \((1,t)\). Also \(a\ge1\), because \((t,q)=1\).

A local cost at most \(Kq\) therefore requires
\[
                   a^2+1=bq,\qquad 1\le b\le K,\qquad
                   t=\pm a\bmod q .                                      \tag{1}
\]
If \(Q\) is \(4K\)-rough, \(q<Q\), and \(a=t\), the first equality would give \(Q/q=b\le K\), which is impossible. Otherwise \(a<t\), so the last congruence gives \(q\le t+a\le2t\), and hence \(a\le\sqrt{2Kt}\). This bound is important when sieving (1). The full modulus with \(a=t\) succeeds for every \(t\).

## An arithmetic progression and a summable tail

Choose \(h\) distinct primes \(p_1,\ldots,p_h> \max(4K,3)\), all \(1\bmod4\), such that for their squarefree product \(P\)
\[
     bd-1\text{ is not a square whenever }1<d\mid P,\quad 1\le b\le K.
                                                                         \tag{2}
\]
For the induction, after a product \(P'\) is selected, exclude primes \(p\) satisfying \(bd'p-1=a^2\) for some \(d'\mid P'\) and \(1\le b\le K\). For fixed \(b,d'\) the sum of reciprocals of these primes is at most \(\sum_{a\ge0}bd'/(a^2+1)\). The full finite union has convergent reciprocal sum, whereas the primes \(1\bmod4\) have divergent reciprocal sum by Dirichlet's theorem. This supplies a new prime at each step, and a primality scan with square tests is a terminating construction. Equivalently, the fixed-modulus prime number theorem gives \(\gg X/\log X\) choices to start with in \([X,2X]\), against \(O_{K,P'}(\sqrt X)\) exclusions.

At each \(p_i\), prescribe \(t\bmod p_i^2\) to make \(v_{p_i}(t^2+1)=1\). A square root of \(-1\bmod p_i\) exists, and just one of its \(p_i\) lifts is a root modulo \(p_i^2\). Let
\[
                  A=\lceil 16 P^2(K+1)^2\rceil .
\]
Let \(N_0\) be \(24(4K)!\) multiplied by the largest divisor of each \(a^2+1\), \(1\le a\le A\), coprime to \(P\). Prescribe \(t=0\bmod N_0\). The prescriptions are compatible by CRT and define a progression of modulus \(N=N_0P^2\). On it \(Q\) is \(4K\)-rough and each \(p_i\) divides \(Q\) exactly once. For sufficiently large \(t\), \(Q>P\), so there is at least one nontrivial proper divisor even when \(h=1\).

If (1) held with \(a\le A\), \(q\) could have no prime factor outside \(P\), since such a prime would divide \(N_0\), \(t\), and \(Q\). It would therefore be a squarefree divisor of \(P\), contrary to (2). This removes every small \(a\).

For \(t\in[T,2T]\) in the progression, a surviving pair in (1) with \(a>A\) must have \(a\le2\sqrt{KT}\). For each \(a,b\) test that \(q=(a^2+1)/b\) is integral and bigger than one. If \(q\) shares a prime with \(N_0\), (1) is incompatible, since \(\gcd(a,q)=1\). Otherwise \(\gcd(q,N)\le P^2\). Each compatible sign restricts the progression parameter to one residue class modulo \(q/\gcd(q,N)\). Summing its main density over the two choices gives at most
\[
     2P^2\sum_{a>A}\sum_{b=1}^K\frac{b}{a^2+1}
         \le \frac{P^2K(K+1)}{A}\le\frac1{16}.
\]
The endpoint errors in the count are \(O(K\sqrt{KT})\), one constant per pair. Relative to the \(T/N+O(1)\) progression points this is \(o(1)\) for fixed \(K,h\). At least \(15/16-o(1)\) of the progression in each sufficiently large dyadic interval thus has the stated property. Applying the same estimate on \([1,T]\) gives a positive lower natural density among all integers. The proof uses no assertion about primes of the form \(a^2+1\).

For such a \(t\), every nonzero Gaussian word \(\gamma_qv\) through \(Kq\) gives a distinct centered residue, since \(2\sqrt{Kq}<q\). Its label is a unit modulo \(q\). Indeed \(\gamma_q\notin p\mathbb Z[i]\) for \(p\mid q\), since \(I_q\) contains \(t-i\). Also \(v\) is invertible modulo \(p\) since \(0<|v|^2\le K<p\). If \(p\) divided the label, both coefficients of \(\gamma_qv\) would vanish modulo \(p\), a contradiction. All these labels are strictly cheaper than any true winner by (1). Restricting the local optimizer to unit labels has no effect on the exclusion.

## Full specializations at other parameter values

There is a separate issue when the proposed auxiliary computations use **complete** quotients at other pencil parameters. For dyadic \(n\ge4\) set \(R=\mathbb Z[\zeta_{2n}]\), use the coefficient cube \(L=R\), and put \(u=\zeta_{2n}(1+\sqrt2)\). This is a nontorsion unit generating the whole field. Indeed equality with a conjugate first fixes \(\sqrt2\) by comparing absolute values, and then fixes \(\zeta_{2n}\). Let \(H=(2n)![R:\mathbb Z[u]]\), take \(M\) an arbitrarily high power of \(H\), and set \(W=1+Mu\). The ordinary word \(W\) is primitive: its \(\zeta\)-coefficient is \(M\), and its constant coefficient is \(1\) for \(n\ge8\) or \(1+M\) for \(n=4\). It can be first in a written basis of \(R\). It gives a local basis at the initial exceptional primes and is an ordinary cyclic operator with cyclic vector \(1\).

If \(|t+1|\le M/32\), every complex value of \(F_t/(Mu)=1+(t+1)/(Mu)\) is within \(1/(32(\sqrt2-1))<0.08\) of 1. The comparison interval for squared energy 1 in \(q_0(x/u)\) lies strictly below that for energy 2, since \((1+0.08)^2<2(1-0.08)^2\). Invariance under \(\zeta_{2n}\) keeps the single orbit tied. Hence the full specialized minimizers, mapped back to \(L\), are precisely \(u\) times the roots of unity, while the original minimizers are the roots themselves. The ordinary Krylov determinant of \(W\) is \(M^{n(n-1)/2}[R:\mathbb Z[u]]\) in absolute value. For all multiples \(t\) of \(H\), the norm of \(t+W\) is coprime to every exceptional prime, so the complete quotient is cyclic with generator 1. There are arbitrarily many such specializations in the displayed interval.

For every real \(t\), even outside this interval, all conjugates of \(u\) have imaginary part of absolute value at least \((\sqrt2-1)\sin(\pi/n)\). Therefore
\[
       |N(t+W)|\ \ge\ [M(\sqrt2-1)\sin(\pi/n)]^n
\]
where the left denotes the absolute product of the conjugate affine factors. Small parameter values need not yield small numerical modulus. The sufficiently large near-scalar specializations of the compiler still transfer the original minimum.

These results test local pruning using the ordinary centered metric at the written generator. Renormalizing a generator and its labels together preserves the energy of each candidate. A method using several evaluations jointly can retain a label that is expensive at every individual evaluation. Determining which labels to retain this way from the full Gram remains open.
