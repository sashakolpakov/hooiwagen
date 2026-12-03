# Recovering a reflection from the phase of a relative product

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge4\), and let \(s\) be an odd power of \(\zeta\mapsto\zeta^5\). Put \(t=s\circ\bar{\phantom{x}}\). Its fixed field is \(E=\mathbb Q(\sqrt{-2})\). Indeed \(t\) has order \(n/2\): an even power reduces to the same power of \(s\), and an odd one cannot be trivial since conjugation acts nontrivially on \(i\). On \(\zeta_8\) it acts by the exponent \(3\bmod 8\), fixing \(\zeta_8+\zeta_8^3=\sqrt{-2}\). Write \(H\) for absolute multiplicative Weil height. Supply an explicit \(v\in K^*\) and an integer \(H_0\ge1\).

**Theorem.** All \(h\in K\) satisfying
\[
             h\bar h=1,\qquad H(h)\le H_0,\qquad h\,s(h)=v
\]
can be listed in time polynomial in \(n,H_0\), the input bit length. The first construction uses bounded-error quantum integer factoring. The final section gives a deterministic classical implementation. In particular a phase of \(x\,s(x)\) determines a polynomial-size list of phases of \(x\) when \(H(x/\bar x)\) is polynomial.

Require \(v\bar v=1\). Solve the homogeneous rational system \(t(d)=\bar v d\). For a true \(h\), \(s(\bar h)=1/s(h)=h/v\), so it solves the system. If there is a nonzero solution \(d\), all solutions form \(dE\), since their ratios are fixed by \(t\). Take any nonzero rational-basis solution. Its bit length is polynomial by elimination. Its Weil height can be large, so searching for \(h/d\) immediately could exceed the claimed time.

### Normalizing the imaginary quadratic line

Set \(M(y)=\prod_{\mathfrak P}(N\mathfrak P)^{|v_{\mathfrak P}(y)|}\). For unitary \(h\) the numerator and denominator ideals have equal norm, all complex magnitudes are one, and \(M(h)=H(h)^{2n}\). To minimize \(M(de)\) over scalings from \(E\), at each \(\mathfrak q\) of \(E\) choose an integer \(k\) minimizing
\[
 \sum_{\mathfrak P\mid\mathfrak q} f(\mathfrak P/\mathfrak q)
             |v_{\mathfrak P}(d)+e(\mathfrak P/\mathfrak q)k|.
\]
The two neighboring integers of a weighted median of the targets \(-v_{\mathfrak P}(d)/e(\mathfrak P/\mathfrak q)\) suffice, with weights \(ef\), by convexity. Factor the numerator and denominator ideals of the explicitly written \(d\), including valuation-zero places in each affected fiber. Other primes take \(k=0\). Integer factoring, polynomial factoring over finite fields and power-basis ideal arithmetic handle odd primes; the dyadic prime is unique.

These integers specify a principal fractional ideal \(D\) of \(E\). The ring \(\mathbb Z[\sqrt{-2}]\) is norm-Euclidean: rounding the two rational coordinates gives a residual with norm at most \(1/4+2/4=3/4\). A shortest nonzero element in the positive binary norm \(x\bar x\) on \(D\) generates it, since any generator has norm \(ND\) and nonzero integral multiples have norm at least this large. Thus exact binary Gauss reduction computes a generator \(e\) in polynomial bit time, including for fractional \(D\). With \(d'=de\), reject if \(M(d')>H_0^{2n}\), since this is minimal on the line.

Because \(v\bar v=1\), \(d'\bar d'\) is fixed by \(t\) and is real, so belongs to \(\mathbb Q_{>0}\). All archimedean magnitudes of \(d'\) are equal. If \(P,Q\) are the norms of its coprime numerator and denominator ideals, then \(H(d')^n=\max(P,Q)\le P Q=M(d')\). Hence \(H(d')\le H_0^2\).

For every desired \(h\), the multiplier \(h/d'\in E\) has height at most \(H_0^3\). Enumerate integer minimal-polynomial candidates of degree at most two and coefficients at most \((2H_0^3)^2\) in magnitude, using the elementary-symmetric-function bound on Mahler measure. Factor them over the fixed field \(E\); for every root \(t\), test \(h=td'\) in the original equations. For a unitary candidate the height test is the exact integer comparison \(M(h)\le H_0^{2n}\). Remove duplicates. The same cost bounds hold on inconsistent data.

### Acquiring product phases from input vectors

For an original shortest word \(f\), normalize \(x=f/a\) by a short input anchor \(a\). Then \(H(x)^2\le n+G\), \(H(x\,s(x))\le n+G\), and \(H_0=\lceil n+G\rceil\) suffices. Apply the bounded rational-kernel phase search to \(x\,s(x)\), using \((n+G)^2\) as the bound on its phase height. If an input space contains \(g\) with \((g/(x\,s(x)))\) conjugation-stable, the list contains the desired \(v\). The small unmatched-ideal correction also applies. Try every odd power \(s\) for a factor of at most \(n\). Run the quadratic-line procedure on each candidate and multiply each recovered \(h\) by \(a/\bar a\) to obtain a physical reflection. The same argument applies in the packed CM representation at a real edge, with the height bound of that representation. Degree two is a terminal case.

This gives an alternative coverage condition at each edge. A sparse guide for the product can select the original reflection while leaving the word itself unknown. Establishing either type of coverage uniformly remains open. [Reflection selector and total cost through the tower](CM_REFLECTION_TARGETS.md)

### Classical normalization without factoring

The local medians can be computed together with bounded-error classical polynomial bit cost. Take the power basis \(1,\zeta,\ldots,\zeta^{D-1}\) of \(O_K\) over \(O_E\), \(D=n/2\). It is a basis since \(O_E[\zeta]=O_K\) and the relative minimal polynomial is monic integral of degree \(D\). Clear a positive integer denominator \(c\) from multiplication by \(d\) in this basis to obtain an integral nonsingular matrix \(A\). In its Smith diagonal ordered by divisibility let \(a_j\) be the \(j\)-th invariant factor. For \(j=\lceil D/2\rceil\), \(c/a_j\) is a simultaneous median correction. Indeed at \(\mathfrak q\) the contribution to \(\log M(de)/\log N\mathfrak q\) from places over \(\mathfrak q\) is the sum of the local lengths of the sum \(O_K+deO_K\) modulo each of the two lattices. By local Smith form this equals
\[
               \sum_{l=1}^D |v_{\mathfrak q}(a_l/c)+v_{\mathfrak q}(e)|.
\]
This also holds at the dyadic prime.

For \(l=j,j-1\) compute the gcd of the \(l\)-minors, taking the zeroth gcd as 1. Start with one nonzero \(l\)-minor \(z_0\) found by elimination. Add samples \(\det(UAV)\) to the Euclidean gcd, using independent matrices \(U,V\) of sizes \(l\times D,D\times l\). Every determinant belongs to the ideal of minors by Cauchy–Binet. In local Smith coordinates at \(\mathfrak q\mid z_0\), the first \(l\) rows of transformed uniform \(V\) are invertible modulo \(\mathfrak q\) with probability at least \(1/4\), since \(\prod_{i=1}^l(1-2^{-i})\ge(1/2)(3/4)(1-\sum_{i\ge3}2^{-i})>1/4\). On this event \(AV\) attains the original minimum minor valuation. Conditionally, using local Smith coordinates of this rectangular matrix, independent uniform \(U\) retains that valuation with probability at least \(1/4\) again.

Sample each integer coefficient of each entry from a power-of-two interval of length at least \(1000(D+1)^2(1+|N z_0|)\). For each rational prime under a \(\mathfrak q\mid z_0\), reducing those coefficients modulo the prime gives total variation at most \(1/100\) from the joint uniform law, by summing the per-coefficient errors. Passing to \(O_E/\mathfrak q\) preserves the bound. Thus each prime attains its correct valuation in a sample with probability at least \(1/20\). There are at most \(\log_2|N z_0|\) relevant primes. Take \(O(\log((2+\log |N z_0|)/\varepsilon))\) independent samples and apply a union bound. A unit \(z_0\) gives the exact gcd immediately. The ratio of the two determinantal divisors generates \((a_j)\); reject a failed divisibility test. All sampled determinants have polynomial bit size. The Euclidean gcd costs polynomial bit work by the \(3/4\) norm contraction. Evaluate \(M(y)\) as the product of \([O_K+yO_K:O_K]\) and \([O_K+yO_K:yO_K]\) by ordinary integer HNF. Exact final tests ensure soundness; divide the completeness-error budget between the two gcd computations. This gives a randomized classical alternative for the product inversion itself.

One can make normalization deterministic. For rational primes \(p>D^2\), take every pair \(U=W(t),V=W(u)^\mathsf{T}\) with \(0\le t,u\le D^2\), where \(W(t)_{k,i}=(d/dt)^k t^i\), \(0\le k<l,\ 0\le i<D\). For a \(D\times l\) matrix of rank \(l\) over a residue field of characteristic \(p>D^2\), the determinant after left multiplication by \(W(t)\) is a nonzero polynomial of degree below \(D^2\). It is the Wronskian of \(l\) independent polynomials of degree below \(D\). Choose a basis with distinct leading degrees; the leading coefficient determinant of their derivatives is a nonzero Vandermonde on those degrees since \(p>D\). One of the indicated integers therefore preserves rank. Apply this fact first to the transpose of the top \(l\) rows of the local change of basis for \(V\), then to the first \(l\) columns of the change of basis for \(U\) after forming \(AV\). The sampled gcd consequently has the exact valuation at every prime over \(p>D^2\).

Enumerate the rational primes \(p\le D^2\) and their at most two factors \(\mathfrak q\) in \(O_E\) by direct quadratic arithmetic. For each compute by integer HNF
\[
 L(t)=\log_{N\mathfrak q}[O_E^D:A O_E^D+\mathfrak q^t O_E^D]
       =\sum_i\min(t,v_{\mathfrak q}(a_i)).
\]
Successive differences give the number of invariant-factor valuations at least \(t\). Stop at \(1+\lceil\log_2|N\det A|\rceil\). Correct the small-prime exponents in each sampled gcd to the sum of the first \(l\) valuations. This computes both determinantal ideals in polynomial bit time, taking the zeroth ideal to be the unit ideal. Sampling uses \(O(D^4)\) ordinary determinants. Roots in \(E\) of rational polynomials of degree at most two can be found by integer square tests. Thus inversion of an explicit product phase admits deterministic classical polynomial time; short-anchor preparation still uses its stated quantum subroutine.
