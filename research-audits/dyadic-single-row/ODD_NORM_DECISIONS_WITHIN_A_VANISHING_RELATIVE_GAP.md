# Odd-norm decisions within a factor \(1+O(1/\log n)\) of the first squared length

For every fixed-rank dyadic cyclotomic marked lattice, exact shortest-vector search reduces deterministically to odd-norm threshold decisions on marked lattices in which **both the threshold and the least odd squared norm are within a factor \(1+O(1/\log n)\) of the ordinary first squared norm**. This promise holds for negative queries as well. The target has the original conductor and at most two additional ring tracks. The reduction costs \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\), including all rejected labels and all queries. Here \(\beta\) is the original written bit length. This reduces the domain of the forward decision problem. Its uniform solution at that cost remains open. The starting kernel and the binary reconstruction are given in [the one-extra-track reduction](EXACT_SEARCH_FROM_ODD_NORM_DECISIONS_IN_ONE_ADDITIONAL_TRACK.md).

The earlier near-minimum orbit-parity reduction already excluded short auxiliary words at a split prime and obtained a logarithmically vanishing relative window. Here the protected prime can be acquired deterministically and all its possible first-word values scanned at the same quasipolynomial cost. The test uses odd-norm existence. The additional tracks give an actual near-minimum odd representative on every trial and, if desired, disclose the complete ordinary first shell and an inverse-polynomial two-value gap on bounded-minimum sources. [Earlier split-prime guard and relative window](../../NEAR_MINIMUM_ORBIT_PARITY.md)

## A small split prime with no short auxiliary word

Let \(R=\mathbb Z[X]/(X^n+1)\), for dyadic \(n\ge2\), and let \(q_0\) be its squared coefficient norm. Take any integer \(k\ge3\), eventually \(k=\max(3,\lceil\log_2 n\rceil)\). In \(n^{O(k)}\) deterministic bit time for \(3\le k=O(\log(2n))\), acquire a rational prime \(p\equiv1\pmod{2n}\), of numerical size \(n^{O(k)}\), with this property at *every* root \(a\) of \(X^n+1\pmod p\):

\[
             0\ne t\in R,\quad t(a)=0\pmod p\quad\Longrightarrow\quad q_0(t)\ge k. \tag{1}
\]

Every nonzero word of grade below \(k\) is a sum of at most \(k-1\) signed coefficient axes, since \(\|t\|_1\le q_0(t)\). Enumerating lists of those axes costs at most \((2n+1)^k\). Omit the zero word. A bad prime divides the nonzero integer norm of such a word. Each archimedean conjugate has absolute value at most \(k\), giving at most \(n\log_2 k\) distinct rational prime divisors per word. Consequently the number of bad primes is at most \(M=\lceil (2n+1)^k n\log_2(2k)\rceil\), where rounding up the logarithm first also suffices. Compute the integer norms as determinants and test divisibility, without factoring them.

Take a power of two \(D>M+1\) with \(D\le 2(M+2)\). The \(D\) distinct residue classes \(1+2nj\bmod 2nD\), for \(0\le j<D\), are all coprime to \(2nD\). Linnik's theorem gives a prime in each class of numerical size \((2nD)^{O(1)}\). Deterministic search through the progression, or an increasing sieve, thus finds a good one in the claimed time. The prime depends only on \(n,k\). Find its roots by direct evaluation in the same bound. [Xylouris on the least prime in an arithmetic progression](https://arxiv.org/abs/0906.2749)

Let \(L\) be the source with integral Gram after clearing one common denominator, ordinary dimension \(N=rn\), mark \(J\), unknown squared minimum \(E\), and written basis upper bound \(U\ge E\). The split algebra \(R/pR=\prod_{a}\mathbb F_p\) decomposes \(L/pL\) into \(n\) components of dimension \(r\). These can be computed by kernels and projections of the written \(J\bmod p\): its characteristic polynomial is \((X^n+1)^r\) over the rationals and the factors modulo \(p\) are distinct. Obtain scalar coordinate readings \(\alpha:L\to\mathbb F_p\) with \(\alpha(Jx)=a\alpha(x)\). A shortest vector is ordinarily primitive, hence nonzero modulo \(pL\). At least one of the \(rn\) readings is nonzero on it. Try every such reading and every nonzero value \(b\in\mathbb F_p\). All these choices together cost \(rn(p-1)\), independently of \(E\) and the source height. Different shortest vectors may use different choices.

## The promise on every actual query

At a trial grade \(1\le B\le U\) put \(A=k^2\), let \(W\) be the least positive odd integer **strictly** greater than \(2AB/(k-1)\), and put \(g=2AB+W\). For one pair \(\alpha,b\), possibly with a further binary module reading \(F(x)=d\) from the previous construction, form the sublattice of \(L\oplus R\) given by

\[
       \alpha(x)=b\,t(a)\pmod p,\qquad F(x)=dt\pmod{2^h}.
\]

Omit the binary condition during grade acquisition. Its target \(d\) in later calls may be zero. Equip the kernel with \(2Aq(x)+Wq_0(t)\). Adjoin an orthogonal copy of \(R\) of squared grade \((g+2)q_0(u)\). The lattice and integral form are constructed by modular linear algebra and HNF from the original data in each call. Both congruences commute with the mark. Ask whether an odd squared norm at most \(g\) occurs.

Through the cutoff \(u=0\). If \(x=0,t\ne0\), then \(t(a)=0\) and (1) gives cost at least \(kW>g\). Every odd word through \(g\) therefore has \(x\ne0\) and odd \(q_0(t)\ge1\), so \(q(x)\le B\). Conversely an actual word \(x\) at grade at most \(B\) with the prescribed readings gives \((x,1,0)\). When \(B=E\), equality forces \(q(x)=E\) and \(q_0(t)=1\). Such a \(t\) is a signed power of \(X\). Its inverse rotates \(x\) to a shortest vector having *exactly* the values \(\alpha=b,F=d\). In the initial grade search it is the union over the readings and their values that decides \(E\le B\).

Starting at \(B=1\), advance after a negative union to \(\min(U,B+\max(1,\lfloor B/k\rfloor))\). Stop at the first positive union, then bisect the last bracket. The number of grades tried is \(O(k\log(2U))\). Every tested grade satisfies \(B\le(1+1/k)E\): while increments equal one the first crossing lands at \(E\), and any larger increment starts below \(E\). At \(B=E\) retain one positive \(\alpha,b\) for the digit search. The equality test above works for both children of every prefix, even while all its specified binary digits are zero. Take \(2^h>2\max_i\sqrt{E(G^{-1})_{ii}}\) and recover a full word in \(rnh\) ramified digit decisions as in the starting reduction. Convert to the written coordinates, center and check its original grade.

For each query let \(m\) be its least nonzero squared norm and \(o\) its least odd squared norm. The extra orthogonal track gives \(m\le o\le g+2\) even on an inconsistent address. Every nonzero word either uses that track, has \(x\ne0\), or has only a nonzero \(t\) satisfying (1). Thus \(m\ge\min(2AE,g)\). Since \(W\le 2AB/(k-1)+2\), all calls obey

\[
 \frac{\max(o,g)}{m}\le\max\left(1+\frac2g,\ (1+1/k)(1+1/(k-1))+\frac2{k^2}\right),\qquad \frac{m}{g}\le1+\frac2g.
\]

This also bounds the least odd grade relative to the least nonzero even grade from above, since the latter is at least \(m\). All Gram and query heights have polynomially many original bits plus \(O(k\log(2n))\) bits for \(p\), and the polynomial exponent on original bits is fixed. Larger dimensions and other determinants were permitted in the original odd decision. The near-minimum promise here is additional. For bounded-error decisions, amplify over the full worst-case number of calls.

## Supplying the complete ordinary first shell

There is a variant with one more orthogonal track. For each trial the reduction knows an integer \(L_0\le\min(B,E)\) with \(B\le (1+1/k)L_0\). At the initial trial take \(L_0=1\). After a negative union at grade \(B_0\) use \(L_0=B_0+1\) up to the next upper endpoint. During bisection keep the corresponding lower endpoint, and during reconstruction take \(L_0=E\).

Add an orthogonal cubic track of even weight \(w=2AL_0-2>0\). All previous nonzero words cost strictly more than \(w\), by \(m\ge\min(2AE,g)\). The complete ordinary first shell now consists of the \(2n\) signed coordinate axes on this last track and has the known grade \(w\). The new track only adds even energy, so the odd decision and the least odd grade are unchanged. In every call \((g+2)/w\le1+O(1/k)\) by the bounds on \(B/L_0\), \(W\) and \(A\). The written axis on the odd track has grade \(g+2\). Thus the decision procedure may also be given a near-shortest odd representative. At each reconstruction query the two possible least odd grades are precisely the alternatives \(g\) and \(g+2\), since the source minimum is now known.

The original kernel has a useful further property throughout grade acquisition. A mixed word with \(x\ne0\) and \(q_0(t)\ge2\) through \(g\) would imply
\[
 E\le B-W/(2A)<B(1-1/(k-1))\le (1+1/k)(1-1/(k-1))E<E.
\]
Consequently all odd words through the cutoff have a signed-root auxiliary coordinate. Each individual positive test certifies the named values on an actual source word through \(B\), after rotating it back. Removing the orthogonal tracks leaves only homogeneous words with \(t=0\) and these rotated affine words in the punctured ball.

## A relative decision gap for sources of bounded integral minimum

In particular, suppose the cleared integral source is unimodular. Its minimum \(E\) is at most its ordinary dimension \(N=rn\), by Minkowski applied to a Euclidean cube in an isometric determinant-one presentation. The same construction allows an approximate odd-minimum oracle with a specified inverse-polynomial relative accuracy. Its targets still have general determinant. Here the reduction can supply both the exact ordinary first shell and the only two possibilities for the least odd grade on *every* query.

Take \(k=\max(4,\lceil\log_2 n\rceil)\), \(A=k^2\), and test \(B=1,2,\ldots\) until the first affirmative union, so \(B\le E\) at all times. Set
\[
 W=\text{least odd integer strictly above }2AB/(k-2),\qquad
 g=2AB+W,\qquad d_0=\min(A,\lfloor W/2\rfloor).
\]
Use an orthogonal odd track of weight \(g+2d_0\) and an even track of weight \(2AB-2\). In the kernel, every nonzero word with \(x=0\) costs at least \(kW>g+W\). For any mixed word of odd grade, an original grade above \(B\) adds at least \(2A\) to the candidate \(g\), and auxiliary coefficient grade above one adds at least \(2W\). It follows that the least odd grade is exactly \(g\) on a YES and exactly \(g+2d_0\) on a NO. The even track supplies the complete ordinary first shell at \(2AB-2\), strictly below all other nonzero words. These claims also hold during word reconstruction with \(B=E\).

The two possible odd grades are both within a factor \(1+O(1/k)\) of the written ordinary minimum, since \(2d_0\le W\) and \(W\le2AB/(k-2)+2\). Their *relative separation* is \(2d_0/g=\Omega(1/\max(B,k))\): use \(W>2AB/(k-2)\), \(\lfloor W/2\rfloor\ge W/3\) for \(W\ge3\), and \(g=O(AB)\). For instance a two-sided relative error at most \(d_0/(4g)\) separates the two written possibilities, even if the routine returns a number without a vector. Thus inverse-polynomial relative precision in \(N\) suffices on this promised class. The constant required can be computed from the actual weights. More generally the statement applies with an \(O(E)\)-trial grade loop and a separation of order \(1/\max(E,k)\). The all-input binary-height bound uses the earlier geometric loop.

## What the local forms and the preceding theta coefficients determine

Two trials on the *same* source can have different answers despite identical local marked lattices and identical counts at all grades below \(g\). Use \(q=sq_0\) on \(R\), with \(s\ge1\) integral and \(B=E=s\). Take a good \(p>2n+1\), discarding the smaller primes in the same numerical search, and fix one evaluation site \(a\). Run the two-grade construction with \(\alpha(x)=x(a)\) and no binary constraints. Precisely the \(2n\) values in \(\langle a\rangle\) are attained by a source first. At each of these values the target has exactly \(2n\) words of grade \(g\), one for each signed auxiliary root. At any of the other nonzero values there are none, and the least odd grade is \(g+2d_0\). Taking \(s=n\) realizes relative separation of order \(1/n\) at polynomial numerical source grade. The unscaled example has a unimodular source.

At the prime \(p\), to carry the trial with label \(b\) to that with label \(b'\), multiply the auxiliary coordinate by a unit of \(R\otimes\mathbb Z_p\) whose component at \(a\) is a lift of \(b/b'\), whose component at the distinct conjugate site \(a^{-1}\) is its exact inverse, and whose remaining components are one. Its product with its complex conjugate equals one, so it preserves the cubic form and commutes with the mark. It fixes the source and both optional named tracks. At all other primes and over the reals the anchor congruence imposes no constraint. The targets are thus in the same marked genus, even with the supplied sentinel vectors identified. Through grade \(g-1\) the kernel has only source-only words: a mixed word costs at least \(2AE+W\), and a nonzero pure auxiliary word costs at least \(kW\). The source-only condition is \(\alpha(x)=0\) for every nonzero label. Adding the identical orthogonal tracks preserves equality of the entire theta prefix. This is a limitation on inferring the answer from those data. On the displayed source, exponentiation in the finite field tests membership in \(\langle a\rangle\) directly.

## Cost of scanning all values of an auxiliary reading

Suppose a homomorphism from the auxiliary \(\mathbb Z^n\) to a finite additive group rules out every nonzero kernel word of squared coefficient norm below \(k\). Distinct indicators of \(s=\lfloor(k-1)/2\rfloor\) positions have distinct images, as long as \(s\le n\), since a nonzero difference costs at most \(2s\). The image therefore has size at least \(\binom ns\). Applying this also at smaller \(s\) shows that a scan of at most \(\exp(O(\log^2 n))\) image values can guard only \(k=O(\log n)\). This counts labels in this construction. Methods acquiring just an occupied value, or using joint arithmetic across values, have different costs.

## Finite check

Take \(n=4,k=5\) and the marked source \(R\) with \(q(x)=2q_0(x)+q_0((1+X)x)\). The source minimum is four. A source axis costs four, and a non-axis has coefficient norm at least two, with the last term strictly positive. All four sites of \(p=17\), with roots \(2,8,9,15\), avoided all 88 nonzero auxiliary words of coefficient grade below five. Exhaustive enumeration checked each of the 64 nonzero anchor choices at each trial \(B=1,2,3,4\). The numbers of positive queries were respectively 0, 0, 0 and 32. Each negative query had least odd grade \(g+2\). On every call the optional even track had exactly eight ordinary firsts. For completeness through \(g+2\), the actual kernels need only source grades at most six and auxiliary coefficient grades at most six in these fixtures, by the positive weights. The axes on the added tracks were handled directly.

For the two-value weights on the same degree-four source, the pairs of possible odd grades at the four trials were \((67,83),(135,169),(201,251),(267,317)\). A second enumeration of all 256 anchor queries gave the lower alternative at 32 labels of the last trial and the higher alternative on every other call.
