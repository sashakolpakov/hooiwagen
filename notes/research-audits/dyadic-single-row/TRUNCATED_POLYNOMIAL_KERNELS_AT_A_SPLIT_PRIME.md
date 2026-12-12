# Common factors of short truncated polynomials at a split prime

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) a power of two. A completely split prime \(p\) and a primitive \(2n\)-th root \(a\) modulo \(p\) specify \(P=(p,X-a)\). Write \(q_0\) for squared coefficient norm, \(\mu(P)\) for the positive minimum, and \(\pi=1-X\). The affine pole consists of integral \(z\) with \(\pi z-1\in P\). The discussion in exchange 299 supplied the short-prefix construction and the shifted-dimension argument for a single irreducible factor. Taking the common polynomial gcd gives the following alternative from the written prime alone. One branch prices every word through an original cutoff even for an exponentially large cofactor. A prime count describes the limit of acquisition. [Fixed affine pole](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md) · [Original coefficient windows](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md)

## The truncated kernel

For \(0\le m\le n-2\), compute the coefficient lattice of the integral polynomials \(F\) of degree at most \(m\) satisfying \(F(a)=0\bmod p\). LLL-reduce a basis and retain its prefix through the last Gram–Schmidt length at most the chosen threshold \(H_0\), with an empty prefix if no length qualifies. Its rational span \(W\) contains every kernel polynomial of length at most \(H_0\), by the last nonzero basis coordinate. Write \(r=\dim W\). The retained basis has lengths at most \(2^{O(n)}H_0\) by the LLL inequalities and size reduction. Take an explicit rational upper bound \(H\) on its lengths.

For \(r>0\) take the primitive polynomial gcd \(g\in\mathbb Z[X]\) of the retained basis over \(\mathbb Q[X]\). Gauss's lemma makes all quotients by \(g\) integral. Let \(W'=W/g\), and let \(d\) be the maximum degree of its members. An integral factor with integral complementary factor of a nonzero polynomial \(F\) has coefficient length at most \(2^{\deg F}\|F\|_2\). Indeed its coefficient sum in absolute value is bounded by \(2^{\deg F}\) times its Mahler measure, the complementary nonzero integral factor has measure at least one, and \(M(F)\le\|F\|_2\). Thus \(H'=2^mH\) bounds the quotient basis lengths. [Factor bounds in \(\mathbb Z[X]\)](https://arxiv.org/abs/0904.3057)

If \(g(a)\ne0\bmod p\) and \((H')^{n-1}<p\), then
\[
                              r\le 2d-n+2.
\]
To prove this, choose a quotient basis member \(U\) of degree \(d\). The image of \(W'\) modulo \(U\) has dimension \(r-1\). For each successive shift, add the images of \(X^jW'\). A plateau makes the accumulated subspace stable under multiplication by \(X\), hence an ideal of \(\mathbb Q[X]/U\). It then equals the whole ring since the quotient basis has gcd one. At most \(d-r+1\) shifts past the initial span suffice. This also applies for constant \(U\), with zero-dimensional quotient. If \(r\ge2d-n+3\), the \(n-2-d\) available shifts fill that quotient, and the shifts of \(U\) itself span its multiples through degree \(n-2\). Thus the shifted basis supplies \(n-1\) independent integral columns of length at most \(H'\), all evaluating to zero at \(a\bmod p\), with no polynomial wraparound. Their determinant in \(n-1\) coordinates is divisible by \(p\) because evaluation modulo \(p\) has rank one. Hadamard gives a strictly smaller absolute determinant, a contradiction.

At \(m=n/2+j\) a nonvanishing gcd leaves \(r\le2j+2\). A larger nonempty prefix under the tall-prime bound has a gcd vanishing at \(a\). All prefixes, gcds and determinant comparisons cost polynomial bit time in \(n,\log p\) and the written bounds. The result covers reducible gcds.

## Decoding through an acquired cofactor

Suppose \(g(a)=0\bmod p\). Its image in \(R\) is nonzero because \(\deg g<n\). Put
\[
 B=q_0(g),\qquad J=(g)/P,\qquad M=NJ=|N_{K/\mathbb Q}g|/p,\qquad
 D_g=\min_\sigma|\sigma(g)|^2 .
\]
Here \(J\) is integral. Test a rational bound \(C\ge1\) for
\[
                  C D_g\ge(2\sqrt B+1)^2,\qquad
                  4C\log_2 M<n .                                      \tag{1}
\]
For a strict-quasipolynomial schedule one can try all \(C=j/n\) with \(1\le C\le c\log(2n)\) for a fixed constant \(c\). Check the first inequality by exact real algebraic comparison at all embeddings. The second is the integer comparison \(M^{4j}<2^{n^2}\). Field norms, comparisons, rejected prefixes and rejected cofactor tests all have polynomial bit cost on this schedule.

Any pole word through \(B\) has \(f=\pi z-1\in P\) with \(\|f\|_2\le2\sqrt B+1\). Any homogeneous word \(f\in P\) through \(B\) obeys the same bound. Consequently \(w=f/g\in J^{-1}\) has \(q_0(w)\le C\). Its denominator ideal contains \(J\). Condition (1) and the sharp dyadic denominator bound imply \(w\in R\), for a nonintegral word through \(C\) would require denominator norm at least \(2^{n/(4C)}\). This uses only \(M\). [Denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

Enumerate the integral coefficient words \(w\) through \(C\), of which there are \(n^{O(C)}\) in this range. Try \(gw\ne0\) in the homogeneous problem and \(z=(1+gw)/\pi\) in the affine problem, testing integrality, the supplied congruence and the exact grade through \(B\). This recovers every raw tie through \(B\). Since \(g\) is a homogeneous incumbent, every pole word strictly beating the homogeneous minimum is included. Conversion of a compiled cutoff and its ties back to an earlier Gram uses the original flag's established gap and physical repricing. The algorithm spends \(2^{O(\log^2 n)}\operatorname{poly}(\log p)\) bit operations when the chosen \(H_0\) also has polynomial written length in the input. [Flag and cutoff transfer](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md) · [Other near-flat cofactor tests](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md)

At a tall prime and with \(B/D_g\) sufficiently close to one, (1) allows \(\log_2 M<(1/16-\epsilon)n\) for any fixed \(0<\epsilon<1/16\) and large enough \(n\). Conversely suppose \(B/D_g\le C_0\) is bounded and \(\mu(P)/p^{2/n}\ge c_0 n\). Then \(M^{2/n}\ge D_g/p^{2/n}\ge c_0 n/C_0\), so (1) fails at large \(n\). The gate alone supplies no high-normalized-minimum flag.

For a finite check take \(n=4,p=65537,a=16,m=1,H_0=17\). Two-dimensional Gauss reduction retains the single direction \(g=16-X\). Here \(Ng=p\), \(B=257\), \(D_g=257-16\sqrt2\), and (1) passes with \(C=5\). Enumeration in the original coordinates \([-16,16]^4\) through grade \(257\) gives eight homogeneous minima at \(257\). The unique affine minimum has coordinates \((-8,-7,-7,-7)\), residue \(34953\), and grade \(211\). Thus the recovered pole strictly improves the homogeneous minimum.

## Why sufficiently tall random charts lose all proper factors

Suppose \(p\in[T,2T]\) and its sampler assigns any one rational prime probability at most \(A\log(T)/T\). Include the sum over sites if the available bound is per prime ideal. Fix \(C_n=2^{O(n)}\sqrt n\), with its constant chosen to include the desired LLL and factor bounds. When \(T>C_n^n\), every nonzero integral polynomial \(V\) of degree \(\le n-2\) and length at most \(C_n T^{1/n}\) has
\[
              0<|N_{K/\mathbb Q}V|\le C_n^nT<T^2.
\]
This follows from AM–GM and normalized Parseval. At most one rational prime in the interval can divide this norm. There are at most \((3C_n)^{n-1}T^{1-1/n}\) such coefficient vectors. The probability that even one vanishes at the sampled site is therefore at most
\[
                    A(3C_n)^{n-1}(\log T)\,T^{-1/n}.
\]
For a given source and failure bound \(\epsilon\), choose \((\log T)/n>\log(A/\epsilon)+(n-1)\log(3C_n)+\log\log T\). A polynomial bit height suffices when \(\log A\) and \(\log(1/\epsilon)\) have polynomial bit-cost bounds as in the sampler. This count covers all rotations and queried truncations simultaneously. [Prime sampling](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md) · [Maximum-mass application](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md)

On the complementary event take any strict pole word and any of its rotated numerators \(f=X^j(\pi z-1)\bmod(X^n+1)\) in the ordinary degree-\(<n\) representative. It has length \(<2\sqrt{\mu(P)}+1\le2\sqrt n\,(2T)^{1/n}+1\), by Minkowski in the coefficient cube for \(P\). Its content is odd since \(f(1)\equiv1\bmod2\). A content \(d\ge3\) is less than \(p\) at these heights. Division by \(d\) would give a nonzero \(P\)-word of length at least \(\sqrt{\mu(P)}\), contradicting \(\|f\|_2<2\sqrt{\mu(P)}+1\) and \(\mu(P)\ge1\). Thus \(f\) is primitive. Its degree must be \(n-1\). Any ordinary factorization into positive degrees would have a proper integral factor vanishing at \(a\), of length at most \(2^{n-1}\|f\|_2\), which the event excludes. All such rotated strict numerators are consequently irreducible over \(\mathbb Q\). Selecting a minimizing word on an unrestricted source remains open.
