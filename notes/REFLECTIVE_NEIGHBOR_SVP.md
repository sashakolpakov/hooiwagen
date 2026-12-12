# Exact shortest vectors from a small-index reflective neighbour

Let \(O=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) a power of two. Present a lattice \(L\) by its positive rational Gram matrix and an integral isometry \(J\) satisfying \(J^n=-I\). Write \(D=rn\), where \(r\) is the ring rank. Lengths below are measured in the original metric, and \(q\) denotes squared length.

**Theorem.** Suppose there is a \(J\)-stable lattice \(M\) in the rational span of \(L\) such that its ordinary primitive reflecting vectors span and
\[
 C=L\cap M,\qquad a=[L:C]\le H,\qquad b=[M:C]\le H.
\]
Given \(L,J,H\), the exact squared minimum and every shortest vector of \(L\) can be computed, at fixed \(r\), in zero-error expected quantum time
\[
 H^{O_r(1)}D^{O_r(\log(2D))}\operatorname{poly}(\beta),
\]
where \(\beta\) is the input bit length. At \(r=1\) the time is deterministic classical \(H^{O(1)}\operatorname{poly}(\beta)\). If \(M\) and a spanning set of its verified reflectors are supplied, the parent search is deterministic classical \((a+b+D)^{O_r(1)}\operatorname{poly}(\beta')\), with \(\beta'\) including the certificate. The promised neighbour may be unknown, incomparable with \(L\), and ordinarily indecomposable. In particular a polynomial \(H\) costs a polynomial factor at fixed rank, and \(\log H=(\log D)^{O(1)}\) gives quasipolynomial total time.

## A short word surviving the change of lattice

Let \(R\) be the smallest **squared** length in the supplied spanning set of reflectors of \(M\). Pick one such word \(x\) of squared length \(R\). The \(n\) rotations \(x,Jx,\dots,J^{n-1}x\) are linearly independent over \(\mathbb Q\), since \(X^n+1\) is irreducible, and all have squared length \(R\). Their pairings need not vanish.

Here is a useful finite-set bound. Partition \(N>b\) distinct vectors \(u\in M\) into their residue classes modulo \(C\). In each nonempty bucket of size \(h\), choose a representative \(p\) nearest its arithmetic mean \(m\) among the bucket vectors. The variance identity gives
\[
 \sum_{u\ \mathrm{in\ bucket}}q(u-p)
 =\sum_u q(u-m)+h q(p-m)\le2\sum_u q(u-m).
\]
The sum of the within-bucket variances is at most \(V=\sum_u q(u-\bar u)\), where \(\bar u\) is the overall mean. There are at least \(N-b\) nonzero displayed differences, all in \(C\). One has squared length at most \(2V/(N-b)\). The quotient labels, means, representatives and differences take \(O(N)\) vector operations once the finite set is listed. Rational arithmetic suffices throughout.

A short proof of a logarithmic cap uses all subset sums of the first \(t=\lceil\log_2(2b)\rceil\) rotations when \(t\le n\). They are distinct. In a uniform subset, each indicator has variance \(1/4\) and distinct indicators are independent. Hence \(V/N=tR/4\). Since \(N=2^t\ge2b\), it follows that \(\mu(L)\le\mu(C)\le tR\). This argument alone gives a short ball of squared radius \(O(R\log(2b))\).

For a polynomial cost in \(b\) use **sparse signed sums over all rotations**. Take the least \(s\in\{1,\ldots,n/2\}\) for which
\[
 N_s=2^s\binom ns\ge2b.
\]
There are \(N_s\) distinct sums of exactly \(s\) rotations with coefficients \(\pm1\). Their mean is zero, and averaging over signs cancels all cross terms, giving \(V=N_s sR\). The finite-set bound yields a nonzero parent word of squared length at most \(4sR\). Also \(N_s\le4nb\), since \(N_s/N_{s-1}=2(n-s+1)/s\le2n\) and \(N_0=1<2b\). The algorithm can use the cap \(B=4sR\) directly, or build a witness in \(O(nb)\) trials. The variance proof applies to every accepted neighbour regardless of which roots the acquisition algorithm missed.

If no such \(s\) exists, \(2b>N_{n/2}\ge 2^{n/2}\). Use a general \(2^{O(D)}\operatorname{poly}(\beta)\) exact Euclidean algorithm on \(L\), which now costs \((2b)^{O(r)}\operatorname{poly}(\beta)\). For a full shell, solve exact CVP at zero in each nonzero coset of \(3L\) in \(L\). No shortest word belongs to \(3L\); two distinct shortest words in a common coset would have nonzero difference divided by three of length at most two thirds of the minimum. Keep the shortest returned words. A rational Gram admits a polynomial-dimensional rational Euclidean realization by rational \(LDL^{\mathsf T}\) and a sum-of-squares expansion of each rational diagonal entry in binary. [Micciancio–Voulgaris, exact SVP and CVP](https://eccc.weizmann.ac.il/report/2010/014/)

The repository already uses fixed-weight subset collisions for hidden small-index ideals in standard coefficient coordinates, where the unit directions are orthogonal. In the present setting signed averaging gives a common radius bound for rotations with arbitrary pairings. The argument also handles changes of lattice on both sides of the intersection. [Earlier sparse collision argument](SMALL_INDEX_IDEAL_SVP.md#bounding-the-complete-minimum-search)

## Enumerating the original shell

Select \(D\) independent supplied roots, with coroots \(u_i=2\alpha_i/q(\alpha_i)\). They satisfy \(u_i\in M^\#\) and \(q(u_i)\le4/R\). In the basis of \(P=(\sum_i\mathbb Z u_i)^\#\) dual to the \(u_i\), every squared Gram–Schmidt length is at least \(R/4\). Indeed each dual basis vector pairs to one with its corresponding primal vector and vanishes on the preceding primal vectors. Cauchy–Schwarz applied to the orthogonalized primal vector gives the bound. In particular \(M\subseteq P\), and \(P\) is explicitly computable from the Gram and roots.

Compute the \(a\) representatives \(z\) of \(L/C\) by Smith form. For each, list \(y\in P\) satisfying \(q(y+z)\le B\), retain \(y\in M\) with \(z+y\in L\), and record \(z+y\). In an accepted record \(y\in C\). Conversely every \(v\in L\) has a representative \(z\) with \(v-z\in C\), so this lists the entire parent ball through \(B\) and contains all shortest vectors. A parent minimum can lie outside \(M\).

Use shifted Fincke–Pohst enumeration for the list. At a given level, order integer coefficients by distance to their conditional real center. The option of zero-based rank \(j\) has distance at least \(j/2\). Its contribution to projected squared length is thus at least \(j^2R/16\). A feasible partial path satisfies \(\sum j\le\sum j^2\le16B/R=64s\). At each depth the sequence of ranks determines at most one node, with a fixed tie rule. Therefore the total node count is at most
\[
 (D+1)\binom{D+64s}{64s}.
\]
One rejected trial after the admissible interval at a node costs only polynomial overhead. The binomial estimate is essential for tracking a variable index. Since \(s\le n/2\),
\[
 \binom{D+64s}{64s}\le \big[e(1+rn/(64s))\big]^{64s}
 \le (2n/s)^{O_r(s)}\le N_s^{O_r(1)}.
\]
The last inequality uses \(\binom ns\ge(n/s)^s\). Consequently the total search costs \(a(nb)^{O_r(1)}\operatorname{poly}(\beta')\). Rational Gram–Schmidt uses ratios of Gram minors of polynomial bit size. On a feasible suffix its residual projected vector has length at most \(\sqrt B\). Pairing with a corresponding dual basis vector bounds each assigned coefficient's deviation from the continuous target coefficient by \(2\sqrt{B/R}\), because that dual basis vector annihilates the earlier primal columns. Exact center arithmetic, quotient membership and squared comparisons therefore have polynomial bit cost. This branch count is the shifted version of the classical small-dual-basis enumeration. [Fincke–Pohst, §§2–3](https://doi.org/10.1090/S0025-5718-1985-0777278-8) · [Detailed enumeration and prior-art comparison](REFLECTION_SPAN_PRIOR_ART.md)

## Acquiring the neighbour and the scope of the promise

Use the existing \(H^{O_r(1)}\operatorname{poly}(\beta)\) two-sided enumeration of scalar-stable neighbours. First list additive-index-at-most-\(H\) submodules \(C\subset L\), then such supermodules \(M\supset C\), and check \(C=L\cap M\). The count uses local freeness over the dyadic maximal order and is uniform in \(n\). Their rational bases, marked actions and induced Gram matrices have polynomial bit length. Clear each candidate's Gram denominator for the all-length reflector algorithm. Scalar rescaling preserves reflections. Validate each returned word's primitivity, coroot integrality and the dimension spanned in the candidate. Once any full span is accepted, the classical argument certifies the exact shell. [Neighbour count and constructive enumeration](COMMENSURABLE_ORTHOGONAL_SVP.md#recognition-at-fixed-ring-rank) · [All-length marked reflector algorithm](REFLECTIVE_VECTORS.md)

One independent pass through the candidates finds a verified span with probability at least \(2/3\) on the promise, by choosing this success probability for one run at each candidate. Repeat a pass on failure. A false span cannot pass the checks. The expected number of passes is at most \(3/2\). Bounded-error recognition with a fixed time cutoff is also possible. At rank one the scalar line of every nonzero word is the whole rational input. Skip the quantum group step and apply the rank-one tests directly. In the metric scaled to be integral, the existence of any primitive reflection of energy \(2c\) forces the entire candidate to be isometric, with its marking, to \((\pi^eO,c q_0)\), where \(\pi=1-\zeta_{2n}\), \(-n/2\le e\le n/2\), and \(q_0\) is coefficient energy. Try the possible \(e\), compute \(c\) from the Gram determinant, test the prescribed-norm isometries, and verify the pulled-back roots as in the rank-one step of the reflector algorithm. Their rotations span whenever one exists. This is deterministic and polynomial per candidate. [Rank-one model and prescribed-norm test](SMALL_ENERGY.md) · [All-length scale and fractional exponents](REFLECTIVE_VECTORS.md#the-algorithm)

At rank one, the arithmetic promise has a quantitative limit. In fractional-ideal coordinates any such reflective \(M\) is principal by the preceding model. Set \(A=CL^{-1}\), \(B'=CM^{-1}\). These are integral ideals of norms \(a,b\), and \([L]=[B'/A]\). At most \(H^2\zeta_K(2)\) ideals have norm at most \(H\); \(\zeta_K(2)\) is uniformly bounded in this tower by the Euler-product estimate used in neighbour enumeration. Thus at most \(O(H^4)\) ordinary ideal classes can qualify, even allowing the metric to vary. In comparison the relative class number is \(n^{n/4}e^{-O(n)}\). [Uniform ideal count](COMMENSURABLE_ORTHOGONAL_SVP.md#recognition-at-fixed-ring-rank) · [Class number estimate](IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

The earlier small-index theorem solves arbitrary-target CVP when the comparison lattice splits into small ordinary orthogonal factors. The present certificate can use an ordinarily indecomposable reflective comparison of unbounded dimension and controls the parent's shortest shell through its index. The two hypotheses can hold separately. For arbitrary targets, a supplied reflection span already permits NP-hard binary nearest-codeword instances on ordinary lattices. [Indecomposable reflective family](REFLECTION_SPAN_SVP.md#an-indecomposable-family-with-nonreflecting-minima) · [Unrestricted-target comparison](REFLECTION_SPAN_PRIOR_ART.md#what-an-existing-enumeration-theorem-gives-directly)
