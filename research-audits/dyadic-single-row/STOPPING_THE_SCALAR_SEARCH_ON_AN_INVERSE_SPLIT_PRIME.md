# A stopping rule for the scalar search on an inverse split prime

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(P=(p,\zeta-a)\) for a prime \(p\) and \(a\) of order \(2n\bmod p\). Use the squared coefficient norm \(q_0\), equal to the mean of the squared absolute embeddings. From just \(n,p,a\), the test below can certify all minimizing nonzero scalar labels in time \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\), where \(\beta\) is the written input length. It works on nonprincipal examples with normalized minimum \(\Theta(\log n)\) and arbitrarily tall binary primes. Its sufficient condition is an input-recoverable multiplier with small ideal cofactor. When the search budget expires without a certificate it reports a miss.

The deterministic cyclic-cube compiler already gives geometric progressions at a possibly composite modulus. Its same-rank prime successor gives an affine score on one or more tracks. The present test concerns the unshifted one-track score. The earlier bounded-cofactor algorithm searched the fixed affine pole by recovering an ideal extended from a proper subfield. Here the original lattice is \(P^{-1}\) and a multiplier sends it to an integral ideal whose index alone bounds the search. The deterministic multiplier acquisition adapts the earlier phase-free Babai and prescribed-generator test. [Cyclic-cube reduction](SAME_RANK_CYCLIC_CUBE.md) · [Prime label compiler](SAME_RANK_PRIME_LABELS_FOR_AFFINE_BALLS.md) · [Fixed-pole cofactor search](BOUNDED_COFACTOR_SUBFIELD_PACKET_SEARCH.md) · [Phase-free acquisition](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md)

## A certificate for every minimizing label

The lattice \(pP^{-1}/pR\) is the one-dimensional idempotent space at \(P\) in \(R/pR\). A generator has coefficient \(a^{-j}\) at position \(j\), since its evaluations at the \(n\) roots are zero except at \(a\), where the geometric sum equals \(n\). Thus the least grade of a representative of label \(b\) is exactly
\[
 F(b)=p^{-2}\sum_{j=0}^{n-1}[b a^{-j}]_p^2 .
\]
The brackets denote the centered integer representative. Replacing \(a\) by its inverse or multiplying the generator by a nonzero field residue handles the compiler convention. Assume \(p^{2/n}>4n\). Minkowski gives \(\mu(P^{-1})\le n p^{-2/n}<1/4\); hence every shortest word has nonzero label and is its unique centered representative. Its label is the constant coefficient of \(pz\bmod p\) in the displayed gauge. [Inverse-prime coordinates](../../PAIRED_PRODUCT_WINDOWS.md) · [Prime-twist problem with a second membership test](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md)

Fix a numerical budget \(M_*\) and a fixed rational distortion limit \(C_0\ge1\). Given any \(0\ne f\in P\), put
\[
 J=(f)P^{-1}\subset R,\qquad m=NJ,\qquad
 h=f\bar f,\qquad C=\frac{\max_\sigma\sigma h}{\min_\sigma\sigma h}.
\]
Check \(m\le M_*\) and \(C\le C_0\) by HNF and exact algebraic comparisons. Take the smallest \(s\ge1\) with \(\binom ns>m\); skip the chart if none exists. Two different size-\(s\) subsets of the power basis have the same sum modulo \(J\). Their nonzero difference has squared grade at most \(2s\), so \(\mu(J)\le2s\). Multiplication by \(f\) is a bijection \(P^{-1}\to J\). Consequently
\[
 \mu(P^{-1})\le \frac{2s}{\min_\sigma \sigma h},\qquad
 q_0(y)\le 2s C\quad\text{for every }y=fz,\ q_0(z)=\mu(P^{-1}).
\]
Enumerate all integer coefficient words \(y\in R\) through \(2s C_0\). At an integer cap \(u\), each is a sum of at most \(u\) signed basis elements, giving at most \((2n+1)^u\) trials. Retain the nonzero members of \(J\), reprice \(z=y/f\) exactly, and emit all minimizing labels. Any checked chart suffices, including a chart whose \(f\) differs from a multiplier used during generation. For \(M_*\le\exp(C_1\log^2 n)\) with fixed \(C_1\), the bound \(\binom ns\ge(n/s)^s\) gives \(s=O_{C_1}(\log n)\) for large \(n\). The finitely many smaller degrees at fixed budgets can use ordinary exact SVP in \(P^{-1}\) and one CVP per residue modulo \(3P^{-1}\) to list its shortest shell.

The prime compiler can split source ties into different scalar scores. In the homogeneous one-track application first recover the original minimum \(\mu_{\rm src}\) by rounding \(T^2\min F\) as in its theorem, with integer source grades and a supplied incumbent. To recover all tied source words, rerun the same enumeration through \(4sC_0\). Indeed all their scores obey \(T^2 F\le\mu_{\rm src}+1/8\), while \(T^2\min F\ge\mu_{\rm src}-1/8\). For \(\mu_{\rm src}\ge1\) the ratio is less than two. Decode, check the source grade, and deduplicate. This prices the whole source shell separately from the ties of the scalar score.

## Two ways to find the multiplier

One call to the complete homogeneous unary list on \(P\) through \(5p^{2/n}/2\) provides a bounded-error quantum supplier. Test each output by the preceding conditions and stop at the first successful chart. Every \(f\) with
\[
 \frac{q_0(f)}{p^{2/n}}\le\frac52,\quad m\le M_*,\quad C\le C_0
\]
is covered. In particular \(q_0(f)/p^{2/n}\le C m^{2/n}\), since the geometric mean of the embeddings of \(h\) is \((pm)^{2/n}\). Every cofactor in the stated budget with \(C\le2\) meets this radius for all sufficiently large \(n\). The unary algorithm and its whole output cost \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). Check every candidate exactly and perform the sparse search only once. A failed list call can cause a miss under the success promise, whereas every reported minimum has the unconditional certificate above. [Homogeneous unary list theorem](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

There is a deterministic classical supplier under a narrower embedding condition. For each \(1\le m\le M_*\), approximate \(t_m=(pm)^{2/n}\) by a rational \(r_m\) such that \(|r_m-t_m|<2^{-n-6}p^{2/n}\). Binary bisection with integer powers costs polynomial time in \(n,\log p,\log(2M_*)\). Run ordinary \(3/4\)-LLL nearest plane in \(V=P\bar P\) at the target \(r_m\cdot1\), obtaining \(h\in V\). For a true multiplier with
\[
 \max_\sigma\left||\sigma f|^2-t_m\right|\le 2^{-n-6}p^{2/n},             \tag{1}
\]
Parseval gives \(\|f\bar f-r_m\cdot1\|\le2^{-n-5}p^{2/n}\). Every nonzero member of \(V\) has length at least \((NV)^{1/n}=p^{2/n}\) by AM–GM. Nearest plane is exact at distance less than \(2^{-(n+1)/2}\lambda_1(V)\), since the least Gram–Schmidt length of a \(3/4\)-LLL basis is at least \(2^{-(n-1)/2}\lambda_1(V)\). It therefore returns \(f\bar f\) in (1).

On every trial require \(h=\bar h\), total positivity, and \(H=(h)V^{-1}\) integral of norm exactly \(m^2\). Enumerate its integral ideal divisors \(J\) with \(J\bar J=H\). There are at most \(NH=m^2\) divisor trials, since each prime factor of norm \(q\ge2\) at exponent \(e\) has \(e+1\le q^e\) choices. Trial division of \(m^2\) and deterministic finite-field factoring polynomial in the numerical factors suffice to decompose \(H\). They use only \(M_*^{O(1)}\operatorname{poly}(\beta)\) time overall. The input prime \(p\) is already supplied. For each survivor use the deterministic prescribed-generator algorithm on the ideal \(PJ\) and \(h\). Check \((f)=PJ\), \(f\bar f=h\), the distortion and the cofactor budget. Under (1) the true allocation occurs, and every successful allocation yields a valid certificate. The recovered generator has polynomial written size by its specified squared embeddings. On false trials nearest plane, exact ideal and field operations and prescribed generation have polynomial bit complexity in their inputs. The total deterministic price, including rejected \(m\), is \(M_*^{O(1)}n^{O(1+s_*C_0)}\operatorname{poly}(\beta)\), with \(s_*=O_{C_1}(\log(2n))\) in the stated regime. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## Unlisted nonprincipal examples with growing normalized score

Fix \(l=\lfloor c\log n\rfloor\) with \(c>0\). Choose a completely split prime \(p_0\) in \([X,2X]\), \(X=n^{C l}\), outside the prime divisors of the norms of every integral word with \(0<q_0(y)\le l\). There are at most \((2n+1)^l\) words and their nonzero absolute norms are at most \(l^{n/2}\), each excluding \(O(n\log(2l))\) primes. For fixed sufficiently large \(C\), the effective count \(\gg X/(n\log X)\) of split primes in this interval exceeds that number. Trial scanning, exact primality and all word tests take deterministic quasipolynomial time in \(n\). Obtain \(J=P_0\) at any primitive residue root of \(p_0\). Then \(\mu(J)>l\), and the subset collision gives \(\mu(J)=O(\log n)\). [Split-prime count in dyadic progressions](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#choosing-the-prime-at-fixed-lower-degree)

This \(J\) is nonprincipal for all sufficiently large \(n\). If \(J=(u)\), then \(u/\bar u\) would have squared coefficient norm one and reduced denominator \(\bar J\) of norm \(p_0\), since \(J,\bar J\) are distinct. The denominator-energy inequality requires \(\log_2 p_0\ge n/4\), whereas \(\log p_0=O(\log^2 n)\). The acquisition theorem itself also allows principal \(J\); the subset bound alone makes no assertion about its class. [Denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

Sample a tall split prime \(P=(f)J^{-1}\) with all squared embeddings of \(f\) sufficiently near their geometric mean for (1). Its relative tolerance can be chosen in advance from \(n,p_0\), for example \(2^{-n-8}p_0^{-2/n}\); the height of the lower cutoff on \(p\) can be an arbitrary polynomial number of bits. The shape sampler takes expected classical polynomial bit time in these written parameters and the ideal. Then \([P]=[J]^{-1}\) is also nonprincipal, and
\[
 p^{2/n}\mu(P^{-1})=(1+o(1))\,\mu(J)/p_0^{2/n}=\Theta(\log n).
\]
This order is sharp for the small-cofactor certificate at fixed distortion. Every passing chart has \(p^{2/n}\mu(P^{-1})\le 2s C/m^{2/n}=O(\log n)\), since \(\min_\sigma\sigma h\ge(pm)^{2/n}/C\).

The deterministic bare-prime test works on these outputs with \(M_*\ge2X\), without receiving \(f,J,p_0\) or any winning label. The bounded-error quantum supplier also permits constant distortion across the embeddings. General coverage would require finding another inexpensive chart when the bounded search returns a miss. [Narrow archimedean split-prime sampling](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

## One finite-syndrome calculation for every compiled affine target

A sufficiently flat chart also handles arbitrary target shifts of the **one-track prime compiler**. Fix its integer source cap \(B\), scale \(T^2\), and one accepted multiplier \(f\). Take \(u=q_0(f)>0\) and check exactly that
\[
 (1-\delta)u\le\sigma(f\bar f)\le(1+\delta)u\quad\text{at every place},
 \qquad 0<\delta\le1/[32(B+1)].                                      \tag{2}
\]
This single check works for all targets. Narrow sampling can meet it and (1) together by choosing the smaller required width. Identify the coefficient lattice with \(P^{-1}\), reindexing the prime and label as above. For a target put \(t'=m(t)/p\) in the power basis, using the compiler's full integer shift \(m(t)\). Every \(z\in P^{-1}\) corresponds to \(y=fz\in J\). Define its surrogate cost
\[
 S(y)=(T^2/u)\,q_0(y-ft').
\]
By (2) it is within relative error \(\delta\) of \(T^2q_0(z-t')\). For any original word of integer grade \(j\le B+1\), the compiler's uniform estimate and (2) imply \(|S(y)-j|<1/4\). For \(j\ge B+1\) its increasing lower envelope gives \(T^2q_0(z-t')>B+1-1/8\), hence \(S(y)>B+3/4\). Thus for every integer \(0\le k\le B\) the source grade is at most \(k\) exactly when \(S(y)\le k+1/2\). Every accepted point is the unique centered representative of its label by the compiler's distance bound. This threshold concerns compiled source grades. Two equal source grades can have different raw prime scores.

Form \(G=R/J\) and its power-basis generators by Smith or Hermite form, and write \(c_i\) for the rational coefficients of \(ft'\). A dynamic program chooses \(v_i\in\mathbb Z\), pays \((T^2/u)(v_i-c_i)^2\), and adds \(v_i\zeta^i\) to the group state. Start and finish with group state zero. For a homogeneous **nonzero** minimum include a Boolean recording whether any nonzero coefficient has appeared and require it at the terminal state. Ordinary closest-vector queries omit the Boolean. The least-cost coordinate giving a specific contribution is a nearest integer in an arithmetic progression of modulus the order of \(\zeta^i\) in \(G\). Treat zero and nonzero options separately when needed, including in the zero residue. One pass costs \(\operatorname{poly}(n,m,\beta)\) bit operations. Store costs as rational multiples of \(T^2/u\). Comparisons with rational thresholds use integer powers since \((T^2)^n\) is rational in the one-track compiler.

If the least surrogate exceeds \(B+1/2\), the source ball is empty. Otherwise a least-surrogate path belongs to the lowest occupied integer-grade band; decode it and check its source grade \(k\). With a common source incumbent \(B\), one preprocessed \(P,f,J\) thus serves every permitted target, at \(\operatorname{poly}(n,m,\beta)\) cost per query.

### Counting all closest words with binary grade heights

Let \(d_i(s)\) be the least cost from layer/state \((i,s)\) to an allowed terminal state. Ignore unreachable states. An arc choosing integer \(v\) and going to \((i+1,s')\) has nonnegative reduced cost
\[
 \Delta_i(v)=(T^2/u)(v-c_i)^2+d_{i+1}(s')-d_i(s).
\]
Its path sum is exactly \(S(y)-d_0\), where \(d_0\) is the optimum from the initial state. Give each arc integer score \(j_i(v)=\lfloor32n\Delta_i(v)\rfloor\). Total downward rounding loses less than \(1/32\) in the original scaled units. We have \(k-1/4<d_0<k+1/4\). The source minimizers have \(S(y)<k+1/4\), and every competitor of larger source grade has \(S(y)>k+3/4\). A path is therefore a source minimizer exactly when
\[
 \sum_i j_i(v_i)\le\left\lfloor 32n(k+1/2-d_0)\right\rfloor .           \tag{3}
\]
The right-hand side lies between zero and \(24n\), regardless of \(p,B\) and the target coordinates.

For each old state, residue and allowed Boolean transition, compute the multiplicity of every arc score through this bound. Its integers \(v\) lie in an arithmetic progression and satisfy
\[
 j/(32n)\le (T^2/u)(v-c_i)^2+d_{i+1}(s')-d_i(s)<(j+1)/(32n).
\]
This gives at most two intervals in that progression. Impose or remove \(v=0\) as required. Exact comparisons, binary searches for endpoints, and integer division give multiplicities and indexed choices in polynomial bit time. Polynomial-bit search bounds follow from \(c_i\), the suffix costs and \(T^2/u\), all of polynomial written height. A suffix counting table by state and remaining integer budget now takes \(\operatorname{poly}(n,m,\beta)\) time and space. Intermediate counts have polynomial bit length, since each retained coordinate has polynomial bit length and there are \(n\) coordinates.

The initial count is the number of distinct nearest source words and of their labels. For each state and budget store cumulative counts of successor groups, with each group weighted by its arc multiplicity and suffix count. Binary search on these counts unpacks an index into a path, using division by the suffix count to select its coordinate. After preprocessing, each output and its exact physical check take polynomial time in \(n,\beta,\log(2m)\) in the random-access model. Thus all ties can be listed with polynomial delay even when their number is exponential. Integer separation in (3) comes from the source grade gap. The homogeneous scalar-score ties have their separate sparse bound above.

The affine calculation also works for a verified chart of larger cofactor if its coefficient trellis has small state spaces. In \(G=R/J\) let \(g_i\) be the class of \(\zeta^i\). At cut \(i\) retain the intersection of the subgroup generated by the earlier \(g_j\) and the subgroup generated by the remaining \(g_j\). Form the groups and test their intersection cardinalities against a budget \(W\) by Smith or Hermite form before enumeration. Every completable prefix has such a state. For adjacent states \(s,s'\), the possible integers \(v\) satisfy \(vg_i=s'-s\); linear congruences return the empty set or one residue class modulo the order of \(g_i\). Thus at most \(O(nW^2)\) pairs need testing even when that order is binary-large. Both suffix minima and interval counts apply. Including rejected pairs, the time after acquisition is \(\operatorname{poly}(n,W,\beta,\log(2m))\). At larger \(m\), a supplier for the chart with verified (2) must be charged independently. [Prefix and suffix subgroup trellises](DYADIC_TOWER_COARSE_TRELLIS_LIST.md)

### An exponential tied shell on the nonprincipal family

Take \(J=P_0\) from above with \(m=NJ\). A two-choice syndrome table counts the \(2^n\) power-basis vectors \(e\in\{0,1\}^n\) in each class of \(R/J\). Choose a most frequent class \(s\), a lift \(v\in R\) of \(-s\), and the target \(w=v+\tfrac12\sum_{i=0}^{n-1}\zeta^i\). Every integral vector is at squared distance at least \(n/4\) from \(w\), with equality precisely for the corners \(v+e\). Exactly the chosen class's corners lie in \(J\). Thus \(J\) has at least \(2^n/m=2^{n-O(\log^2 n)}\) distinct nearest words. The denominator \(d=2m\) suffices in any integral basis of \(J\), since \(mR\subseteq J\).

In generating the prime chart \(P=(f)J^{-1}\), use source grades \(d^2q_0(y-w)\) and a cap \(B\ge d^2 n/4\). The determinant-normalized scale is \(T^2=d^2(pm)^{2/n}\). Pin the relative squared embeddings of \(f\) to within \(1/[1000(B+1)]\) of their geometric mean, and satisfy (1) as well. Round \(p w/f\) in each coefficient to obtain the integer shift for the prime score. The distance between the unrounded and rounded targets after multiplication by \(T\) is at most \(T\sqrt n/(2p)\). Increasing the lower cutoff on \(p\) gives both inequalities (3) of the prime compiler, in particular the bound \(1/(100\sqrt{B+1})\) on this distance. Its metric and rounding estimates now apply to \(y\mapsto y/f\) directly at the same grade step. All widths and height cutoffs have polynomial bit length. The reduced-cost calculation counts this exponential true source shell in quasipolynomial time, without enumerating the tied words or requiring their raw prime scores to agree.
