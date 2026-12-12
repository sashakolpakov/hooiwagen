# Exact SVP from a projective parity row over a small subfield

Write \(K=\mathbb Q(\zeta)\), \(R=\mathbb Z[\zeta]\), with \(\zeta\) primitive of order \(2n\) and \(n\ge2\) dyadic. Let \(p\equiv-1\bmod 2n\) be prime, \(\omega\in k=\mathbb F_{p^2}\) of order \(2n\), and \(P=\ker(R\to k,\zeta\mapsto\omega)\). The public data are \(p,\omega\) and a nonzero row \(v\in k^s\), \(s\ge2\). The task is exact SVP in the ordinary coefficient norm \(q\) on
\[
       \Lambda_v=\{x\in R^s:\textstyle\sum_i v_i x_i(\omega)=0\}.
\]
This includes the [one-place LCD family](ONE_PLACE_LCD_SVP.md). The certificate below needs neither the GRS nor the LCD condition.

Fix a standard subfield \(E=\mathbb Q(\eta)\), \(\eta=\zeta^{n/d}\), of dyadic degree \(2\le d\mid n\), and let \(O=\mathbb Z[\eta]\), \(\mathfrak p=P\cap O\). Evaluation at \(\omega^{n/d}\) maps \(O\) onto \(k\), since this root has order \(2d\ge4\) and Frobenius inverts it. Thus both \(P\) and \(\mathfrak p\) have norm \(p^2\). Before applying the test one may independently rotate the tracks, an isometry replacing \(v_i\) by \(v_i\omega^{j_i}\); one common rotation is redundant.

A projective lift is an integral row \(A\in O^s\) whose residue is a **nonzero** scalar multiple of \(v\). Put \(J=(A_1,\ldots,A_s)\), \(S_A=\sum_i A_i\bar A_i\), and define its squared projective height
\[
 h(A)=\frac{N_E(S_A)^{1/d}}{N_E(J)^{2/d}}.
\]
This is invariant under nonzero \(E\)-rescaling whenever the new row is integral. Also \(h(A)\ge1\), since \(S_A\) dominates the squared absolute value of any nonzero entry at each embedding and \((A_i)\subseteq J\). Define \(B(A)\) as the least nonzero squared coefficient length in the exact relation lattice \(\{z\in O^s:A z=0\}\), of ordinary rank \((s-1)d\).

**Theorem.** If for some lift \(A\)
\[
                         h(A) B(A)<p^{4/n},                 \tag{1}
\]
then the global minimum is \(B(A)\). All global minimum vectors lie in one coefficient block \(\zeta^j O^s\) and arise from exact \(E\)-relations of that length. There is an input-only algorithm finding the exact minimum and a witness on every instance satisfying this condition. A fixed \(d\) costs \(2^{O(sd+d\log d)}\operatorname{poly}(\text{input bits})\), and trying the independent track rotations multiplies this by at most \(n^{s-1}\). Thus for fixed track count and \(d=\operatorname{polylog} n\) this is deterministic quasipolynomial time. The algorithm can report failure outside the certificate class, or return an independently verified solution in its small-prime and small-dimension branches.

For two tracks a single exact modular SVP in dimension \(2d\) suffices to find the certificate whenever one exists, for every prime and subfield degree. The certificate covers minima of growing coefficient energy. An explicit LCD family below has squared minimum of order \(n\) and nonorthogonal shortest vectors.

## Why the modular equation becomes exact on the minimum shell

For \(x\in\Lambda_v\), \(F=\sum_i A_i x_i\in P\cap JR=PJR\), since \(J\) is prime to \(\mathfrak p\). If \(F\ne0\), its absolute field norm is at least \(p^2 N_E(J)^{n/d}\). In each complex embedding \(\sigma\),
\[
 |\sigma F|^2\le \sigma(S_A)\sum_i|\sigma x_i|^2 .
\]
The geometric mean of the second factor is at most its arithmetic mean \(q(x)\) by coefficient Parseval. Comparing the two norm bounds gives
\[
                    F\ne0\quad\Longrightarrow\quad q(x)\ge p^{4/n}/h(A). \tag{2}
\]
For \(F=0\), expand every \(x_i\) in the power blocks of \(R=\bigoplus_{j=0}^{n/d-1}\zeta^j O\). The equation holds on each block separately over \(E\). The blocks use disjoint coefficient positions, hence square lengths add. Conversely every lifted block relation satisfies the modular equation. Under (1) a single block realizes \(B(A)\), while every word through \(B(A)\) satisfies the exact relation. This proves the global claim, including its full shortest shell. All strict comparisons can be made with integers; for (1) compare \(N_E(S_A)^{n/d}B(A)^n\) against \(p^4 N_E(J)^{2n/d}\).

## Finding the row from the input

Construct the full rank \(sd\) integer lattice \(\mathcal D=\{y\in O^s:y\bmod\mathfrak p\in k v\}\) by modular linear algebra and Hermite form. Suppose \(A\) is a passing row. If \(y\in\mathcal D\setminus EA\), some minor \(A_i y_j-A_j y_i\) is nonzero. It belongs to \(\mathfrak p J\), by proportional residues and coprimality. The two-entry determinant bound by the product of the two vector norms at each embedding yields, exactly as in (2),
\[
                        q(y)\ge p^{4/d}/h(A).               \tag{3}
\]
Inside \(EA\) the full coefficient lattice is \(A J^{-1}\). Its Gram determinant is \(N_E(S_A)/N_E(J)^2=h(A)^d\). Indeed \(O\) has identity coefficient Gram, replacing it by \(J^{-1}\) multiplies covolume by \(1/N_E(J)\), and the pullback of the metric under multiplication by the row \(A\) has Gram multiplication by \(S_A\), of determinant \(N_E(S_A)\). This whole line lattice belongs to \(\mathcal D\), even for fractional multipliers in \(J^{-1}\), since they are integral at \(\mathfrak p\). Its minimum squared length is at most \(\gamma_d h(A)\le d h(A)\), where the weaker second bound already follows from Minkowski’s cube bound. Consequently if \(d h(A)^2<p^{4/d}\), every shortest vector of \(\mathcal D\) recovers the projective \(E\)-line of \(A\).

This extra inequality need not be assumed. If \(d>n/4\), use an ordinary \(sn=O(sd)\)-dimensional SVP algorithm. Otherwise, if \(p\le d^{d/2}\), process the \(sn\) coefficient positions with a dynamic program keeping the minimum cost for each of \(p^2\) partial syndromes and a flag for a nonzero coordinate. The \(p\)-axes give a squared cap \(p^2\); trying integers from \(-p\) to \(p\) takes \(O(sn p^3)\) transitions, with backtracking for a witness. If \(d\le n/4\) and \(p>d^{d/2}\), (1) and \(B(A)\ge1\) give \(h(A)<p^{4/n}\). Since \(4/d-8/n\ge2/d\), this gives \(d h(A)^2<p^{4/d}\) as required.

In this last branch compute one shortest \(y\in\mathcal D\), then the saturated \(O^s\cap Ey\) by exact integer linear algebra. Check that all residues of a lattice basis lie in \(kv\), and use any basis vector with nonzero residue as the row. For the recovered line on the promise such a vector exists, since it contains \(A\). Compute \(B\) and a witness by exact SVP on its integral relation kernel, then test (1). This certifies any returned answer. Norms and content ideals use multiplication matrices and Hermite forms in dimension polynomial in \(sd\); all lifted bases and comparisons have polynomial bit length. Exact SVP in dimension \(j\) costs \(2^{O(j)}\) times polynomial bit overhead. The modular search and the relation search are separate calls, so their costs add. Trying all degrees through a polylogarithmic cutoff adds at most \(\log_2 n\) trials. [Micciancio–Voulgaris, deterministic exact SVP](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

**Two tracks.** Compute a shortest nonzero \(z=(z_1,z_2)\) of the small-field primal lattice \(\Lambda_v\cap O^2\), and let \(B=q(z)\). If \(z\) has nonzero residue, \(A=(z_2,-z_1)\) is a projective lift of \(v\) and \(Az=0\). Here \(B(A)=B\), since all exact \(O\)-relations also lie in the modular lattice. Test (1). If some other row \(A_0\) passes, (2) and the block proof already force every such shortest \(z\) into its kernel and \(B=B(A_0)\). Also \(B<p^{4/n}\le p^{4/d}\), whereas a nonzero entry vanishing at \(\mathfrak p\) has squared length at least \(p^{4/d}\). Thus \(z\) has nonzero residue. Its rotated row is \(E\)-proportional to \(A_0\), so its intrinsic height is the same and the test passes. Only the small-field primal SVP is required. In both acquisition methods testing more than one returned minimizer is unnecessary.

## An LCD example with a nonconstant real weight

Let \(n\ge8\), \(d=4\), \(\eta=\zeta^{n/4}\), and \(H\ge4\) an integer. Take \(p>4(H+2)^{2n}\) in the required residue class, and use the public reduction of \(A=(1,f)\) with \(f=H+\eta\), with an arbitrary optional track rotation. The exact relation is \((-fy,y)\). Its ordinary Gram on \(y\) has real weight
\[
                    1+f\bar f=H^2+2+H(\eta+\bar\eta).
\]
For any signed monomial \(y\) the energy is \(H^2+2\). If \(q(y)\ge2\), the energy is at least \(2(1+(H-1)^2)>H^2+2\), since all absolute values of \(f\) at infinity are at least \(H-1\). The projective row has content one and \(h(A)\le q(A)=H^2+2\) by AM–GM. Condition (1) holds. Hence the squared minimum is \(H^2+2\) with precisely \(2n\) witnesses. For \(y=1,\eta\) the two shortest vectors have inner product \(H\), so their directions exhibit the nonconstant metric directly.

The coefficient code is distance-three GRS and LCD. There are two distinct projective orbits under \(\omega\). If the orbit of \(f\) met that of \(1\), then \(f/\bar f=\omega^{2j}\) in the residue field for some \(j\), and \(\mathfrak p\) would divide \(Z=f^n-\bar f^n\). The algebraic ratio is not a root of unity: in the standard complex embedding its argument is strictly between 0 and \(\pi/4\), whereas the roots of unity of \(\mathbb Q(\zeta_8)\) have arguments that are multiples of \(\pi/4\). Thus \(Z\ne0\), and \(|N_E Z|\le16(H+1)^{4n}<p^2\), a contradiction. The reduction of \(1+f\bar f\) is nonzero by the same norm bound (its complex conjugates are at most \(1+(H+1)^2\)). The projective-column and dual-trace criteria of the one-place theorem apply. Multiplying the public slope by a power of \(\omega\) preserves both properties. [GRS and LCD criteria](ONE_PLACE_LCD_SVP.md#separate-the-projective-columns-and-enforce-the-dual-norm)

Take \(H=\max(4,\lceil\sqrt n\rceil)\). There are such primes of bit length \(\Theta(n\log n)\): for all sufficiently large \(n\) the two-endpoint prime estimate applies already to \([5(H+2)^{2n},10(H+2)^{2n}]\), since its log lower endpoint dominates \(0.03\sqrt{2n}\log^3(2n)\) and \(2n\). The case \(d=4\) gives polynomial cost in the written input and the optimum grows as \(\Theta(n)\). If \(p=\exp(O(n))\), condition (1) forces \(B=O(1)\) since \(h\ge1\). The growing-minimum example uses the larger prime range explicitly. [Explicit progression estimate](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=5)

## Comparison and an obstruction for native prime ideals

The earlier small-subfield graph result works with the full congruence \(y=h x\bmod QR\). It measures the size of the entire image ideal of the difference between \(h\) and a small-subfield multiplier, and uses that index in a dynamic program for arbitrary targets. Here there is only one place constraint. Passing the height test identifies a proper characteristic-zero subspace containing the minimum shell, although its integral relation lattice has lower rank and infinite index in the modular lattice. This proof applies to homogeneous SVP and uses no small discrepancy group or global congruence at the other places. The published rank-two short-direction method can find a saturated \(K\)-line under a gap; in the present family the small-field metric and its orthogonal copies also yield the exact minimum. [Small-subfield graph proposition](manuscript/src/dyadic-decoding/graphs.tex) · [Short-line recovery and the residual SVP](DYADIC_GRAPH_LIFT.md#what-the-published-rank-two-algorithm-returns)

Splitting a single native ideal \(P\subset R\) into \(e>1\) tracks over a standard lower field \(F\) cannot produce a passing proper \(F\)-hyperplane containing the shortest shell. If \(x\) is any minimum, \(x,\zeta x,\ldots,\zeta^{e-1}x\) are equally short and \(F\)-linearly independent, since \([K:F]=e\). The same obstruction applies after an invertible \(F\)-linear track rotation.

For the binary split \(F=\mathbb Q(\zeta^2)\) of degree \(n/2\ge2\), the numerical failure can also be seen directly. The modular row in the basis \(1,\zeta\) is \((1,\omega)\). For any projective lift \((a,b)\in O_F^2\) with content \(J\), \(Z=b-\zeta a\) is nonzero and belongs to \(PJR\). Its relative norm to \(F\) is \(b^2-\zeta^2a^2\), bounded in absolute value at each embedding by \(|a|^2+|b|^2\). It follows that \(h(a,b)\ge p^{4/n}\). Meanwhile every nonzero native word has squared length at least \(p^{4/n}\) by Parseval and the norm of \(P\), also after the isometric binary split. Thus \(h(a,b)B(a,b)\ge p^{8/n}\), exactly the new-degree threshold \(p^{4/(n/2)}\); the strict test never succeeds. Further restricting the row to a smaller standard field leaves this bound unchanged by norm transitivity.

## Finite verification

The PARI/GP replay recovers a two-track row from the public small-field modular lattice, tests the exact integer inequality, and independently enumerates the original integer lattice through the resulting bound. One fixture tries both a failing and a passing rotation. A separate three-track fixture solves the modular row-lift SVP and the exact relation SVP, then compares with a full-dimensional search. Multiplying the recovered normal by \(1-\eta\) changes its content norm from 1 to 2 and preserves its computed projective height.

| \(n\) | Tracks | Prime bits | Rotations tried | Squared minimum | Minimizers | Check |
|---:|---:|---:|---:|---:|---:|---|
| 8 | 2 | 44 | 1 | 18 | 16 | Two shortest vectors have pairing 4 |
| 16 | 2 | 93 | 2 | 27 | 32 | Two shortest vectors have pairing 5 |
| 8 | 3 | 44 | 1 | 10 | 16 | Recovered normal has squared length 83 |

Run from the repository root with PARI/GP using the command in the script. All three instances use the quartic subfield and exact rational ellipsoid enumeration. [Independent replay](../code/experiments/one_place_subfield.gp) · [Gram enumerator](../code/experiments/exact_gram_ball.gp)
