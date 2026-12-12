# Conductor recursion from nearly proportional pairs of coefficients

Let \(n=2^L\), let \(p\) be an odd prime, and take \(\omega\) of order \(2n\) modulo \(p\). In the native ideal \(P=\{f:f(\omega)=0\bmod p\}\), use squared coefficient norm and a positive integer cap \(B\). The algorithm searches for a short vector whose successive coefficient splits have at most \(K\) exceptional pairs in total. It needs no split grades, correlations, slopes or individual exceptional digits as input. Its bit cost is
\[
  B^{2(K+1)}\,n^{O(K+1)}\,2^{O((K+1)^2)}
        \operatorname{poly}(\log p,\log(2B)).
\]
It returns the minimum over its searched lattices, restricted to the cap. If a global minimum through \(B\) has such a path, it returns a global minimum. An empty search excludes every covered vector through \(B\). The bound is quasipolynomial for polynomial native \(B\) and polylogarithmic \(K\). An unbounded numerical \(B\) retains the displayed height dependence.

## A slope from the two exact grades and their correlation

Split a nonzero current word into its even and odd coefficient vectors \(a,b\). Write \(e=q(a),\,h=q(b),\,c=\langle a,b\rangle\) and \(\delta=eh-c^2\). For each nonzero row \(w_i=(a_i,b_i)\) write \(w_i=g_i(u_i,v_i)\), where \((u_i,v_i)\) is a primitive pair with canonical sign and \(g_i\) is a nonzero signed integer. The determinant identity
\[
  \sum_{i,j}(a_i b_j-b_i a_j)^2
    =\sum_i g_i^2\,q(u_i b-v_i a)=2\delta
\]
gives an **occurring** slope \((u,v)\) such that
\[
  \#\{i:u b_i\ne v a_i\}
     \ \le\ q(u b-v a)
     \ \le\ 2\delta\big/\sum_i g_i^2.
\]
Thus repeated exact directions can be useful even on a dense word. The algorithm enumerates the primitive slope and exceptional support. This identity supplies a sufficient condition for a covered path when applied successively to its retained subwords. Coverage also holds whenever the actual exception count fits the budget, irrespective of the determinant estimate.

For \(u\ne0\) the recursion can retain \(a\) at **all** sites. Off the guessed support impose \(u b_i=v a_i\). On the support leave the opposite digit free. When \(v\ne0\), retaining \(b\) is another allowed choice. A pure slope sets the opposite coordinates to zero off the support. A nonzero row on the selected slope guarantees that the retained vector is nonzero. The process repeats on a literal coefficient subword, so its energy never exceeds \(B\). For an integral pair on that slope, \(u^2+v^2\le B\). Neither splitting the energy nor dividing the native check by a possibly vanishing evaluated scalar is necessary.

## Integral charts and the exceptional coordinates

A trial gives homogeneous rational linear equations on the original physical coordinates. Each ordinary pair links the two current representative coordinates, then retains one. An exceptional pair keeps the selected representative active and freezes the other as an independent variable. Initially each coordinate is its own primitive integral column. Inductively the active and frozen columns have disjoint physical supports. An active column \(A\) has a designated original coordinate with nonzero value \(h\) on the column, so its reading at parameter \(x\) is \(hx\).

For an ordinary pair of columns \(A,C\) with readings \(h,k\), the integer parameters obey \(u k y=v h x\). The complete integral kernel replaces both columns by
\[
 \frac{u k}{g}A+\frac{v h}{g}C,\qquad g=\gcd(u k,v h)>0 .
\]
The selected reading stays nonzero. This rule includes pure slopes and automatically imposes every divisibility condition. At an exceptional pair, retain the pivot column and freeze the entire other column. Thus a path with \(k\) exceptions gives exactly \(k+1\) independent integer parameters. At sites frozen in an earlier stage all of their previous ordinary relations remain in force. Additional prescribed zero digits can be imposed at the leaf by deleting the disjoint column meeting each pinned digit. A coordinate already fixed to zero imposes no further condition.

Evaluate each completed column at \(\omega\), intersect the column lattice with the single original modular equation, and use the original positive quadratic form there. Ordinary integer elimination also permits any written homogeneous lattice membership at this step. In the native case a nonzero column residue gives a pivot modulo \(p\) and an explicit index-\(p\) kernel. If all residues vanish, keep the whole column lattice. Each element of the result is a physical native vector with its original energy. The algorithm can minimize over the \(k+1\) parameters jointly without branching over exceptional digit values.

The intermediate primitive columns have polynomial bit height. Their nonzero coordinates lie on components of a forest of ordinary ratio equations on original sites. On a component with nonzero edge multipliers a kernel vector can be written by choosing, on each edge, the appropriate numerator or denominator for each side of that edge and multiplying the chosen integers over the tree. Neighboring entries then have the required ratio. Primitive normalization only decreases their magnitudes. Pure edges simply fix their zero side. Thus each absolute entry has at most \(O(n\log(2B))\) bits. Multiplying a column by \(p\) in the native kernel adds \(O(\log p)\) bits.

In rank \(t\le K+1\), perform exact LLL and bounded enumeration with squared radius at most the first reduced row's squared norm. For \(3/4\)-LLL with ordinary size reduction, all Gram–Schmidt squared lengths are at least \(2^{-(t-1)}\) times the first. Every scalar enumeration interval has \(2^{O(t)}\) entries, giving \(2^{O(t^2)}\) nodes with polynomial bit arithmetic. The same bound holds for the stronger reduction parameters in the replay. To address a requested split of total energy \(B\), first return any verified shorter incumbent if the first reduced row is shorter. Otherwise enumerate through \(B\) and test the two grades directly on the original coefficients. This prices each candidate line or plane together with its exact native equation.

## Total acquisition cost

There are \(n-1\) labelled pair sites over the successive single-subword levels. Choosing a total of at most \(K\) sites costs \(\sum_{k\le K}\binom{n-1}{k}\). There are at most \(2^L=n\) pivot-side sequences for a given slope sequence.

Cut the slope sequence into segments immediately after every level with an exception. Within each segment all levels preceding the last are exact factorizations by primitive pairs. More precisely the word at the start equals their tensor product times an integral coefficient vector. The retained literal subword equals that integral vector times the common product of selected pivot components. This follows one level at a time from primitive divisibility. At the last level of the segment take an occurring nonzero ordinary row. Removing the common scalar preserves its slope, so the squared norm of that last primitive pair is at most the squared norm of the integral vector. Consequently the product of all squared slope norms in this segment is at most the squared norm of the starting word, at most \(B\). This also proves the same bound on all visited prefixes of a covered segment. The acquisition can enforce that product test before accepting a slope and reset its budget immediately after an exceptional level. It covers the paths obtained by choosing occurring slopes, even though the priced lattices may also return other valid words.

There are at most \(K+1\) such segments. Let \(D(u,v)=u^2+v^2\) and \(C=\sum D(u,v)^{-2}<\infty\), over nonzero primitive pairs of canonical sign. Convergence follows since a square annulus of radius \(j\) has \(O(j)\) integral sites and \(D\ge j^2\) there. For any exception pattern the number of possible slope sequences of length \(L\) is at most \(B^{2(K+1)} C^L\), by weighting sequences with \(\prod D^{-2}\). The same estimate bounds the intermediate levels up to a polynomial in \(n\). The \(O(B)\) integer pairs in the root menu can be listed in time polynomial in \(B\) and sorted by \(D\). At a given prefix, scanning the sorted menu stops at the first excessive norm. The candidate prefixes, exceptional supports and fixed-rank searches give the stated total. This estimate gives no quasipolynomial numerical slope search for arbitrary binary-height \(B\).

The unshifted native input admits a height-independent shortcut for zero exceptions. Such a word has the exact form \(z\prod_{j=0}^{L-1}(u_j+v_jX^{2^j})\) and energy \(z^2\prod_jD_j\). In the field \(\mathbb F_p\) at least one factor vanishes. If \(p\mid z\), the constant \(p\) is an affordable native word. Otherwise the corresponding two-site word itself is affordable. For each \(j\), compute a shortest vector of the two-dimensional lattice \(u+\omega^{2^j}v=0\bmod p\), with the original squared norm \(u^2+v^2\). This finds an incumbent at least as short as any native zero-exception word, in time polynomial in \(n,\log p,\log(2B)\). At an exact initial split with further exceptions below, the same alternative yields either a native binomial or a native integral lower-field factor of no greater energy. Affine checks after an exceptional split need the joint lattice calculation.

One can also force the lower coordinate to zero at each exceptional pair and carry both original digits there. The other rows then factor as \((u c_i,v c_i)\). In this variant \(q(\text{parent})=D q(c)+q(\text{exceptions})\) and the running product of \(D\) is at most \(B\) along any covered path with nonzero terminal coefficient. The whole slope count improves to \(B^2 C^L\) and leaf rank is at most \(2K+1\). To propagate a zero pin off the exceptional support, force the child to zero whenever a nonzero slope component meets a pinned parent site. The literal-pivot and zero-padded variants can have different covering paths.

For the fixed physical ordering there is also a counting limit. Before imposing the prime, each chart of rank \(t\) contains at most \((2\lfloor\sqrt B\rfloor+1)^t\) affordable words, since its integral columns are nonzero and disjoint. A nonzero word has nonzero integral field norm of absolute value at most \(B^{n/2}\) by the arithmetic–geometric mean inequality in the normalized coefficient metric. For fixed \(\alpha>0\), at most \(O_\alpha(\log(2B))\) rational primes above \(2^{\alpha n}\) can divide that norm. Thus for polynomial \(B\) and polylogarithmic \(K\), only quasipolynomially many primes in this range can have *any* affordable word in the two chart families combined. The same count multiplies by the number of orderings in a prime-independent menu. New prime-dependent structure is needed for broad coverage in this range.

## A native first shell

Take \(n=16,\ p=5992289,\ \omega=4627072,\ B=11\). The literal-pivot search with one exception returns
\[
  1+2X-X^4-X^5+X^8+X^9-X^{12}-X^{13}.
\]
Its two original grades are \(4,7\), their inner product is \(5\), and \(2\delta/\sum g_i^2=6/4\) certifies a slope with at most one exception. Its first slope is \((1,1)\), the exceptional pair is at site zero, and the retained even side has energy four. Its next three slopes are \((1,0),(1,-1),(1,1)\), all exact. A physical meet in the middle independently counted 32 shortest words of squared norm 11 and excluded every smaller energy.

| Search through 11 | Priced lattices | Largest rank | Result |
|---|---:|---:|---|
| Literal pivot, zero exceptions | 880 | 1 | Empty |
| Zero padding, at most one exception | 7,888 | 3 | Empty |
| Literal pivot, at most one exception | 80,272 | 2 | Minimum 11 |

The fixture was selected by factoring norms of small tensor products with one changed coefficient. The solver receives only \(n,p,\omega,B,K\) and the pivot rule. It explores every allowed chart before reporting its best original word. A separate recursion applied to all 32 known shortest words found a minimum of one exception for the literal pivot and two for zero padding. [Executable replay](../code/experiments/transverse_conductor.py)
