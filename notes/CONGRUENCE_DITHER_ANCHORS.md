# Short original fibers from modular guide images

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two, and use the squared coefficient norm \(q\). Fix the native map \(\sigma:R\to\mathbb F_p,\ \sigma(X)=\omega\), at a specified split prime. A named fiber query supplies every integral \(y\) of squared length at most a given cap and with a specified value of \(\sigma(y)\). The two constructions below choose queries from guides obtained using the full prime and root. The guide words may all have higher energy than the answer.

## A modular pattern gives a smaller fiber

Let \(a\in R\) have \(\sigma(a)\ne0\), let \(T\) be multiplication by \(a\), and put \(S=T^{-1}\) as a rational coefficient matrix. An input candidate \(r\bmod aR\) for the residue of a desired word fixes the vector \(\theta=\{Sr\}\) of fractional parts. For \(0\le t<1\) form

\[
 e(t)=T\bigl(\theta_i-\mathbf 1_{t<\theta_i}\bigr)_{i<n}.
\]

This vector is integral since \(T\theta=r-T\lfloor Sr\rfloor\). It represents \(r\bmod aR\), and there are at most \(n+1\) different vectors. Compute all of them by sorting the rational \(\theta_i\) and using the distinct interval starts, including zero. Even a modulus of large numerical size gives only this many thresholds.

For a desired \(f\equiv r\bmod aR\), set \(y(t)=(f-e(t))/a\). Then each coordinate \(y_i(t)\) rounds \((Sf)_i\) up with probability \(\theta_i\) and down otherwise. The same threshold is used for every coordinate. This dependence has no effect on the expected sum of the squares. In particular,

\[
 \mathbb E_t q(y(t))
   =q(Sf)+\sum_i\theta_i(1-\theta_i)
   =\sum_i H((Sf)_i),
\]

where \(H\) is the convex, even, piecewise-linear interpolation of \(j^2\) at integers \(j\). Every row and column absolute sum of \(S\) equals \(c=\|a^{-1}\|_1\), because this matrix is signed negacyclic. If \(c\le1\), view \((Sf)_i\) as a convex combination of signed integers \(f_j\), with weights \(|S_{ij}|\), and put any remaining weight at zero. Jensen's inequality and the column sums give \(\sum_iH((Sf)_i)\le c\,q(f)\). One can also use the pattern-specific cap \(\lambda B+\sum_i\theta_i(1-\theta_i)\), for any certified \(S^\mathsf{T}S\preceq\lambda I\).

For an original target \(\sigma(f)=s\) and cap \(q(f)\le B\), price the query

\[
       \sigma(y)=\frac{s-\sigma(e(t))}{\sigma(a)},\qquad
       q(y)\le\left\lfloor
           \min\left(c B,\lambda B+\sum_i\theta_i(1-\theta_i)\right)
                   \right\rfloor .
\]

Omit the \(c B\) term if \(c>1\). At least one threshold reaches every affordable \(f\) in the supplied residue class. For each returned lift, reconstruct \(f=e(t)+ay\) and test the original cap and any nonzero requirement. The union is the exact affordable part of that class. An empty union certifies that the entire class can be removed. The prime condition at every named query is the original evaluation map, even though the proposed class came from a different modulus. The arithmetic cost per threshold is polynomial in the written bit sizes.

For \(a=D\) a positive integer coprime to \(p\), take \(r_i\in[0,D)\). The cap is at most

\[
       \min\left(\left\lfloor\frac B D\right\rfloor,\
           \left\lfloor\frac{B+\sum_i r_i(D-r_i)}{D^2}\right\rfloor\right).
\]

At the first shell \(B=\mu(P)\), a query with \(D\ge5\) has at most one lift, since the squared length of a difference of two lifts would be at most \(4B/D<\mu(P)\). For \(D=3\) the centroid inequality gives at most three lifts. These bounds are on the output sizes. The cost of obtaining a named lift remains separate.

This per-query size bound also applies to nonscalar \(a\) when \(c<1/4\). For example, take an integer \(A\ge5\) with \(A\ne\omega\bmod p\). In the cyclotomic ring \((A-X)^{-1}=(A^{n-1}+A^{n-2}X+\cdots+X^{n-1})/(A^n+1)\), giving \(c<1/(A-1)\).

At sufficiently high precision the lift needs no separate fiber solver. Use the coordinatewise centered version of \(\theta\) in the definition of \(e\). If the resulting \(y_i\ne0\), then \(|(Sf)_i|\ge1/2\). Thus \(y\) has at most \(\lfloor4\lambda B\rfloor\) nonzero coordinates of magnitude at most \(1+\sqrt{\lambda B}\). Enumerate their positions and values and check the original word. For \(a=D\) this applies with \(\lambda=1/D^2\), and the direct cost is \((n(2+\sqrt B/D))^{O(1+B/D^2)}\). A small guide image with \(B/D^2\) polylogarithmic therefore suffices for an exact quasipolynomial readout on the supplied classes. [Coefficient-residue recovery](SIGNED_JOHNSON_JOIN.md#recovering-a-minimum-from-its-coefficient-residues)

## Enumerating the guide image and reducing the cap repeatedly

For integral input guides \(g_1,\ldots,g_k\), let \(\Gamma\) be their integer span. To test a whole translated family \(r_0+\Gamma\bmod aR\), compute the two lattices \(TR\subseteq TR+\Gamma\) by HNF. Smith coordinates enumerate the image in exactly \([TR+\Gamma:TR]\) classes without listing the elements of the ambient quotient. The index is computed before any queries. With \(M\) classes there are at most \((n+1)M\) named queries. The source can also be a union of small guide spans. For scalar modulus \(D\), for example, try up to \(k\) guides at a time among \(m\) written rows. At most \(\sum_{j=0}^k\binom mj(D-1)^j\) distinct coefficient choices need examination, regardless of their heights. Different rows can be responsible for different patterns.

The same operation works for a nonzero affine target \(s\). If a smaller query has its own guide pattern cover, repeat it, carrying its actual named target. The squared cap decreases by a factor at most \(c\) on each step, and an output is lifted back after each step by \(f=e+ay\) with the original energy checked. A tree of depth \(O(\log B)\), with quasipolynomially many tested patterns per node and \(c\) bounded strictly away from one, has quasipolynomial total cost when \(\log B\) is polylogarithmic in the input size. Such a tree needs coverage of a genuine path to give a target lifting to an original minimum. To certify emptiness it needs coverage of every possible remaining path. The actual modulus can differ between levels.

## Rounding the whole real-valued combination instead

There is a second use of native guides that does not require \(f\) to match any one of their modular patterns. Let \(\Gamma\subseteq P=\ker\sigma\), choose a positive denominator \(D\) coprime to \(p\), and let \(U(v)\) be coordinatewise nearest-integer rounding with a translation-invariant tie rule. Consider all anchors \(U(g/D)\), \(g\in\Gamma\), with no height limit on the numerator \(g\). If \(g-g'\in D R\), then

\[
 U(g/D)-U(g'/D)=(g-g')/D\in P .
\]

Thus it suffices to enumerate the image of \(\Gamma\bmod DR\). For each representative \(g_0\), make one named query, using the key of \(u=U(g_0/D)\) and the chosen cap \(h\). All outputs \(y\) of that query give translated lattices

\[
     u-y+\{\gamma/D:\gamma\in\Gamma\cap DR\}\ \subseteq P .
\]

Conversely every \(f\in P\) with \(q(U(g/D)-f)\le h\) for some \(g\in\Gamma\) is in one of these lattices. Optimize the actual squared coefficient norm in each of them, excluding the physical zero. The extra dimension is at most \(\operatorname{rank}\Gamma\). This prices the entire unbounded numerator family, without an arrangement of all roundings at a cap-dependent height. It applies to an affine translate of the physical query after subtracting the prescribed target in the direct syndrome equation.

For example, with an upper bound \(\rho\) on the covering radius of \(\Gamma\) in \(V=\mathbb R\Gamma\), every \(f\in P\) with

\[
              4\bigl(\operatorname{dist}(f,V)^2+\rho^2/D^2\bigr)\le h
\]

is recovered by the rounded-anchor queries. Choose \(g/D\) within \(\rho/D\) of the orthogonal projection and use the coordinatewise fact \(\|U(v)-f\|_2\le2\|v-f\|_2\) for integral \(f\). This is one sufficient condition. A query may also succeed well beyond this certified geometric region. If the translated lattices have no nonzero member through \(B\), the full stated region has no native word through \(B\). For small rank the exact affine optimization costs \(2^{O(k^2)}\operatorname{poly}(\text{written bits})\). For example, use LLL and Babai's upper bound for each projected prefix. Its last Gram–Schmidt length bounds every earlier one within \(2^{O(k)}\), so one can branch on \(2^{O(k)}\) positions and recursively optimize each prefix. If zero is in the coset, the corresponding homogeneous shortest-vector search uses a shortest written row as a nonzero upper bound.

## Exact full-prime checks

The replay uses \((n,p,\omega)=(16,4166689,3129791)\). Exact-Gram LLL of the systematic basis with the last pivot gives an incumbent of energy \(15\), and every row has energy at least \(15\). Both searches take the strict improvement cap \(14\) from this incumbent. Neither uses a known minimum, support, set of correct coordinates, or successful lift to choose the queries.

* The modular-image test uses all supports through four of the sixteen native rows modulo three. It examines 34,113 choices, prices 92,940 distinct bounded queries, and recovers four minima. The first has a nonzero correction of energy \(2\) at a certified query cap of \(3\).
* The rounded family uses all pairs of the same native rows and denominator four. Its 1,920 addresses give 878 distinct named keys through cap \(7\) and recover seven minima. The first anchor has energy \(5\); the minimizing word it exhibits lies outside the rational span of its two guides. The original first shell is out of reach of every axis and every nearest-integer rounding of a real multiple of a single written row at that same companion cap, with minimum residual energies \(10\) and \(9\), respectively.

An independent exact split enumeration certifies that there are 32 native words through the strict improvement cap, all of energy \(14\). The finite replay uses split enumeration for the named fibers. The arithmetic theorems bound how many distinct queries are needed when a small modular image or a low-dimensional quantized family covers a minimum. It remains open whether one can obtain such a family on every dense native input. [Exact replay](../code/experiments/congruence_dither_anchors.py)

Projected repairs can bound entire simultaneous modular guide charts, even with large images. [Joint guide ceilings and incumbent moves](COLLECTIVE_GUIDE_CEILING.md)
