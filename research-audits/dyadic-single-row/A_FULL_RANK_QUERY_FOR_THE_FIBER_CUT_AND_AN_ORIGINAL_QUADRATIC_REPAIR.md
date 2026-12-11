# A full-rank query for the fiber cut and an original quadratic repair

The original moment hull procedure tests an exact exclusion inequality from a small affine lattice against its full query. Here is a rational query where every proper replacement range misses that test, regardless of the choice of the replacement covariance. A different original quadratic inequality separates the very same query in polynomial time. The example bounds the specified response to a possible query. It does not show that a particular implementation of the outer ellipsoid algorithm asks this query, or that the input itself is hard. [Original moment hull and per-query pinning](EXACT_ORIGINAL_MOMENT_HULL_SEARCH_WITH_PER_QUERY_COORDINATE_PINS.md)

Take the unary cubic power coordinates in dyadic degree \(n\ge4\). Let \(J\) be the signed cyclic shift, \(B=J+J^{\mathsf T}\), \(m=2n\), and \(L=8m+1\). Set
\[
 G=L I+mB,\quad U=L-1,\quad
 v=0,\quad S=\Sigma={1\over n}\left(I-{B\over 2m}\right).
\]
Both matrices commute with the mark. We have \(\|B\|_{\rm op}\le2\), \(\operatorname{tr} B=0\) and \(\operatorname{tr} B^2=2n\), since neither \(J^2\) nor \(J^{-2}\) has a diagonal entry. Thus \(\Sigma\succeq(1-1/m)I/n>0\), \(\operatorname{tr}\Sigma=1\) and \(\operatorname{tr}(G\Sigma)=U\). Every signed coordinate vector has grade \(L\); every nonzero integer word of larger coefficient squared norm has grade at least \(2(L-2m)>L\). The true minimum is \(L\), and all allowed grades are integers.

Consider any rational PSD replacement with the same mean and original energy. Its range \(W\) is nonzero. Suppose \(W\) is proper. An integral basis \(T\) of the saturated rows annihilating this range has \(n-\dim W\) rows. Its means are zero, so none gives a violated adjacent-integer gap. In fact at the original query every scalar adjacent-integer cut of an integral linear reading has nonnegative expectation, because its mean is zero. The original minimum \(\mu_W\) on the nonzero lattice in \(W\) is at least \(L\). The standard integral row-residual inequality issued by this search is
\[
 h(y)=y^{\mathsf T}Gy-\mu_W+\mu_W\|Ty\|^2 .
\]
Its expectation at the original query is \(U-\mu_W+\mu_W\operatorname{tr}(T\Sigma T^{\mathsf T})\). It is nonnegative for **every** such \(W,T\).

* If \(W\) contains a coordinate axis, then \(\mu_W=L\) and \(T\ne0\). The expectation is at least \(-1+L(1-1/m)/n>0\).
* If \(W\) contains no coordinate axis, every column of \(T\) is a nonzero integer vector. If \(\|T\|_F^2\ge n+1\), then \(\operatorname{tr}(T\Sigma T^{\mathsf T})\ge(n+1)(1-1/m)/n>1\); the expectation is positive.
* The remaining case has exactly \(n\) unit columns. There are fewer than \(n\) rows, so two columns use the same row up to sign. A signed pair of distinct coordinate vectors then belongs to \(W\). Thus \(\mu_W\le2(L+2m)\) and \(\operatorname{tr}(T\Sigma T^{\mathsf T})\ge1-1/m\). The expectation is at least \(L-1-2(L+2m)/m>0\).

The occupied-word alternative also fails at this grade since \(U\) lies below the minimum. Hence the specific row-residual subroutine has to allow a full-rank replacement to resolve this query. In the unary rank bound \(b+8\max(b,1)\), this requires \(b\ge n/9\) when \(n>8\). Neither the estimate nor its proof assumes the order in which the differing columns are fixed. This conclusion concerns the integral row-residual inequality displayed above.

There is a simple repair in the written coordinates. For every nonzero \(y\in\mathbb Z^n\), put \(s=\|y\|^2\). The inequalities
\[
        s\ge1,\qquad 4(s-1)\pm y^{\mathsf T}B y\ge0
\]
are valid. For \(s=1\) the \(B\) term vanishes because the diagonal is zero. For \(s\ge2\), \(|y^{\mathsf T}B y|\le2s\le4(s-1)\). Our query satisfies the first inequality at equality, and \(\operatorname{tr}(B\Sigma)=-1/m\) violates the plus inequality strictly. The same two inequalities certify \(q(y)\ge (L-4m)s+4m\ge L\) on all nonzero words, with equality attained by the coordinate axes. They therefore settle this family's original search directly.

More generally any written symmetric rational zero-diagonal \(B'\) with certified operator norm at most \(c\) supplies the two valid quadratics \(2c(s-1)\pm y^{\mathsf T}B'y\). In particular, at any query with \(\operatorname{tr}S=1\), nonzero off-diagonal entries of \(S\) can be separated using just the corresponding coordinate pair. At this coefficient grade the entire moment polytope of the signed coordinate axes is explicit. These tests can precede the covariance compression without changing the hull. A guaranteeing portfolio of such inexpensive original-coordinate inequalities or favorable pin choices on every input remains to be found.
