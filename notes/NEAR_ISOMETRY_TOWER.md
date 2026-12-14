# Recognizing a small subfield that contains an exact shortest vector

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\). A rank-one integral Gram matrix and scalar action give a fractional \(O_K\)-ideal \(I\) and totally positive \(\alpha\in K^+\) by rational linear algebra. Write \(q(x)=\operatorname{Tr}_K(\alpha x\bar x)/n\). Let \(F=\mathbb Q(\zeta_{2n}^{\,t})\) have degree \(m=n/t\ge2\), with \(t>1\), and put \(\tau(\zeta)=\zeta^{1+2m}\), a generator of \(\operatorname{Gal}(K/F)\). Write \(\operatorname{av}\) for the normalized absolute trace.

**Theorem.** Suppose some \(w\in K^\times\) and fractional \(O_F\)-ideal \(A\) satisfy \(I=w A O_K\). Put \(\beta=\alpha w\bar w\) and \(\beta_0=t^{-1}\operatorname{Tr}_{K/F}\beta\). Suppose \(\operatorname{av}(\beta/\tau\beta)\le 17/10\) and \(2\beta\ge\beta_0\) at every real embedding. A bounded-error quantum algorithm recognizes this condition from the input and the subfield alone and recovers suitable \(w,A\). The original minimum is exactly the minimum of \(A\) with weight \(\beta_0\). Every minimizing vector is \(\zeta^j w a\) for a child minimizer \(a\) and \(0\le j<t\). For \(m=O(\log^2(2n))\) this gives all shortest vectors in \(n^{O(\log(2n))}\operatorname{poly}(\ell)\) time, where \(\ell\) is the written input length. One can try all standard dyadic subfields in this bound.

## Finding the change of coordinates

In \(K^+\) form the fractional ideals \(\nu=\alpha N_{K/K^+}(I)\) and \(D=\nu/(\tau\nu)\). The absolute norm of \(D\) is one. If a suitable \(w\) exists, \(d=w/\tau w\) satisfies
\[
 (d)=I/(\tau I)=J,\qquad b=\frac{\alpha d\bar d}{\tau\alpha}=\frac{\beta}{\tau\beta},\qquad (b)=D .
\]
List all totally positive \(b\in D\) of mean at most \(17/10\) by the scalar search. Its norm parameter is one, regardless of the determinant of \(I\). Check \((b)=D\). For each such \(b\), compute an element \(d\) generating \(J\) with \(d\bar d=b\,\tau\alpha/\alpha\) by prescribed-generator testing, discarding failures. Every other solution differs by a unit of absolute value one at every embedding, hence by one of the \(2n\) roots of unity. Try all these choices and retain those with \(N_{K/F}(d)=1\). [Scalar search and determinant certificate](TRACE_BOUND_EXACT_SVP.md) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3)

For each retained \(d\), solve \(w=d\,\tau w\) by rational linear algebra. Hilbert's Theorem 90 gives a nonzero solution and all nonzero solutions differ by a multiplier in \(F^\times\). Compute \(A=(I/w)\cap F\) by lattice intersection and check \(I/w=A O_K\) by Hermite normal form. Compute \(\beta,\beta_0\) from this \(w\) and test \(2\beta\ge\beta_0\) by real algebraic sign tests. Replacing \(w\) by \(f w\) for \(f\in F^\times\) multiplies \(\beta,\beta_0\) by \(f\bar f\) and replaces \(A\) by \(A/f\). Thus an arbitrary nonzero kernel vector preserves both tests. Every promised chart supplies one of the enumerated \(d\), and every accepted chart has verifiable equations, signs and mean.

For a narrower profile the quotient \(D=I/\tau I\) also gives a deterministic classical test. In the rank-\(n/2\) real lattice \((D\bar D)\cap K^+\), nearest plane recovers \(|w/\tau w|^2\) when its length distance to \(u=\tau\alpha/\alpha\) in \(q_{u^{-2}}\) is below \(2^{-(n/2+1)/2}\). Prescribed generation and the same fixed-space test then give the chart. [Deterministic quotient decoding and complete affine lists](research-audits/dyadic-single-row/STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md#all-masks-above-one-prepared-prime)

## Why the child gives every shortest vector

In \(I/w=A O_K\), write \(z=\sum_{j=0}^{t-1}\zeta^j z_j\), \(z_j\in A\). The powers form a relative integral basis and are orthogonal for the trace with weight \(\beta_0\in F\), since the quotient of distinct powers has relative trace zero. A word with one nonzero coordinate has original squared length \(Q(z_j)=\operatorname{Tr}_F(\beta_0 z_j\bar z_j)/m\). Also \(2\beta-\beta_0\) is strictly positive everywhere. Its relative trace is \(t\beta_0>0\), and a nonzero field element has no zero embedding. Consequently every nonzero \(z\) satisfies
\[
 q(wz)>\tfrac12\sum_j Q(z_j).
\]
A word with two or more nonzero coordinates costs strictly more than the child minimum. A single child minimizer attains that minimum.

The scalar list uses fixed polynomial degree and one quantum quasipolynomial filtration. Subsequent field, sign and lattice calculations before child enumeration have polynomial bit cost. There are \(O(n)\) candidates for \(d\) per scalar. For the child, the deterministic Voronoi cell algorithm lists all Voronoi relevant vectors in \(2^{O(m)}\operatorname{poly}(\ell)\) time. Every shortest vector \(v\) is relevant. If a vector \(u\ne\pm v\) in its coset modulo twice the child lattice had length at most that of \(v\), the nonzero vectors \((v+u)/2,(v-u)/2\) would have squared lengths summing to at most the squared minimum, which is impossible. The Voronoi coset criterion now applies. Retain the least squared length and its ties, then return their \(t\) rotations. For \(m=O(\log(2n))\) elementary LLL reduction and sphere enumeration also suffice in the stated bound. [Micciancio and Voulgaris, deterministic single-exponential algorithms](https://eccc.weizmann.ac.il/report/2010/014/)

## A family beyond every fixed determinant ratio

Take \(m=4^j\), \(n=2^{2^j}\), and \(t=n/m\ge4\) for sufficiently large \(j\). In \(F\) take \(A\) with \(A\bar A=O_F\) whose canonical squared minimum \(\mu_0\) is of order \(m\). Such ideals exist with polynomial input size by the class count. In \(K\) take \(I=A O_K\) and \(\alpha=4+\zeta+\zeta^{-1}\). Rational field gauges with the corresponding metric change, and integral basis changes, preserve the example. [Existence and size of the lower-field ideals](IDEAL_CLASS_MINIMUM.md)

Every conjugate of \(\alpha\) is strictly between 2 and 6, and \(\beta_0=4\) for \(w=1\). Thus the test for words with several nonzero coordinates holds. The conjugates of \(b=\alpha/\tau\alpha\) lie between \(1/3\) and \(3\), with geometric mean one. The secant bound for the exponential on \([-\log 3,\log 3]\), averaged over their logarithms, gives \(\operatorname{av}(b)\le(3+1/3)/2=5/3\). The integral parent has minimum \(4\mu_0\) and determinant scale \(g=(\det G)^{1/n}\) equal to the geometric mean of the conjugates of \(\alpha\). Hence \(\mu/g=\Theta((\log n)^2)\).

The parent is indecomposable as an ordinary Euclidean lattice. For a child minimizer \(v\), its \(n\) consecutive rotations are parent minimizers and span \(K\) over \(\mathbb Q\). Consecutive rotations have pairing \(\mu_0\), since the relative traces of \(\zeta\) and \(\zeta^2\) vanish. In an orthogonal decomposition, each shortest vector belongs to a single summand, and consecutive rotations would belong to the same one. Their span exhausts the lattice space.

The exact conductor involution \(\sigma(\zeta)=-\zeta\) sends \(\alpha\) to \(8-\alpha\). The ideals \((\alpha)\) and \((8-\alpha)\) share no odd prime divisor. At the unique prime over two in \(K\), normalized by \(v(1-\zeta)=1\), one has \(v(1+\zeta^2)=2\) and \(v(4)=2n\), hence \(v(\alpha)=2\). Since \(|N_K(\alpha)|>2^n\), the ideal \((\alpha)\) has an odd divisor. The polarization ideal \(\alpha I\bar I=(\alpha)\) is therefore moved by \(\sigma\), precluding a semilinear isometry for this involution. [Exact isometry criterion](ISOMETRY_TOWER_RECOGNITION.md)

One may also search recursively for binary subfield charts, retaining the child as a sublattice in the original coordinates. A complete chain gives quasipolynomial exact SVP even on an explicit indecomposable family with \(\mu/g=\Theta(n^{0.100031\ldots})\). [Binary chain theorem and bit bounds](RECURSIVE_NEAR_ISOMETRY.md)

## An independent degree-32 check

Use the coefficient ideal in degree eight obtained by evaluating at \(3\bmod17\), extend it to degree 32, and give it weight \(4+\zeta+\zeta^{-1}\). Exact rational enumeration in the original 32-dimensional metric gives minimum 12 and 128 minimizers. They agree with the four rotations of all 32 child minimizers of squared coefficient length three. The mean distortion is exactly \(817711551/708158977<17/10\). The replay verifies positive definiteness of the metric difference, and recovers the eight-dimensional fixed space after the gauge \(u=2+\zeta\). It tests the structural certificate by classical arithmetic. [Exact replay](../code/experiments/near_isometry_tower.gp)
