# Arbitrary unary SVP on a known four-lane plane

An arbitrary dyadic marked unary shortest-vector instance reduces, in zero-error expected polynomial bit time, to one unweighted four-lane prime dual whose winning plane is given by two fixed integer equations. One exact minimizer of the dual solves the source instance. Conversely, a unary optimizer solves these four-lane instances by packing the plane into a single ideal. There is a weaker sufficient oracle for a strict quasipolynomial algorithm. On each such public row it need only return polynomially many opposite-place points, one of which is attained by a minimum. The reduction below also works with one extra hyperplane per proposed point. The rank-four graph and the question of selecting a point in its opposite image arose in discussion with Trace. [Four-lane graph and exact replay](POSITIVE_DIMENSIONAL_OPPOSITE_FIBERS_WITH_TWO_WINNING_LINES.md) · [Prime sampling in a prescribed shape](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

## One exact optimizer

Write the source field as \(K'=\mathbb Q(\theta)\), \(\theta=\zeta_{4n}\), of degree \(m=2n\), and the lower field as \(K=\mathbb Q(\zeta)\), \(\zeta=\theta^2\). Take \(n\ge2\) dyadic. Degrees one and two can be solved directly. A marked unary input has a polynomial-bit field chart consisting of a fractional ideal \(I\) and a totally positive \(\alpha\in (K')^+\). Its squared grade is \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/m\). One can use any written nonzero vector to identify its rational mark orbit with \(K'\), pull back the integral lattice, and recover \(\alpha\) by the trace pairing. Clear the source Gram denominator and price a nonzero basis vector to obtain an integral upper bound \(B_0\) on the minimum. Choose \(\rho=1+1/(16(B_0+1))\), so \(\rho^2 B_0<B_0+1\).

Apply the narrow sampler to \(I^{-1}\) with weight \(\alpha^{-1}\). It gives a degree-one prime \(D'=d I^{-1}\) of rational norm \(q\) and the element \(d\). Thus \(Y=(D')^{-1}=d^{-1}I\). The positive ratios \(|d|^{-2}/\alpha\) at the embeddings have maximum at most \(\rho\) times their minimum \(l\). In particular
\[
             lq_\alpha(x)\le q_0(d^{-1}x)\le \rho lq_\alpha(x).
\]
Write \(Q'=\bar D'\), let \(\kappa=\theta\bmod Q'\), and put \(a=\kappa^2\), \(Q=(q,\zeta-a)\), \(D=\bar Q\). The upper prime comes with its coordinate evaluation. Interleaving even and odd coefficients identifies \(Y\) isometrically with the dual of the row \((1,\kappa)\) over \(K\). Indeed the corresponding primal ideal consists of \(u+\theta v\) with \(u(a)+\kappa v(a)=0\), and the coefficient dual of \(Q'\) is \((\bar Q')^{-1}\). The degree-one primes split completely, and \(\kappa\) has order \(4n\).

For integers \(b,A,C\) use the map and squared scale
\[
  M(u,v)=(bu,bv,Au+Cv,-Cu+Av),\qquad T=b^2+A^2+C^2.
\]
First take \((b,A,C)=(4,5,2)\). Form the unweighted dual \(X\) of the public row
\[
           (1,\kappa,(A+C\kappa)/b,(-C+A\kappa)/b)\pmod q
\]
at \(Q\). Its lanes lie in \(D^{-1}\) and their polar parts at \(D\) have the direction given by this row. Thus \(M(Y)\subset X\). Both residuals
\[
             b x_3-Ax_1-Cx_2,\qquad b x_4+Cx_1-Ax_2
\]
are integral on \(X\), and each has squared grade at most \(Tq_0(x)\). A nonzero integral word has squared grade at least one. If both residuals vanish then \(x=M(u,v)\) for \((u,v)\in Y\). To see integrality after division by \(b\), use \(q\nmid b\) and invert the matrix with rows \((A,C),(-C,A)\) modulo \(b\), since \(\gcd(b,A^2+C^2)=1\). At \(D\) division by \(b\) preserves the required two-lane coupling. Consequently every word outside this graph costs at least \(1/T\), and \(q_0(M(u,v))=Tq_0(u+\theta v)\).

The coefficient cube has determinant one, so \(Y\) has squared determinant scale \(q^{-1/n}\). Minkowski gives \(\mu(Y)\le m q^{-1/n}\). Enlarge the public sampler's lower norm cutoff so \(\rho T^2 m q^{-1/n}<1\). For this fixed graph it suffices to prescribe a lower bound \(O(m^2)\) on \(\log q\) for all explicit size tests below. The sampler has \(\log q\) polynomial in the original written size. Comparing the full graph with the outside lower bound now gives
\[
    \mu(X)=T\mu(Y),\qquad
    \operatorname{Min}(X)=M\operatorname{Min}(Y),\qquad
    X_{0<q_0\le\rho\mu(X)}=M\big(d^{-1}\operatorname{Min}_{q_\alpha}(I)\big).
    \tag{1}
\]
The last identity uses the integral gap. Each source winner maps to grade at most \(\rho\mu(Y)\) in \(Y\). A higher source grade maps to grade at least \(l(\mu(I)+1)>\rho^2l\mu(I)\ge\rho\mu(Y)\). Therefore one minimum of \(X\) decodes through \(d(x_1+\theta x_2)/b\) and the field chart to an original winner. A through-cap list at the last cutoff recovers every original tie, with its output cost. Raw transformed grades can split ties. All maps, the lower cutoff and the public row have polynomial written bit size. The sampler verifies the ideal and archimedean inequalities on each accepted output. [Source grade gap and chart](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#binary-height-and-the-source-grade-gap)

## How large the normalized minimum can be forced to be

Let \(g(L)\) denote the squared determinant scale and \(H=\mu(I)/g(I)\), where \(g(I)=(NI)^{2/m}\operatorname{GM}(\alpha)\). AM–GM on any nonzero \(x\in I\) gives \(H\ge1\), using the positive integer \(|Nx|/NI\). Minkowski gives \(H\le m\). Since \(g(Y)/g(I)\) is the geometric mean of \(|d|^{-2}/\alpha\), one has
\[
       H/\rho\le h_Y:=\mu(Y)q^{1/n}\le\rho H .
\]
Further, \(g(X)=q^{-1/(2n)}\). With \(b=4\), (1) implies \(\mu(X)/g(X)=45h_Y q^{-1/(2n)}\). Thus the fixed graph already realizes the full search reduction even when the normalized output minimum is small.

For any computable upper bound \(H\le U\le m\), choose \(b\) to be the largest power of two at most \(q^{1/(4n)}/(8U^{1/4})\). Take \(A=b+1\), \(C=b-2\), and choose \(q\) tall enough for \(b\ge4\). Coprimality still holds and \(2b^2\le T<4b^2\). The inequalities \(\rho T^2\mu(Y)\le\rho^2/256<1\) prove (1) on this chart, and
\[
                    \frac{\mu(X)}{g(X)}=\Theta(H/\sqrt U).
\]
The elementary choice \(U=m\) needs no estimate of a shortest word and gives order \(\sqrt n\) on every linear-normalized source. For this certificate, \(T^2\mu(Y)<1\) itself implies \(\mu(X)/g(X)<\sqrt{h_Y}\). A bank indexed by the \(O(\log m)\) dyadic guesses from one to \(m\) includes an upper bound within a factor two of \(H\), giving order \(\sqrt H\) on that branch. If a search oracle handles every row in that bank, any returned true optimizer lying on the graph decodes correctly, since the graph already contains all of \(M(Y)\). The fixed graph suffices for all of the following recursion.

## Completing a polynomial list of opposite directions

Suppose a uniform algorithm on the fixed-graph compilations above returns at most \(m^c\) projective points at \(Q\), one containing a shortest word's image there. The constant \(c\) is independent of the input height, and the allowed time is \(\exp(O(\log^2(2m)))\) times a fixed polynomial in the written size. Assume the hit guarantee on every accepted compilation of **any** unary input. Alternatively the algorithm may return that many hyperplanes, with one containing a winner and restricting nontrivially to the known two-dimensional graph over \(\mathbb F_q\). Intersecting such a hyperplane with the projective graph gives one point. A point on any specified pair of native lanes also suffices, since each two-row minor of \(M\) is nonzero modulo a sufficiently tall \(q\).

Return to the two-lane \(Y\). For each proposed point \([s:t]\), impose \(s\,v(Q)-t\,u(Q)=0\) by integral normal form. A word of subunit grade in \(Y\) is nonintegral in both active lanes and is a unit in both at \(Q\): a nonzero element of \(QD^{-1}\) has squared grade at least one by AM–GM. Consequently projective reduction at \(Q\) is defined on every shortest word once \(m q^{-1/n}<1\).

For two members of the constrained lattice the determinant \(uv'-u'v\) lies in \(QD^{-1}\). At \(D\) choose a local generator of \(D^{-1}\) and a basis extending the common polar direction. Only that direction can contribute a pole, so the determinant has at most a simple pole. The extra relation at \(Q\) forces a zero. At all other places the entries are integral. If both vectors have squared coefficient grade less than one, Hadamard at the embeddings and AM–GM give \(\lvert N_{K/\mathbb Q}(uv'-u'v)\rvert<1\). Every nonzero element of the norm-one ideal \(QD^{-1}\) has absolute norm at least one. The determinant vanishes.

Choose a rational squared cap \(H_0\in[m q^{-1/n},2m q^{-1/n}]\), and enlarge the original lower norm cutoff so \(2^{2n}H_0<1\). Compute an ordinary \(3/4\)-LLL basis for the constrained lattice and keep the prefix through the last squared Gram–Schmidt length at most \(H_0\). All members through the cap lie in this prefix span by the last nonzero coefficient. Size reduction and the Lovász inequalities bound the squared lengths of its basis vectors by \(2^{2n}H_0\). The determinant argument makes its \(K\)-rank at most one, also on a false point. Skip zero prefixes. Intersect \(Y\) with each resulting \(K\)-line, retaining the induced original coefficient metric. This is an ordinary rank-\(n\) unary marked lattice. Solve its unary SVP recursively and compare all resulting words back in \(Y\). Each is a legitimate competitor and the hitting point captures a global minimum. [Two-site determinant readout](RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md#one-ratio-modulo-the-smaller-prime-suffices-for-a-rank-reduction)

At each node apply marked SVP height compression before compiling the new unary source. In rank one the saturated space in that theorem is the entire rational source. The compressed instance has \(O(m^8)\) bits and its winning words lift exactly by the retained injection. The compiled prime and temporary sections then have sizes polynomial in the current degree, uniformly over branches. Recursive calls return one local winner, which is compared in the parent's uncompressed metric. Carry each lift just one edge at a time. The product of the bounds on branching down degrees \(m,m/2,\ldots\) is \(\exp(O_c(\log^2(2m)))\). Consequently the zero-error expected time, including every false point and each accepted prime sample, is
\[
                  \exp(O_c(\log^2(2m)))\,\operatorname{poly}(S)
\]
for original input bit length \(S\), assuming a deterministic or zero-error selector with the stated cost. Conversely an exact unary optimizer applied to \(Y\) returns one winning point of the public graph by reduction at \(Q\). The unconditional reduction thus locates the remaining selection problem. The public plane, its positive-dimensional parameter fiber, and the guarantee that every winner lies on it supply no such uniformly priced list on arbitrary unary inputs. [Marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)
