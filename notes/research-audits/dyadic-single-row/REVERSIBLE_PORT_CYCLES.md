# Finite-order isometries of the two port maps

Alexander Kolpakov

Let \(\Lambda\) be a lattice of fixed ordinary rank \(D\) with a positive rational Gram matrix. A word consists of records \(y_i\in\Lambda\) with \(a y_i=b y_{i-1}\), where \(a,b\) are fixed integral maps to the same free abelian group. The cost is \(\sum_{i=0}^{n-1}\|y_i\|^2\); write \(y_{i+n}=\sigma y_i\), \(\sigma=\pm1\). If an integral isometry \(J\) of \(\Lambda\) satisfies \(b=aJ\), the nonzero first minimum, including a witness, costs polynomial bit time at fixed \(D\). This works for every cycle length and either seam. The condition can be acquired from the input. [Monic cycle reduction](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) · [Scalar price reversibility](MONIC_CYCLE_REVERSAL.md)

## Sparse changes along a shortest trajectory

Write \(l=\operatorname{ord}(J)\), \(X\) for the shift with the prescribed seam, and \(K=\Lambda\cap\ker a\). For every feasible word its integral changes
\[
                 z=(1-XJ)y\in K^n,\qquad
                 \sum_i\|z_i\|^2\le4\sum_i\|y_i\|^2
\]
obey the displayed bound because \(XJ\) is an isometry. For \(n>l\) and \(K\ne0\), put \(\lambda=\lambda_1(K)^2\). Place a shortest \(w\in K\) on one site and apply \(S=\sum_{j=0}^{l-1}(XJ)^j\). This yields a nonzero feasible word since \((1-XJ)S=1-X^l\) and its \(l\) records lie on distinct sites. Its squared cost is \(l\lambda\). Thus every winner has at most \(4l\) nonzero changes, all in the \(K\)-ball of squared radius \(4l\lambda\).

Compute this ball by ordinary fixed-dimensional SVP and affine CVP: each coset modulo \(qK\), \(q=1+\lfloor4\sqrt l\rfloor\), contains at most one ball point. Enumerate the change positions and their values, including the zero tape. Given a tape, start with unknown \(h=y_{-1}\in\Lambda\) and propagate
\[
 y_i=J^{i+1}h+t_i,\qquad t_{-1}=0,\qquad t_i=Jt_{i-1}+z_i.
\]
The seam is the linear equation \((\sigma I-J^n)h=t_{n-1}\). HNF either rejects this tape or produces its affine lattice of initial records. Completing the square in \(h\) gives one exact affine CVP there with center \(-\sum_i J^{-(i+1)}t_i/n\). A nonzero tape already excludes the zero word. For the zero tape the best nonzero grade is \(n\lambda_1(\Lambda\cap\ker(\sigma I-J^n))^2\) if that kernel has positive rank. This also handles \(K=0\) by itself, including an empty nonzero lattice. If \(n\le l\), solve ordinary SVP in the written kernel of dimension at most \(Dl\).

For \(n>l\) the cost, including every infeasible tape, is \(n^{4l+O(1)}(1+4\sqrt l)^{O(Dl)}\operatorname{poly}_D(\beta)\) for written bit length \(\beta\). Tied optimal tapes and their tied closest vectors describe the full first shell; listing it costs its output size. For the signed dyadic cycle an alternative identity is \(2(1-X^l)^{-1}=\sum_{j<n/g}X^{lj}\), \(g=\gcd(n,l)\), when \(l<n\). The change-tape proof also covers cycles on which this inverse does not exist. [Earlier denominator-two inverse](BALANCED_UNIT_LAG_CYCLES.md#a-signed-inverse-with-denominator-two)

To acquire \(J\), compute an ordinary HKZ basis and enumerate its possible images, one primitive prefix at a time. Orthogonally project the target lattice away from the prefix. A completing isometry must take the next source projection to a shortest target projection of the same length. Reject unequal minima; list all ties using fixed-dimensional lattice packing and exact CVP. Each such projection and the prescribed pairings with the previous images fix a unique real lift. Test its lattice membership and prefix primitivity. At a full basis check unimodularity, the Gram matrix, and \(aJ=b\). There are at most \(3^D\) shortest nonzero projections at each step by the disjoint half-radius balls bound. The number and order of integral isometries are bounded solely in \(D\): their finite group embeds in \(\mathrm{GL}_D(\mathbb F_3)\) since the principal level-three subgroup is torsion free. Rational projections, lifts and ordinary sums of squares have polynomial bit length at fixed dimension. [Exact Euclidean SVP and CVP](https://doi.org/10.1137/100811970)

## A measurable solver for arbitrary independent scalar ports

Let \(G\) be the original Gram matrix, and put \(A=aG^{-1}a^\mathsf T\), \(B=bG^{-1}b^\mathsf T\), \(C=aG^{-1}b^\mathsf T\). For independent scalar ports \(AB-C^2>0\). Adding \(t(a^\mathsf Ta-b^\mathsf Tb)\) to \(G\) preserves all closed-word grades by telescoping. The ratio of the new determinant to the old is \(1+t(A-B)-t^2(AB-C^2)\). The rational maximizer \(t=(A-B)/(2(AB-C^2))\) lies inside the positive definite interval containing zero. The derivative of the log determinant there gives equal dual norms of \(a,b\) for the new Gram \(G_*\). The rational \(G_*\)-orthogonal reflection with normal \(G_*^{-1}(a-b)^\mathsf T\) exchanges the two covectors. It supplies \(b=aJ\), \(J^2=I\), at polynomial bit cost.

Use the resulting physical norm on individual records and replace \(K\) in the change bound by \(K'=\ker a\cap(\Lambda+J\Lambda)\). For \(K'\ne0\) compute its squared minimum \(\lambda'\). At any cutoff \(B_0\) enumerate at most \(\lfloor4B_0/\lambda'\rfloor\) changes, each of cost at most \(4B_0\). This time impose \(J^{i+1}h+t_i\in\Lambda\) for every site together with the seam by integer elimination, then apply the same CVP. A zero tape uses the homogeneous intersection of all these conditions. When \(K'=0\) it is the only tape. A written basis of the full cycle kernel gives a positive cap or detects rank zero. After clearing rational grade denominators, doubling an integer cutoff and stopping at the first occupied one prices the true minimum \(\mu\) in
\[
 [\,n(1+\mu/\lambda')^{O(D)}\,]^{O(1+\mu/\lambda')}
              \operatorname{poly}_D(n,\beta)
\]
bit operations. At the first occupied cutoff retain the cheapest word over all tapes. In particular this is strict quasipolynomial for \(\mu/\lambda'=O(\log n)\). This ratio is a measured condition; \(J\Lambda\) may differ from \(\Lambda\).

## Two alternating locally symmetric edges can encode the original minimum

For an arbitrary uniform source \((a,b,\Lambda)\) on an even cycle, take \(E=\Lambda\oplus\Lambda\) with its orthogonal sum metric. Define
\[
 A(u,w)=(au,bw),\qquad B(u,w)=(bu,aw).
\]
If \(P\) swaps the two readings and \(J\) swaps the two records, then \(B=PAJ\). Alternate the input/output port pairs \((PA,B)\) and \((A,PB)\). Each individual site has \(b_i=a_iJ\). Consecutive readings agree precisely when the original, ungauged \(A(u_i,w_i)=B(u_{i-1},w_{i-1})\) holds; the swaps cancel also at the seam since \(n\) is even. The \(u\)-word follows the forward source cycle. Reversing the indices of \(w\) gives another independent forward source word with the same cost and seam. Hence the doubled lattice is the orthogonal direct sum of two copies of the source, and each minimum decodes by taking its unique nonzero copy and reversing it if needed. The change proof requires \(b_{i-1}=a_iJ\) across a link. Individual site equalities \(b_i=a_iJ\) in this alternating construction alone do not imply it.

There is also a sharp support limitation on the [true unary compiler example](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-limitation-that-persists-when-the-packing-weights-can-change). For \(m=s^n+1\) and even \(s\ge6\), a winning first track is \(x_i=s^{n-1-i}\); all winners are its signed shifts. At the \(n-1\) regular sites where \(x_{i-1}=s x_i\), the full physical record is
\[
        x_i\left(1,\ (s+\lambda_1t^2)/m,\ t(s-\lambda_1)/m\right)
\]
in the notation of the compiler. On each of the \(n-2\) consecutive regular links the two nonzero records differ in length by a factor \(s\) in **every** common positive metric. Thus even choosing an isometry separately on every link leaves at least \(n-2\) nonzero changes. The rational gauging construction therefore need not have a small support budget on compiled inputs. This control concerns jump enumeration and leaves the explicit binomial example's closed-form optimizer intact.
