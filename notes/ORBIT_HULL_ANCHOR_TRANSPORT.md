# Transporting complete fibers by convex anchor combinations

Let \(L\subseteq\mathbb Z^n\) be the kernel of an additive syndrome \(\sigma\), with ordinary squared length \(q\). At a named integral anchor \(u\), an exact fiber query at cap \(E\) supplies all \(y\) with \(\sigma(y)=\sigma(u)\) and \(q(y)\le E\). Its output is equivalently the list of native differences \(f=u-y\). The following rule uses these lists on entire sets of centers. Its price includes the cost of each complete named query. [Distance-based transport](PHYSICAL_OVERSHOOT_CUTS.md)

## A convex certificate for transport

Choose anchors \(u_j\) and nonnegative integral caps \(E_j\). Set \(m_j=E_j-q(u_j)\), the allowed energy increase at the anchor. For a fixed native word \(f\), the increase
\[
    g_f(x)=q(x-f)-q(x)=q(f)-2\langle x,f\rangle
\]
is affine in \(x\). Suppose an integral first half \(x\) has an affordable partner \(x-f\) through cap \(h\). If nonnegative weights summing to one satisfy
\[
         x=\sum_j\lambda_j u_j,\qquad
         h-q(x)\le\sum_j\lambda_j m_j ,
\]
then \(f\) occurs in at least one of the named lists. Indeed
\[
          \sum_j\lambda_j(g_f(u_j)-m_j)
                =g_f(x)-\sum_j\lambda_j m_j\le0 .
\]
For any anchor with nonpositive term and positive weight, \(u_j-f\) is at its named syndrome and has squared length at most \(E_j\). A complete union of lists therefore prices all native differences represented on the certified set of first halves. If the union contains only zero differences, that entire set can be rejected. A nonzero list difference is genuine even if the given set does not contain a first half representing it. For exact counts or a certified occurrence inside the set, reimpose the physical constraints after reading each difference.

The test for a specified \(x\) is a rational linear program in the coefficients \(\lambda_j\). One can cover a whole prescribed polytope of centers by checking its vertices against the lifted anchor polytope \(\operatorname{conv}\{(u_j,m_j)\}\), including a downward vertical ray for the upper bound on \(h-q(x)\). A known lower grade \(q(x)\ge e_{\min}\) lets the test use the common bound \(h-e_{\min}\). One need not test individual physical words to prove coverage of the polytope.

More generally, allow \(x=\sum_j\lambda_j u_j+d\). If all target differences satisfy \(|\langle d,f\rangle|\le c(d)\), replace \(h-q(x)\) by \(h-q(x)+2c(d)\). This follows by applying the affine identity at \(x-d\). For example, previous exact singleton probes can give strips \(|\langle a_i,f\rangle|\le b_i\). An expression \(d=\sum_i t_i a_i\) gives \(c(d)=\sum_i|t_i|b_i\). Minimizing this expense, jointly with the anchor combination, is again a rational linear program. If all target differences belong to a known linear space, displacements perpendicular to that space are free.

## One list for all signed rotations of an anchor

For the native dyadic ideal, let \(J\) be multiplication by \(X\) in \(\mathbb Z[X]/(X^n+1)\). The signed rotations \(J^i\), \(0\le i<2n\), preserve both the norm and the lattice. Thus a single complete list at \((u,E)\) gives all the lists at \((J^iu,E)\) by rotation. Put
\[
      P_u=\operatorname{conv}\{\pm u,\pm Ju,\ldots,\pm J^{n-1}u\}.
\]
For \(u\ne0\) its membership test is \(\|A_u^{-1}x\|_1\le1\), with the columns of \(A_u\) equal to the first \(n\) rotations. They form a rational basis because multiplication by \(u\) is invertible over the cyclotomic field. The complete list therefore prices every half-pair difference with
\[
             x\in P_u,\qquad h+q(u)-E\le q(x)\le h .
\]
For \(u=c e_0\) and \(c>0\) the polytope condition is just \(\|x\|_1\le c\). A trial cap and an anchor budget give a direct menu of \(c,E\) from the input. The width of each covered set is computable without discovering a shared native residue. Use a digit transfer with grade and \(\ell_1\) counters, and for a specified output \(f\) add the grade of \(x-f\). This certifies the covered physical pairs and supports exact readout once the anchor list is available.

At the same cap near a linear first shell, the convex certificate alone does not remove the need to find a useful center. If all \(E_j\le h+T\) and \(x=\sum\lambda_j u_j\), its coverage inequality implies
\[
          \sum_j\lambda_j q(u_j-x)=\sum_j\lambda_j q(u_j)-q(x)\le T .
\]
Thus one of the vertices is already within squared distance \(T\) of each covered \(x\). The benefit is that the complete list can often be taken through \(h+T\) rather than the cap \(h+T+2\lfloor\sqrt{hT}\rfloor\) from a uniform distance bound. The conclusion about a nearby vertex uses exact full-coordinate convex representation. A separately certified strip residual can give genuinely different covered sets.

## Fractional midpoint and small lists

The argument also applies directly to \(x=f/2\), regardless of whether this center is integral. Here \(g_f(x)=0\). A sufficient condition for \(f\) to occur among the signed rotations of the own-cap list at \(u\) is \(f/2\in P_u\). In fact the support condition
\[
               2\max_{0\le i<n}|\langle J^i u,f\rangle|\ge q(f)
\]
suffices. At the corresponding signed rotation \(u'\), \(q(u'-f)\le q(u')=q(u)\). For axis \(u=c e_0\) this becomes \(2c\|f\|_\infty\ge q(f)\). Thus a known lower bound \(A\) on the largest coordinate of every surviving target through \(B\) permits the anchor \(c=\lceil B/(2A)\rceil\). This selects an anchor before discovering the large coordinate or its sign. Its own-cap query can be near one quarter of the original squared length when the target has a dominant coordinate.

Parity gives another input-generated small-cap menu and controls the gap between the fractional midpoint and integral anchors. [Midpoint parity fibers](MIDPOINT_PARITY_FIBERS.md)

Let \(\mu_0>0\) be a certified lower bound on the squared minimum of \(L\). For \(s\) same-key points at cap \(E<\mu_0/2\), the centroid identity gives
\[
       \frac{\mu_0s(s-1)}2
                 \le\sum_{i<j}q(y_i-y_j)
                 =s\sum_i q(y_i)-q\bigl(\textstyle\sum_i y_i\bigr)
                 \le s^2E .
\]
Hence \(s\le \mu_0/(\mu_0-2E)\). In particular \(E<\mu_0/3\) permits at most two points. At such an own-cap query for \(u=c e_0\), any other point \(y\) has \(y_0\le c-\mu_0/(2c)<-c/2\). There are at most \(c+1\) integer choices for that coordinate. For each choice the remaining squared cap is smaller than \(\mu_0/4\), giving a unique lift in the punctured-coordinate lattice if it exists. This is an input-priced reduction to a list of unique named lifts whenever the appropriate exact bounded-distance routine is available. A short output list alone supplies no decoding algorithm.

## Exact checks on two native inputs

At \(n=8,p=3217,\omega=279\), trial cap \(11\) gives half cap \(6\). Use \(u=2e_0\) and the complete query at cap \(8\). The ordinary query through \(6\) has only the anchor. The enlarged query has eight points and prices every balanced difference with \(\|x\|_1\le2\) and \(2\le q(x)\le6\), by rotating the one list. The replay verifies all 32 realized differences over 128 covered first halves. It recovers every signed shortest vector of energy \(11\) from that region and verifies this is the unrestricted minimum. The nearest orbit vertex of a two-unit first half has squared distance two, for which the distance rule would use cap \(14\). That comparison cap has 52 points at the anchor key.

At \(n=4,p=65537,\omega=16\), the native lattice is \((16-X)\mathbb Z[X]\) since the field norm of \(16-X\) equals \(p\). The identity \(q((16-X)z)=225q(z)+16q((1-X)z)\) shows that its minimum is \(257\), attained exactly by signed monomial multiples of \(16-X\). Indeed \(q((1-X)z)\) is positive and even for nonzero integral \(z\). The anchor \(9e_0\) has own cap \(81\), below the balanced cap \(129\). Its complete fiber contains \(9e_0\) and \(-7e_0+e_1\), displaying the shortest word \(16-X\). These are finite checks of the coverage rules and named-list costs. Uniform input coverage for the dense hard-prime family remains open. [Replay](../code/experiments/orbit_hull_anchor_transport.py)
