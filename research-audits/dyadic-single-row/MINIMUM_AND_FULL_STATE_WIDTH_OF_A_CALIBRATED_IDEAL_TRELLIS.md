# Minimum and full state width of a calibrated ideal trellis

Let $I\bar I=R$ be a canonical unary ideal of degree $n$ with minimum squared coefficient norm $\mu$. The calibrated reading transform gives an integral ideal $J=\bar y I$ with $3\sigma/4\le |g(y)|\le5\sigma/4$ for every complex embedding $g$. In this chart the exact original grade up to $n$ is accessible by a bounded sum-of-squares counter on *attained* integer tapes. The determinant and two-packing methods for orthogonal trellises below are from the earlier tree theorem. We specialize them to the ordered cuts of this transform, including its actual forward energy budget. [Calibrated transform and grade equivalence](DYADICALLY_CALIBRATED_ORBIT_READINGS_AND_EXACT_GRADE_WINDOWS.md) · [Prior determinant and affordable-state bounds](DETERMINANT_BOUNDS_FOR_ORTHOGONAL_TRELLISES_AND_PACKET_NEIGHBORS.md)

Order any partition of the coefficient sites into blocks, allowing interlaced coordinates within a block. Let $E$ be the direct sum of the projections of $J$ to these blocks. It contains $J$ with full rank. At each cut of the order use the state group given by the intersection of the images of the left and the right subsums in $E/J$. Let $W$ be the largest order of such a group.

Group consecutive blocks into $t$ nonempty superblocks of dimensions $b_i$. All cuts between these groups were already cuts of the initial trellis. Denote the coordinate space of group $i$ by $V_i$ and define
\[
 B_i=J\cap V_i,\qquad
 A_i=\operatorname{pr}_{V_i}\bigl(J\cap(V_1+\cdots+V_i)\bigr).
\]
For $p\in A_i$, some earlier contribution $u$ has $p+u\in J$. In $E/J$ the class of $p$ belongs to both images at the preceding cut, and its kernel in $A_i$ is $B_i$. Hence $[A_i:B_i]\le W$, with equality of the lattices for $i=1$. The prefix lattices form a chain with successive orthogonal projected lattices $A_i$, so $\prod_i\operatorname{covol}(A_i)=\operatorname{covol}(J)$ in the Euclidean coefficient coordinates. Therefore
\[
       \prod_i\operatorname{covol}(B_i)\le W^{t-1}\operatorname{covol}(J).
\]

Any nonzero word of $B_i$ has squared Euclidean length at least $(3\sigma/4)^2\mu$, since it comes from an original nonzero word. Minkowski's cube bound in dimension $b_i$ gives a nonzero word of squared length at most $b_i\operatorname{covol}(B_i)^{2/b_i}$. Also $\operatorname{covol}(J)^{2/n}\le(5\sigma/4)^2$, since $I$ is unimodular and multiplication by $\bar y$ has exactly the indicated absolute embedding values as singular values. Multiplying the local inequalities with weights $b_i/n$ gives
\[
         \mu\le \frac{25}{9}\left(\prod_i b_i^{b_i/n}\right)
                         W^{2(t-1)/n}.                              \tag{1}
\]
The same proof works for any invertible real reading transform from a unimodular source to an integral coefficient lattice, with the factor $25/9$ replaced by the squared ratio of its largest to least singular value.

For a concrete consequence assume every original block has dimension at most $\mu/40$. Group until the accumulated dimension first reaches $\mu/8$, then start the next group. Keep the last nonempty remainder, however small. Every $b_i\le3\mu/20$ and $t-1\le8n/\mu$. Since $\mu\le n$, there is more than one group. Equation (1) gives
\[
                         W\ \ge\ (12/5)^{\mu/16}.
\]
In particular the untruncated state-group trellis has exponential width on the known linear-minimum canonical families, for every ordering into logarithmic-size blocks and every calibrated $y$. The estimate uses the actual group intersections. It allows an arbitrary ambient index $[E:J]$ and takes no count of full coordinate boxes. It gives no estimate for the number of state and energy pairs reachable at a prescribed original grade, or for an implicit computation on many states at once. [Existence of canonical high-minimum classes](../../IDEAL_CLASS_MINIMUM.md)

## Prefixes that meet the forward energy budget

Even the grade-$\mu$ trial of the plain forward trellis in the calibrated algorithm reaches exponentially many states on these families. Let $V$ be the span of a prefix of $h$ coordinates and let $P=\operatorname{pr}_V J$. Then $P^\#=J^\#\cap V$ in the usual Euclidean metric. The transform and inverse adjoint, applied to the same unimodular $I$, give
\[
 \lambda_1(J)\ge 3\sigma\sqrt\mu/4,\qquad
 \lambda_1(J^\#)\ge4\sqrt\mu/(5\sigma)
\]
in length units. Hence $\operatorname{covol}(P^\#)$ is at least the volume of an $h$-ball of radius $\lambda_1(J^\#)/2$ by packing. Put $R_0=\sigma\sqrt\mu/3$. Averaging a translate of an $h$-ball of radius $R_0/2$ over $V/P$ and subtracting one point yields at least $\operatorname{vol}(B_h(R_0/2))\operatorname{covol}(P^\#)$ points of $P$ in the centered $R_0$-ball. By inscribing a cube in each of the two balls this count is at least $(4\mu/(15h))^h$.

These projected words give distinct states because their differences have length at most $2R_0<\lambda_1(J)$, whereas equal states would give a difference in $J\cap V$. Every one is a prefix of a member of $J$ and therefore satisfies the group-state tests also at all earlier cuts. Its partial squared energy is at most $\sigma^2\mu/9$, within the grade-$\mu$ trial's cap, and all its digits are within the trial's alphabet. At the first prefix of dimension $h\ge\mu/30$, initial block size at most $\mu/40$ gives $h\le7\mu/120<\mu/15$. The forward table thus reaches at least $4^h$ states there. Completion at the original grade on the opposite side, or an implicit computation with those states, is a further condition. The count concerns forward prefixes and implies no lower bound on finding one completed shortest word.
