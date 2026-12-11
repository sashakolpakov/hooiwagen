# Exact CVP in one order-two class of a free rank-two module

Alexander Kolpakov

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(\pi=1-X\). Given an explicit \(R\)-basis \(b_1,b_2\) of a full-rank module \(L\subset R^2\) and a nonnegative integer \(B\), it is NP-complete to decide whether \(b_2+\pi L\) contains a word of squared coefficient Euclidean norm at most \(B\). The class is always the second basis class \((0,1)\) in \(L/\pi L\simeq\mathbb F_2^2\). It has additive order two and the signed shift fixes it. The reduction uses one deterministic polynomial-time many-one map. It also recovers a source witness from every output word through the stated cutoff.

## Source and construction

Liu, Feng and Pan reduce Exact Cover by 3-Sets to principal-ideal CVP with a supplied \(0\ne g\in R\), target \(T\in R\), and integral squared cutoff \(\Delta\ge0\). They use the ordinary Euclidean norm of the power-basis coefficients at conductor \(2n\). The squared distance from \(T\) to \(gR\) equals \(\Delta\) in YES instances and is at least \(\Delta+4\) in NO instances. Each ideal point through \(\Delta\) decodes to an exact cover. Their separate rank-two successive-minimum reduction uses an additional large tag coordinate. Here one rescales its horizontal generator to make the unrestricted source coefficient available in a single class modulo \(\pi L\). [Liu–Feng–Pan, Theorem 1.1 and §3](https://arxiv.org/html/2608.23828v2#S1.SS1) · [Prior rank-two tag construction, §5](https://arxiv.org/html/2608.23828v2#S5)

Set \(C=2+n\|g\|_1+\|T\|_1+\Delta\) and take
\[
 b_1=(2g/\pi,0),\qquad b_2=(-2T,2C),\qquad B=4(C^2+\Delta).
\]
The identity \(2/\pi=1+X+\cdots+X^{n-1}\) gives \(b_1\in R^2\). The triangular generator matrix has nonzero determinant, so these columns are an \(R\)-basis. Direct expansion gives
\[
 b_2+\pi L=\bigl\{\,\bigl(2(gx-Tz),\,2Cz\bigr):x\in R,\ z\in1+\pi R\,\bigr\}.
\]
In particular the coefficient \(x\) is unrestricted. The class condition is on the tag \(z\) alone.

## Exact value and witness

The choice \(x=0,\ z=1\) costs less than \(8C^2\), and \(B<8C^2\). Every tag \(z\in1+\pi R\) is nonzero. A tag of squared coefficient norm at least two already costs at least \(8C^2\) in the second coordinate. Thus both at the optimum and at every accepted witness the tag is a signed monomial. All \(2n\) signed monomials lie in \(1+\pi R\); multiplication by any of them is an integral isometry of \(gR\). It follows that
\[
 \min_{w\in b_2+\pi L}\|w\|^2
       =4\bigl(C^2+\operatorname{dist}(T,gR)^2\bigr).
\]
The source YES value maps to \(B\) and the NO value is at least \(B+16\). From any witness \(w=(u,v)\) through \(B\), read \(z=v/(2C)\) and return \(T+z^{-1}u/2\). This is the ideal point \(gxz^{-1}\), at squared distance at most \(\Delta\) from \(T\). A minimizing output yields a closest source point. Each source point through \(\Delta\) has one accepted output for each signed monomial tag.

## Encoding and the homogeneous gap

The output has ordinary dimension \(2n\). If \(g,T,\Delta\) have maximum coefficient or integer bit length \(\beta\), the written entries of \(b_1,b_2,B\) have \(O(\beta+\log(2n))\) bits. Convolution by \(2/\pi\) gives coefficients of size at most \(\|g\|_1\); ordinary bases are obtained by taking the \(n\) signed shifts of each column. A physical witness through \(B\) has coefficients bounded by \(\sqrt B\). One verifies the squared norm and \(w-b_2\in\pi L\) in polynomial time by integer lattice membership. This gives NP membership and, with the reduction, NP-completeness.

On these instances the homogeneous partner \(\pi L\) contains \((2g,0)\), of squared norm \(4\|g\|^2<4C^2\). Thus the construction explicitly fails the promise \(\lambda_1(\pi L)^2>B\). It also cannot become a canonical unary ideal at degree \(2n\) by changing the marking on the same metric lattice. Indeed \(\|g/\pi\|\le n\|g\|_1/2<C\). The first shell of \(L\) is therefore horizontal, since any nonzero second coordinate has norm at least \(2C\). Its rotations span the horizontal rational \(n\)-space, a characteristic proper subspace. A unary mark at degree \(2n\) would have irreducible characteristic polynomial \(X^{2n}+1\) and could not preserve this subspace. Hardness for the promised coset, for unary cosets, and for the homogeneous first minimum remain open in this argument. [Valuation-layer reduction and the cost of the individual affine problems](SHORTEST_VALUATION_LAYERS.md)
