# Hardness of the least odd norm with an empty lower prefix

On free rank-two modules over a power-of-two cyclotomic ring, deciding whether a squared coefficient norm of odd parity occurs through a given cutoff is NP-hard under deterministic polynomial-time many-one reductions. The hard pairs have general determinant and satisfy the promise that every positive odd grade below the cutoff is empty. Their entire ordinary first shell is available from the input.

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two, and write \(q_0\) for squared coefficient length. Liu, Feng and Pan map Exact Cover by 3-Sets to an integral target \(T\), a nonzero \(g\in R\) and an integer \(\Delta\ge0\). The squared distance \(s=\operatorname{dist}(T,gR)^2\) equals \(\Delta\) on a positive instance and is at least \(\Delta+4\) on a negative one. Their rank-two tagging lemma identifies a second successive minimum. An earlier order-two variant restricts the tag to a specified affine class. Here the parity of the ordinary Euclidean squared norm itself restricts the tag. [Liu–Feng–Pan, Theorem 1.1 and §5](https://arxiv.org/html/2608.23828v2#S1.SS1) · [Order-two affine variant](RAMIFIED_AFFINE_CVP_COMPLEXITY.md)

Choose the positive odd integer \(C=2(n+1)(1+\|g\|_1+\|T\|_1+\Delta)+1\). Give the module \(L=R(2g,0)+R(-2T,C)\subset R^2\) the ordinary coefficient metric and set \(G=C^2+4\Delta\). Its basis has nonzero triangular determinant. A word with coefficient parameters \(x,z\in R\) has grade
\[
             4q_0(gx-Tz)+C^2q_0(z).
\]
An odd grade requires \(q_0(z)\) odd. The trial \(x=0,z=1\) costs at most \(C^2+4q_0(T)<2C^2\). Every odd tag of grade greater than one costs at least \(3C^2\) by itself. Every minimizing tag is therefore a signed power of \(X\), and division by that tag preserves the lattice \(gR\) and the coefficient norm. Consequently
\[
                        \mu_{\rm odd}(L)=C^2+4s .
\]
Positive instances attain \(G\), negative ones have least odd grade at least \(G+16\), and both have empty positive odd prefix below \(G\). For a physical word \((u,v)\) through \(G\) of odd grade, \(z=v/C\) and \(T+z^{-1}u/2\) give a source ideal point through \(\Delta\). Each such point supplies exactly \(2n\) accepted words. Witness verification uses ordinary lattice membership and squared norm on the written integer coordinates, bounded by \(\sqrt G\). The unrestricted threshold problem is in NP. The reduction, Gram entries and cutoff have polynomial encoding size. The numerical \(C\) and \(G\) are polynomial in the X3C input size for the stated construction. [Source parameters (5)–(7)](https://arxiv.org/html/2608.23828v2#S3.SS2)

The separation from ordinary SVP can be checked on these same instances. Their source generator is \(g=2h(X^2)+2PX\), with \(W=\|h\|_1\) and \(P>4W\). The two terms have disjoint supports. Every nonzero integral coefficient multiplier \(y\) other than a signed root satisfies
\[
 q_0(gy)\ \ge\ 8(P-W)^2\ >\ 4(P^2+W^2)\ \ge\ q_0(g).
\]
The first inequality follows by the triangle inequality for convolution and \(q_0(y)\ge2\). Every word having \(z\ne0\) costs at least \(C^2>4(n+1)^2q_0(g)\). Thus the ordinary first shell is precisely the \(2n\) signed rotations of \((2g,0)\), and \(\mu_{\rm odd}(L)/\mu(L)>(n+1)^2\). The covolume is \(C^n|N(2g)|>1\). The resulting hardness implication concerns the odd threshold with general determinant. The near-minimum promise and the integral unimodular targets in the two search reductions have additional hypotheses. [Vanishing-relative-gap reduction](ODD_NORM_DECISIONS_WITHIN_A_VANISHING_RELATIVE_GAP.md) · [Unimodular odd decisions](DETERMINISTIC_SHORTEST_WORD_SEARCH_FROM_THE_LEAST_ODD_NORM.md)

For a small numerical check take \(n=4,\ g=2,\ T=1+X,\ \Delta=2\). Here \(C=71\). The four closest points of \(2R\) independently choose zero or two in the first two coordinates. All eight signed tags occur, giving 32 words of least odd grade \(5049\). The ordinary minimum is 16.
