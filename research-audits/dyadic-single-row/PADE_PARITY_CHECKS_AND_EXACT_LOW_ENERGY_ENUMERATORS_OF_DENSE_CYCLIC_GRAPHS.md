# Short rational parity checks for exact low-energy enumerators of dense cyclic graphs

Write \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), with the ordinary squared coefficient norm on each of two tracks, and \(L_S(Q)=\{(u,v)\in R^2:v=Su\bmod QR\}\) for a dyadic integer \(Q\ge2\). The input can be the full written multiplier; no short codeword is needed. A test on its first bit certifies the entire low-energy graph and its weight enumerator, independently of all higher bits. A second version reads a folded bit and has mixed physical firsts at growing determinant-normalized grade. Both have families with \(2^{\Omega(n\log n)}\) full modular cut sizes on every ordinary coordinate tree.

The earlier Sidon-digit theorem obtains a binary distance bound from the pairwise overlaps of **one** sparse multiplier. The Hadamard change between the two integral graphs below is also established. Here numerator and denominator are recovered simultaneously from a dense digit, and their joint column intersections certify distance without asking either raw multiplier to be Sidon. The result is a sufficient test for the original cubic objective. [Single-mask Sidon certificate](MEASURING_A_SIDON_DIGIT_AFTER_A_PLANAR_GRAPH_RECONSTRUCTION.md) · [Exact Hadamard fold](HALVING_AND_BINARY_TRELLIS.md) · [Random pure shells and the primitive dyadic layer](RANDOM_BALANCED_DYADIC_GRAPHS_WITH_A_PURE_FIRST_SHELL.md)

## Acquiring and testing a binary row

In \(A=R/2R=\mathbb F_2[X]/((1+X)^n)\) write \(h=S\bmod2\). Seek polynomials \(a,b\) of degrees at most \(\lfloor n/4\rfloor\) with \(b h=a\) in \(A\) and \(b(1)=1\). This is an affine linear system in the binary coefficients. Divide any returned pair by its ordinary polynomial gcd, a unit in \(A\) since it divides \(b\). Verify the modular identity and the unit condition again, and require both reduced masks nonzero. All solutions yield the same reduced rational fraction: their cross products agree modulo \(X^n+1\) and have degree less than \(n\), hence agree over the polynomial ring. A supplied or otherwise acquired verified parity row of unrestricted degrees can also be tested directly. Every codeword in the systematic binary graph satisfies \(au+bv=0\); when \(b\) is a unit this is its exact binary equation.

The \(2n\) labeled columns of this row are the binary cyclic translates of the two masks. Let \(D=\min(\operatorname{wt}(a),\operatorname{wt}(b))\), and let \(\lambda\) be the largest size of the intersection of the supports of two distinct labeled columns, including cross-track pairs at equal offsets. Both integers are obtained by cyclic correlations in polynomial time. In the stated nonzero setting \(\lambda>0\). For a nonzero binary word with \(s\) occupied coordinates, let \(r_i\) count its incidences with check position \(i\). Each \(r_i\) is even, so
\[
             sD\le\sum_i r_i\le 2\sum_i\binom{r_i}{2}
                                \le\lambda s(s-1).
\]
The binary distance is therefore at least \(1+D/\lambda\). Redundant verified circulant rows may be stacked: then \(D\) is the minimum of the two total column weights, and \(\lambda\) the largest total intersection over a pair. Nonnegative rational weights on row blocks preserve the inequality by summing the weighted incidences.

For an actual word outside \(QR^2\), divide both arms by their greatest common rational power of two \(2^j\); here \(2^j<Q\). The resulting pair satisfies the same binary equation and has nonzero binary reduction. Its original squared cost is at least \(4^j(1+D/\lambda)\). Consequently for every squared cap \(E<1+D/\lambda\) the graph and \(QR^2\) have **identical balls**. In particular \(Q^2<1+D/\lambda\) certifies all \(4n\) signed single-axis firsts at grade \(Q^2\). For the ball enumerator use the product of the \(n\) independent per-site factors
\[
       \sum_{z,t\in\mathbb Z} w_{Qz,Qt}\,Z^{Q^2(z^2+t^2)}
\]
and discard terms above \(E\). One can use different symbol weights at different sites. For \(E\) of polynomial numerical size these factors and their truncated product are polynomial-size arithmetic circuits, and any fixed numerical specialization with polynomial-bit symbol weights uses polynomial bit work (clearing a common denominator or processing each factor separately). A fully expanded multivariate coefficient list is charged by its output size.

## Large binary supports with short recoverable rational descriptions

Choose an odd prime \(p>3\) of order \(n^{1/8}\) in magnitude, for example in \([n^{1/8}/16,n^{1/8}/8]\) for sufficiently large \(n\), by elementary prime search. Put \(M=3p+1\) and take the \(p\) exponents
\[
       t_i=i+M(i^2\bmod p)+M^2(i^3\bmod p),\qquad 0\le i<p.
\]
They are distinct, nonnegative and \(O(p^3)\). Equality of two sums of three exponents determines the sums of their three digits separately by the chosen base. In \(\mathbb F_p\) the first three power sums determine the elementary symmetric functions of the three indices by Newton's identities. The indices therefore agree as multisets, with repetitions allowed. In particular distinct ordered nonzero differences are unique (pad equalities of two sums by the same third exponent). Also each value \(2t_i-t_j\) determines the ordered pair \((i,j)\): equality gives equal multisets \(\{i,i,j'\}=\{i',i',j\}\). These assertions persist after retaining any subset. At the lengths below, all relevant differences have absolute value \(o(n)\), so comparison modulo \(n\) gives the same conclusions.

For a unit example use \(a=\sum_iX^{t_i}\), \(b=1+X+X^2a^2\), as binary polynomials. Both are units in \(A\); \(\gcd(a,b)=\gcd(a,1+X)=1\). The support of \(b\) consists of a shifted doubled copy of the support of \(a\), together with two separate extra sites. Between two translates of the original mask, or two of the doubled mask, the nonzero-shift intersections have size at most one. Between the original and doubled masks they have size at most one even at an arbitrary relative shift, by uniqueness of \(2t_i-t_j\). Adding the two sites to \(b\) gives \(\lambda\le5\): any extra coincidence involves an extra site in at least one of the two labeled columns, with at most four such sites in total. Thus \(D=p\) and the written dense multiplier \(h=a/b\) is recognized by the linear reconstruction.

Both **\(h\) and \(h^{-1}\)** have binary weight \(\Omega(n/p^3)\), larger than \(\sqrt n\) by a growing factor. To see this, put \(w=\max(\deg a,\deg b)=O(p^3)\). Outside the initial interval through index \(w-1\), the coefficients of \(h\) satisfy the homogeneous binary recurrence from \(b\) (increase the starting index to \(w+1\) to exclude either numerator endpoint). Its first and last taps are nonzero. A consecutive run of \(w\) zeros there propagates forward and backward across the homogeneous interval. The coefficient representative of \(h\) would then have degree at most \(w\), forcing literal polynomial divisibility \(b\mid a\) since all product degrees are less than \(n\). This contradicts coprimality and nonconstant \(b\). Apply the same argument to \(h^{-1}\) exchanging the masks; \(a\) also has a nonzero constant coefficient and is nonconstant. Counting disjoint intervals of length \(w\) proves the bound. A cyclic Sidon set of size \(s\) has \(s(s-1)\le n-1\); neither raw digit meets that test. This comparison concerns the two written binary digits and does not exclude other arithmetic solvers.

Take \(Q\) to be the largest dyadic integer with \(Q^2\le(p-1)/8\). Then \(Q=\Theta(n^{1/16})\), \(Q^2<1+D/\lambda\), and every lift of this first digit to modulus \(Q\) is certified in deterministic polynomial time. The determinant-normalized squared minimum is \(Q\), since \([R^2:L_S(Q)]=Q^n\).

## Mixed firsts after an exact fold

For a nonunit child omit one nonzero \(t_i\) from \(a\), keeping \(t_0=0\), and take \(b=1+X^2a^2\). Then \(a(1)=0\), \(b(1)=1\) and \(\gcd(a,b)=1\). The same overlap proof gives \(D=p-1,\lambda\le5\). Every lift \(S\) of \(a/b\) to modulus \(Q\) is in the maximal ideal. Hence \(1-S\) is invertible and defines \(K=S/(1-S)\bmod Q\), \(H=1+2K\bmod 2Q\). From the upper graph alone recover \(K\) by division and \(S=K/(1+K)\) for this branch (or try the exchanged fold in general). The exact bijection
\[
   (u,v)\longmapsto (x,y)=(u-v,u+v),\qquad
   q_0(x)+q_0(y)=2(q_0(u)+q_0(v))
\]
follows because the parent congruence gives \(x\equiv y\bmod2R\) and becomes \((1+K)v=Ku\bmod QR\). At upper cap \(2E\) with \(E<1+D/\lambda\), the complete signed-symbol enumerator is now the truncated product with per-site factors
\[
        \sum_{z,t\in\mathbb Z}w_{Q(z-t),Q(z+t)}\,Z^{2Q^2(z^2+t^2)} .
\]
For the preceding \(Q\) every first is mixed, precisely the \(4n\) signed rotations of \((Q,Q)\) and \((-Q,Q)\). The physical squared minimum is \(2Q^2\) and the normalized value is \(Q\). Two different \(K_n=\mathbb Q[X]/(X^n+1)\)-lines are needed to contain the complete shell.

At fixed child digit there are \((Q/2)^n\) lifts; the transform to the parent is injective on the nonunit family, so this is its number of parent slopes as well. For modulus \(2^t\), the known complete-indicator count gives at most \(2^{O(n+t+\sqrt{ntL})}\) slopes having some binary coordinate tree of maximum log cut size at most \(L\). Here \(t=\Theta(\log n)\) and \(\log_2((Q/2)^n)=(1/16+o(1))n\log_2 n\). Taking \(L=c n\log_2 n\) for sufficiently small fixed \(c>0\) shows that all but a \(2^{-\Omega(n\log n)}\) fraction of these lifts have a cut of size \(2^{\Omega(n\log n)}\) on every such tree. The certificate contracts the low-energy enumerator even on these inputs. The conclusion concerns the cubic graph in the recovered written tracks and a passing binary row; it supplies no distance certificate on arbitrary slopes. [All-orders and all-trees bound](LARGE_TRELLIS_AND_TREE_CUTS_FOR_DYADIC_CYCLIC_GRAPHS.md)
