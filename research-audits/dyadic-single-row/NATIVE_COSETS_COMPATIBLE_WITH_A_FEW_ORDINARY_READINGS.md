# Native cosets compatible with a few ordinary readings

Let \(F=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(R=\mathbb Z[\zeta_{2n}]\), and let \(I\) be a unary marked lattice with its positive invariant rational squared norm \(q\). Multiplication by \(\zeta_{2n}\) is the input mark \(J\). The arguments allow a fractional ideal and arbitrary weights. Use any written integral basis of \(I\). Let \(C:I\to\mathbb Z^k\) have independent ordinary rows \(c_1,\ldots,c_k\), and put \(K=\ker(C|_I)\). A label \(y\) is attained if \(y\in C I\). Smith operations detect attainment and return a lift \(z_y\), so its entire integral fiber is \(z_y+K\).

For the counting bounds assume that some nonzero original word \(w\) satisfies
\[
           |c_i(J^j w)|\le Q\qquad(1\le i\le k,\ 0\le j<n).
\tag{1}
\]
The rotations of \(w\) are a rational basis of \(F I\). A common cap \(U\) and the exact row inequalities \(U c_iG^{-1}c_i^t\le Q^2\) verify (1) for every \(w\) through \(U\), including an original first whenever \(U\) is an incumbent. The counting argument requires no coordinates of a first. A verified nonzero incumbent itself suffices. The [short integral reading bank](../../TIGHT_ORBIT_READINGS.md) and the [joint original-Gram certificate](CERTIFYING_TENSOR_SEARCH_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md) give the motivating input; take \(Q\ge1\).

## The smallest native coset and an exact inverse at its measured radius

Take a standard dyadic subfield \(E\subseteq F\) of degree \(b\), with \(\eta=\zeta_{2n}^{n/b}\) and \(O_E=\mathbb Z[\eta]\). The choice \(E=F\) retains the original field. Form
\[
                    M_E=O_E K=\sum_{j=0}^{b-1}\eta^j K\ \subseteq I .
\tag{2}
\]
The ordinary HNF of these generators computes \(M_E\). Any affine coset with \(O_E\)-stable direction that contains the original fiber must contain \(z_y+M_E\), since its direction contains all differences in \(K\). This construction complements the common kernel of the rotated readings, which gives the largest native subspace *inside* the ordinary kernel. If \(b>k\), the \(E\)-span of \(K\) has full ordinary dimension \(n\): its codimension is divisible by \(b\) and at most \(k\). In that case \(M_E\) has finite index in \(I\).

For a rational original target \(t\) and an attained \(y\), find the real minimum point \(x_*\) in \(Cx=y\) for \(q(x-t)\), and its cost \(m=q(x_*-t)\), by rational orthogonal projection. Explicitly,
\[
 x_*=t+G^{-1}C^t(CG^{-1}C^t)^{-1}(y-Ct).
\]
The case \(t=0\) gives the homogeneous grade used to test projection fibers. Through squared cap \(B<m\) the fiber is empty. Otherwise list \(M_E\) about the actual rational target \(x_*-z_y\) through \(B-m\), add \(z_y\), and filter by \(Cx=y\), the original cap and any prescribed exclusion of zero. Every feasible word occurs, since on the fiber \(q(x-t)=m+q(x-x_*)\). This decides emptiness and returns the exact least grade and all minimizers whenever the list meets the cap.

If \(k=n\), an attained fiber consists of its one integral lift. Test its grade and eligibility directly. For \(k<n\) and \(E=F\), the [unary complete affine-ball theorem](QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md) prices this operation whenever
\[
                 B-m\ \le\ C_0\,g(M_F),\qquad
           g(M_F)=g(I)[I:M_F]^{2/n},\quad
           g(I)=\operatorname{covol}_q(I)^{2/n}.
\tag{3}
\]
For fixed \(C_0>0\), the clock is \(2^{O_{C_0}(\log^2(2n))}\operatorname{poly}(\beta)\), with the imported bounded-error quantum completeness, including empty lists. The test for (3) can use rational powers of squared determinants. For a proper subfield with \(b>k\) the same index formula uses exponent \(2/n\), since the ordinary rank is still \(n\). The [fixed-rank affine theorem](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md) on \(M_E\) has native rank \(n/b\); its radius condition is \(B-m\le C_0s_1(M_E)\) for the least squared canonical slope, and its clock at fixed \(n/b,C_0\) has exponent \(O_{n/b,C_0}(\log^2(2b))\) and a polynomial original-height factor. Calls over multiple labels require amplification over the actual call count.

For example, in the ordinary coefficient cube \(I=R\) with \(q=q_0\), prescribe the sum of its \(n\) coefficients to be \(n\), at target zero. The real minimum is the all-ones word of grade \(n\). The stable lattice (2) at \(E=F\) is the even-coefficient-sum ideal \((1-\zeta_{2n})R\): the kernel contains all pair differences, in particular \(1-\zeta_{2n}\), and its coefficient sum is zero modulo two. Through cap \(n+1\), (3) needs only residual squared radius one, although the original cap divided by \(g(I)\) grows with \(n\).

## Index and compatible-coset bounds from the original rotations

Assume \(1\le k\le b/2\). Then
\[
                  [I:M_E]\ \le\ (2k^2 b Q^2)^k .
\tag{4}
\]
There is also a bound for *any* full-rank \(O_E\)-stable sublattice \(A\subseteq I\). Write \(F_A=[I:A]\) and \(s=\lfloor b/k\rfloor\). Every attained ordinary fiber meets exactly \(|(K+A)/A|\) cosets of \(A\), and
\[
       |(K+A)/A|\ \ge\
       \frac{F_A^{\,1-1/s}}{(k b\sqrt{sk}\,Q)^k}.
\tag{5}
\]
Both exact indices are computable from the written lattices by HNF. The inequalities also price a proposed aggregation before an enumeration of its cosets. They count literal arithmetic compatibility with the ordinary readings. An additional physical cap can remove cosets. For \(A=dI\) the exact number is \(d^{n-k}\), by primitivity of \(K\); when \(b=n\) and \(k\mid n\), (5) has precisely this exponent of \(F_A=d^n\).

To prove the bounds, identify ordinary rational covectors with elements of \(F\) by the nondegenerate field trace after choosing a rational unary field coordinate. Write \(V=\operatorname{span}_{\mathbb Q}\{c_1,\ldots,c_k\}\) and \(\lambda c:x\mapsto c(\lambda x)\). Choose \(\lambda_1=1,\lambda_2,\ldots,\lambda_s\in O_E\) with the spaces \(\lambda_j V\) in direct sum, each multiplier having power coefficients in \(\{0,\ldots,k\}\). At stage \(j\) let \(V'\) be the preceding \((j-1)k\)-dimensional sum. A nonzero bad rational multiplier has the form \(v'/v\) for \(v'\in V',\ 0\ne v\in V\). On each of the \(k\) patches of the denominator set one nonzero rational coefficient of \(v\) equal to one, scaling the numerator too. Field division is rational in those coefficients. The closure of the resulting ratio images in the ordinary coefficient space of \(F\) has dimension at most \(jk-1<b\); it cannot contain the \(b\)-dimensional subspace \(E\). Thus a good rational choice in \(E\) exists. A nonzero full-rank minor testing this choice has total degree at most \(k\) in its new coefficients. It remains nonzero somewhere on the indicated grid, by successive univariate interpolation. This uses the [translated row-space argument for marked maps](RECOVERING_A_SEQUENCE_OF_ORDINARY_MOVES_FROM_TWO_CYCLOTOMIC_MARKS.md) repeatedly, with common scalar normalization permitting \(jk=b\). An explicit search, if desired, tries supports of size at most \(k\) per multiplier, since some nonzero monomial of the minor has at most \(k\) variables. The cost is \((bk+1)^{O(k)}\operatorname{poly}(\beta)\) per stage. The HNF index and radius tests require no such search.

For (4), let \(\lambda=\lambda_2\). For each finite character \(\chi:I/M_E\to\mathbb R/\mathbb Z\), both \(\chi\) and \(\lambda\chi\) vanish on \(K\). They can therefore be written as \(uC\) and \(vC\) modulo one on \(I\) for \(u,v\in(\mathbb R/\mathbb Z)^k\). Indeed they factor through the attained lattice \(C I\subseteq\mathbb Z^k\), and every character of this lattice extends to \(\mathbb Z^k\), as seen in Smith coordinates. Choose one pair for each \(\chi\). Distinct characters give distinct pairs. The independence of \(V,\lambda V\) gives \(2k\) rotations of \(w\) on which the \(2k\) stacked rows have a nonsingular evaluation matrix. The rows from \(C\) have entries of absolute value \(\le Q\); those from \(C\lambda\) have entries \(\le kbQ\), since the powers of \(\eta\) act by signed rotations. The combination \(uC\lambda-vC\) vanishes modulo one on the chosen columns. The kernel of the resulting endomorphism of the \(2k\)-dimensional torus has exactly the absolute determinant many elements by Smith form. Row Hadamard bounds this by \((\sqrt{2k}\,Q)^k(\sqrt{2k}\,kbQ)^k\), proving (4).

For (5), set \(H=(K+A)/A\) and let \(U\) be its annihilator in the character group of \(I/A\), of order \(F_A/|H|\). The homomorphism
\[
        U^s\longrightarrow (I/A)^\vee,\qquad
        (\chi_1,\ldots,\chi_s)\longmapsto \sum_{j=1}^s\lambda_j\chi_j
\]
is well defined by \(O_E\)-stability of \(A\). Choose once a representative \(uC\) modulo one for each \(\chi\in U\). Evaluating the characters in a kernel tuple at \(sk\) suitable rotations gives a nonsingular torus test for their \(sk\) coefficients. Here the test uses the independent rows from all the \(\lambda_j V\), each entry bounded by \(kbQ\). Thus its kernel has size at most \((\sqrt{sk}\,kbQ)^{sk}\); every chosen coefficient tuple determines its character tuple uniquely. Consequently \((F_A/|H|)^s\le F_A(\sqrt{sk}\,kbQ)^{sk}\), as required.

When \(Q\) is polynomial in \(n\) and \(k=O(\log(2n))\), (4) gives \(g(M_E)/g(I)\le\exp(O(\log^2(2n)/n))\). In this range recentering in (3) can still matter substantially, as in the coefficient-sum example. The index alone cannot confer a growing normalized radius gain.

## One reading and individual residue primes

For \(k=1\) and \(b\ge2\), use \(\lambda=\eta\) in the two-row proof: \(V,\eta V\) are independent and both evaluation rows are bounded by \(Q\). This sharpens (4) to \([I:M_E]\le2Q^2\). More explicitly, let \(c\) be the row divided by its integer content, \(J_E\) multiplication by \(\eta\), and \(d\) the positive gcd of the two-by-two minors of the rows \(c,cJ_E\). In an integral basis with \(c=(1,0,\ldots,0)\), \(d\) is the content of \(cJ_E\) restricted to \(K\). Thus \(K+J_EK\) has image \(d\mathbb Z\) under \(c\) and equals \(\ker(c\bmod d)\). Also \(cJ_E\equiv v c\bmod d\) for some integer \(v\), so this same kernel is stable under \(J_E\) and equals \(M_E\). In particular \(I/M_E\) is cyclic of exact order \(d\).

For \(E=F\), the relative ideal \(M_F I^{-1}\subseteq R\) gives a second local bound. The ordinary group \(I/M_F\) is a quotient of \(I/K\), so has at most \(k\) generators. If \(e\) is the relative valuation at \(\pi=1-\zeta_{2n}\), reduction modulo two has dimension \(\min(e,n)\) there; hence \(e\le k\) for \(k<n\). At any odd rational prime the sum of residue degrees of the distinct prime ideal divisors of \(M_F I^{-1}\) over that prime is at most \(k\), by unramified reduction.

In particular take a written residue-degree-one prime \(\mathfrak p\) over \(p\). Any attained fiber has either one residue or every one of the \(p\) residues in \(I/\mathfrak p I\): its direction there is an additive subgroup of a group of prime order. The singleton case forces \(M_F\subseteq\mathfrak p I\), hence \(p\mid[I:M_F]\). For \(2k\le n\), every residue is attained if \(p>(2k^2nQ^2)^k\); for \(k=1\), \(p>2Q^2\) suffices. These are incidence assertions before a cap is imposed. Distinct arithmetic restrictions on *grade residues* in an ordinary fiber are studied in the [joint modular fiber theorem](JOINT_MODULAR_FIBER_COUNTS.md).

## Exact ordinary readings on a tree of affordable gluing states

There is a separate constructive case for an arbitrary rational positive lattice \(L\) of ordinary rank \(D\). In the rational orthogonal coordinates used for the computation, suppose a tree with leaves of dimension at most \(d_0\) has
\[
             W=\max_S [\operatorname{pr}_S L:L\cap V_S]
\]
over its cuts; \(V_S\) is the coordinate subspace and \(\operatorname{pr}_S\) the orthogonal coordinate projection. Let \(C\) be \(k\) joint ordinary readings integral on \(L\). Suppose all words through the requested cap at the rational target have each reading in a verified real interval of length \(\le 2Q\); the row norm inequalities used in (1) give such intervals about the target readings. A requested label outside the intervals is impossible. For one inside, choose an integer \(m>2Q\) of size \(O(Q+1)\). On the cap, the exact constraint \(Cx=y\) is equivalent to its congruence modulo \(m\). Compute the actual affine lattice by HNF, with direction \(L'=L\cap\ker(C\bmod m)\); its index in \(L\) is at most \(m^k\). At each old cut,
\[
 [\operatorname{pr}_S L':L'\cap V_S]\ \le\
 [\operatorname{pr}_S L:L\cap V_S]\,[L\cap V_S:L'\cap V_S]
 \ \le\ Wm^k .
\]
No integral extension of the readings to individual projections is required. In the same written orthogonal coordinates, clear denominators and present lattice membership by the finite coordinate quotient via HNF. The [physical glue-tree solver](PHYSICAL_GLUE_TREE_COST.md) identifies these cut groups with the overlaps in its input, finds an affordable tree even when the tree itself is unknown, and computes the exact affine minimum. A returned grade above the cap certifies emptiness of the exact fiber; below or at the cap return the exact word, with the reference solver's exclusion, counting and unranking options. The deterministic cost is
\[
       2^{O(d_0+\log(2W)+k\log(2Q+2))}\operatorname{poly}(\beta).
\]
This is a stability corollary for an affordable tree in the coordinates used. It does not infer a small-width orthogonal chart from the existence of few readings. All polynomial factors above have a fixed exponent on the binary input, including the written score rows, queried labels, target and cap; list output and amplification over any collection of queries retain their actual costs.
