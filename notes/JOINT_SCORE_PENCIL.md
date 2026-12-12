# Recovering a shared integer score from both child spaces

Let \(T\) be the required parent score at one fixed grade split. If \(A,C\) are the scores attained by the two children, the unknown left score belongs to \(A\cap(T-C)\). The test below returns an exhaustive candidate list or reports that its resource cap was exceeded. Children verify the candidates in their original coordinates. An empty candidate list proves that this grade split contributes zero. The test permits two exponentially large score sets with identical marginal residue alphabets. [Direct polynomial projection and native replay](JOINT_RAW_TARGET.md) · [Pencil implementation](../code/experiments/joint_score_pencil.py)

## Acquiring the equations

Choose pairwise coprime moduli \(m\) and degree \(d\). The feature coordinates are \(Y^j\) and \(Y^j1_{Y\bmod m=a}\), \(0\le j\le d\). Drop one residue per modulus using the sum of its indicators. Their span is invariant under translation and reflection of \(Y\). Store independent attained feature rows at each node and grade. Adding pairs of child representatives over the allowed grade divisions and selecting independent rows gives the exact parent span. To see this, replace the left scores by representatives for each fixed right score using translation. For each remaining left representative do the same on the right. Store the true score extrema separately by the ordinary minimum and maximum recurrences. The number of retained rows is at most
\[
       D=(d+1)(1+\textstyle\sum_m(m-1)).
\]

Reflect the right representatives by \(Y\mapsto T-Y\). For each modulus take the union of classes seen by the two representative sets. These are all classes seen by the underlying clouds because every indicator is in the feature span. Disjoint alphabets give immediate emptiness. Choose a common baseline class and compute both marginal right kernels using the union alphabets, before setting all side-exclusive indicators to zero. Stack the resulting constraints in a polynomial matrix
\[
       M(Y)z=-h(Y).
\]
Here \(z\) has one indicator for each shared nonbaseline class. The entries have degree at most \(d\). For any true key \(y\), substitution of its actual class indicators satisfies every row. Construction takes polynomial bit time in \(D\), the grade table size and the input bit length. Compressing to classes seen among candidate rows also works during representative selection since absent columns vanish there.

## Two ways to name the key

Work over the rational function field \(\mathbb Q(Y)\). Write \(r=\operatorname{rank}M\). If the augmented rank exceeds \(r\), any nonzero \((r+1)\)-minor of \([M,h]\) vanishes at every true key. All \((r+1)\)-minors of \(M\) vanish identically and at a true key the augmented rank cannot exceed the specialized rank of \(M\). This yields at most \(d(r+1)\) integer roots. A nonzero constant gives none.

In the consistent case choose some moduli to read. Let \(J\) be their indicator columns and \(N\) all other columns. The number of free coordinates of a generic solution projected to \(J\) is
\[
                 s_J=|J|-r+\operatorname{rank} M_N .
\]
First choose independent nuisance columns spanning \(M_N\), then extend by columns from \(J\) to a rank-\(r\) basis. Choose \(r\) rows giving a nonzero pivot determinant \(\Delta\) (use 1 for rank zero). Retain all integer roots of \(\Delta\) as exceptions. Elsewhere every dependent nuisance column can be absorbed into the coefficients of the nuisance basis without changing any pivot coordinate in \(J\). This remains true at specialization because the coefficients obtained from the chosen rows have denominator \(\Delta\) and their entries on all read pivots are identically zero.

Try the \(2^{s_J}\) bit assignments of the free read columns. Cramer's rule gives each pivot read coordinate as \(N_i(Y)/\Delta(Y)\). If some \(N_i\) is neither zero nor \(\Delta\) identically, retain just the integer roots of \(N_i\) and \(N_i-\Delta\) for this assignment. Both polynomials are nonzero and have degree at most \(rd\). Otherwise every read coordinate is fixed to a literal bit. Reject inconsistent indicator assignments, using the baseline when every other bit of a modulus is zero. The Chinese remainder theorem gives an integer residue class modulo the product \(P_J\) of the read moduli. For an interval of \(W\) consecutive possible raw scores this class gives at most \(\lceil W/P_J\rceil\) candidates. Test each named integer against all original alphabets and rows. Physical recursion is still necessary for candidates passing that test.

Thus, for \(s_J\le s\) and \(\lceil W/P_J\rceil\le L\), the consistent case names at most
\[
                        rd+2^s\max(2rd,L)
\]
keys. Reading a few moduli can leave arbitrarily many nuisance variables free. The inconsistent case works for any modulus product. The replay bounds the number of CRT lifts on each actual branch, which can also succeed on intervals wider than \(LP_J\).

## Choosing which residues to read

For every seed of at most \(s\) indicator columns, fix their values formally. The other columns that become determined are exactly the columns whose deletion decreases the rank of the matrix of remaining columns. This follows by taking the homogeneous nullspace. Collect all moduli whose columns are determined, including the seed columns. If some target set of read moduli has \(s_J\le s\), a coordinate basis of its projected nullspace is one of the enumerated seeds. The collected moduli for that seed include all the target moduli. Conversely their projected nullity is at most the seed size. Thus the search discovers a sufficient set whenever one with \(W\le LP_J\) exists, in \((1+D)^{O(s+1)}\) times polynomial bit cost. No list of successful sensors is supplied.

One can obtain a generic rank and pivot minor by evaluating at \(0,\ldots,rd\) with a dimension upper bound in place of \(r\). At least one specialization preserves any fixed nonzero minor of the relevant size. To preserve two pivot conditions simultaneously use the sum of the two degree bounds. Interpolation gives the integer determinant polynomials. Coefficient heights have polynomial bit length by determinant expansion and the raw-score bit bound. Univariate rational polynomial factorization extracts their integer roots in polynomial bit time.

## Cost down the tree

At a native threshold \(B\), centered input weights give at most \(B+1\) possible root carries per grade division because \(\sum |x_i|\le \sum x_i^2\). Every named key gives two child targets. With at most \(K\) keys per completed split and height \(h\), the number of target calls per root target is bounded by \([2(B+1)(1+K)]^{O(h+1)}\). Failed probes consume their declared budgets. If a branch is unresolved, the algorithm can retain verified witnesses from other branches. Certifying a zero count requires eliminating every possible contribution. Exact child counts also permit recursive selection by rank. This gives a quasipolynomial total for balanced depth and polylogarithmic \(s\) when the grade bound, arithmetic features and lift caps are polynomial or quasipolynomial in input size. The [full-height additive compilation](../code/experiments/gram_target_compile.py) uses polynomially many grade-zero leaf menus with polynomial score bit lengths. There the number of grade splits is one, independently of the numerical Gram threshold. There is no uniform menu proved to resolve all its nodes.

## A scalable joint recovery example

Use \(2k\) distinct primes \(m_i>4k\), \(P=\prod_i m_i\), and \(w_i=P/m_i\). The score \(Y=\sum_i w_i b_i\), \(b_i\in\{0,1\}\), lies in \([0,P)\). Each \(b_i\) is readable from its own residue. Place a two-choice leaf on each edge of the even matching of a \(2k\)-cycle on the left. The two choices encode a prescribed equality or complement of the two endpoint bits. Use the other matching on the right with opposite raw sign and set parent target zero. Each side has \(2^k\) distinct labels and admits both classes on every individual sensor.

If the relations around the cycle are consistent, all bits are equal to one free bit \(b\) or its complement. Degree one already learns every edge relation and \(Y=\sum_i w_i b_i\) on each side. The sum weighs the two global bit assignments differently by CRT. Hence the generic read nullity is zero, with every bit a rational affine function of \(Y\). Testing that a moving bit belongs to \(\{0,1\}\) recovers both possible keys. Reading the local residues returns the actual alternatives on every leaf. With one edge flipped inconsistently, the combined linear equations force all bits to \(1/2\), so the test excludes all keys. Neither computation constructs the two exponential lists. Taking the first \(2k\) primes above \(4k\) gives polynomial dictionary dimension and polynomial score bit length.

The \(k=8\) replay retains 17 representative rows on each side for 256 possible values, recovers both keys, verifies every chosen leaf and certifies the flipped instance empty. Among 125 additional random integer-score queries, the selected bounds completed 115 and reported 10 inconclusive. Exhaustive enumeration checked containment on every completed query. An extra example acquires a sufficient proper set of read moduli automatically.

On the native input \(n=8,p=113,\omega=35\), take \(T=-113\) and child grades 2 and 3. With degree one and periods \(3,7,11\), projecting the joint identities onto the raw powers gives no nonzero polynomial. The matrix over \(\mathbb Q(Y)\) has rank 13 with two free read indicators. Testing their four assignments and the exceptional roots yields exactly \(Y=17\), even with the CRT lift budget set to zero. The original children recover \((-1,0,-1,-1,0,-1,0,1)\), whose squared norm is 5 and whose integer score is \(-113\). The independent threshold run certifies this is a shortest vector. [Full shell check](JOINT_RAW_TARGET.md)
