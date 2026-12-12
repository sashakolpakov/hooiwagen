# Hidden power coordinates for a Gram with short differences

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(R=\mathbb Z[\zeta_{2n}]\), and \(q_0\) be the squared power-coefficient norm. The input consists of the ordinary integral lattice with a written matrix \(J\) for the mark, and its positive invariant rational squared norm \(q\). Consider ring rank one. Even after an arbitrary integral change of coordinates, the following composition recovers all original shortest words on an explicit family. The allowed change can have ordinary rank distance \(n\) from the identity.

Suppose there exists an unknown marked isomorphism \(A:R\longrightarrow L\) onto the entire input lattice, with
\[
 c q_0((1-\zeta)z)\ \le\ q(Az)\ \le\ C q_0((1-\zeta)z)\qquad(z\in K\otimes\mathbb R)
\]
for unknown \(c,C>0\) with \(C<2c\). This permits an arbitrary positive invariant perturbation within these inequalities. Neither scale, the isomorphism, nor a particular original first is supplied.

## Acquiring the coordinates

Use the known rational inverse of \(1-J\) to form \(q'(v)=q((1-J)^{-1}v)\) on the *same integral input lattice*. The rational inverse has polynomial bit length by minors. If the promise holds, then
\[
 c q_0(z)\le q'(Az)\le C q_0(z).
\]
In the unknown integral basis \(A\) the Gram of \(q'\) has all eigenvalues at least \(c\), so its squared determinant scale \(g'=(\det G')^{1/n}\) is at least \(c\). Also \(q'(A1)\le C<2g'\). List the complete origin ball through \(2g'\) in the transformed unary lattice, and test each candidate \(v\) by the integer determinant of \([v,Jv,\ldots,J^{n-1}v]\). Determinant \(\pm1\) supplies a marked integral basis. All \(2n\) rotations of \(A1\) have the same transformed grade. Any vector outside those rotations is the image of a word of coefficient squared length at least two, so has transformed grade at least \(2c>C\). Consequently the shortest nonzero entries of the returned list are exactly those generators under the promise. The algorithm can take all generators on the list even on a false trial. The complete-ball theorem has a bounded-error quantum strict quasipolynomial clock at arbitrary binary rational height. It covers nonfree unary inputs as an algorithm call as well, with no generator promised there. [Complete weighted unary origin ball](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md)

For a verified orbit basis \(A'\), compute the original Gram in those coordinates and set \(U=q(A'1)>0\). Write \(G_{\rm diff}\) for the integer Gram of \(q_0((1-\zeta)z)\). Accept the basis for the following search if
\[
                 (A')^\mathsf T G A' \ \succ\ (U/4) G_{\rm diff}.
\]
For \(A'\) from an actual shortest generator of \(q'\), we have \(A'=A\) followed by a signed rotation. Since \(U\le2C<4c\), this rational positive definiteness test passes.

## Solving the original section

For every original word through \(U\) put \(y=(1-\zeta)(A')^{-1}v\). The accepted test implies \(q_0(y)<4\) for nonzero \(v\). The image \((1-\zeta)R\) is the even-sum coefficient lattice. Indeed evaluation at \(\zeta=1\) gives the quotient \(\mathbb F_2\), so squared norms in that image are even. Thus every nonzero word through the incumbent has \(q_0(y)=2\). Enumerate the signed pairs of distinct coordinate vectors, divide each in \(K\) by \(1-\zeta\), require integral coefficients, and return the least verified original grade and all its ties. There are \(O(n^2)\) pairs. The positivity test alone certifies this last search on any input. Every accepted basis covers the complete original ball through its own nonzero incumbent. The promise ensures at least one such basis is found by the first step. The overall time is \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) for original bit length \(\beta\). The orbit verification, enumeration and original energy comparisons after obtaining the ball are classical.

The result applies in particular to the dense interval example with weight \(1+(\zeta^k+\zeta^{-k})/16\) on \(y\), for \(n/4\le k<n/2\) and \(k>1\). Here \(c=7/8,\ C=9/8\) work, independently of \(k\). Its shortest words in the hidden power coordinates are the signed rotations of \(1+\zeta+\cdots+\zeta^{k-1}\), each with \(k\) nonzero coefficients. For this example the physical Gram also passes the stronger bound \((A')^\mathsf T G A'\succ (U/3)G_{\rm diff}\) at a shortest generator, since \(U=2\). Thus the digit-tree certificate recovers every tie after the same acquired coordinate change. Neither algorithm needs the lag \(k\). [Dense interval shell and digit-tree certificate](ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md)

There is a separate classical way to acquire the hidden basis when the ordinary coordinate change has rank distance less than \(n/2\) from the identity. Use the standard signed shift as the reference mark, and the given \(J\) as the input mark. The mark decoder returns the unique change in that radius, after which the same Gram test and the signed-pair enumeration suffice if that change supplies the promised comparison. This method also applies to any other reference Gram having an affordable solver once its coordinates are recovered. The comparison on the difference metric permits arbitrary changes by using the original metric as well. Neither hypothesis is known for all marked inputs. [Recovery from the two marks](RECOVERING_A_SEQUENCE_OF_ORDINARY_MOVES_FROM_TWO_CYCLOTOMIC_MARKS.md)
