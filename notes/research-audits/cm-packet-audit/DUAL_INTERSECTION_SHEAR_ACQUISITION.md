# Recovering two hidden lines from the intersection of a lattice with its scaled dual

Let \(R=\mathbb Z[\zeta_{2n}]\) have dyadic degree \(n\), with fraction field \(K\). The input is a basis Gram \(G\) and an isometric scalar marking \(J\) on an ordinary rank-\(2n\) lattice \(L\). Suppose its rational space is an orthogonal sum of two hidden \(K\)-lines, with rank-one \(R\)-lattices \(A,B\) self-dual for their respective positive rational pairings. They need not be free or isometric. For a rational \(K\)-linear map \(T:B_{\mathbb Q}\to A_{\mathbb Q}\), suppose that in these coordinates
\[
 L=\{(a+Tb,b):a\in A,\ b\in B\}.
\]
The supplied metric is the sum of these pairings multiplied by an unknown positive rational \(c\). From \(G,J\) alone one can recover **both rational lines** in zero-error expected quantum \((2n)^{O(\log(2n))}\operatorname{poly}(\beta)\) time on the promise, where \(\beta\) is the input bit length. The algorithm applies ordinary orthogonal decomposition to an auxiliary lattice computed in the original coordinates. Scaled dual intersections were used previously for binary code hull recovery. [Orthogonal decomposition theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L298) · [Binary hull construction](../../BINARY_HULL_FRAME_RECOVERY.md)

## Constructing the auxiliary lattice

Self-duality gives Gram determinant one on each unscaled block. The shear also has determinant one, so \(\det G=c^{2n}\). Take exact positive integer roots of the numerator and denominator to recover \(c\). Write \(L_G^\#\) for the supplied metric dual. The dual in the unscaled metric is \(cL_G^\#\). Compute \(M=L\cap cL_G^\#\) by rational HNF; in input coordinates the dual has basis matrix \(G^{-1}\). These operations have polynomial bit cost even when the relevant indices are exponentially large.

With \(T^\dagger\) the unscaled adjoint, the two membership tests read
\[
 \begin{aligned}
 (x,y)\in L &\iff y\in B,\quad x-Ty\in A,\\
 (x,y)\in cL_G^\# &\iff x\in A,\quad y+T^\dagger x\in B.
 \end{aligned}
\]
The second equivalence follows by pairing with \((a,0)\) and \((Tb,b)\). Thus
\[
 M=\{x\in A:T^\dagger x\in B\}\ \perp\
   \{y\in B:Ty\in A\}.
\]
Each summand has full rank on its line since \(T\) is rational. Both are \(R\)-modules since the scalar action is isometric and \(T\) is \(K\)-linear, so \(T^\dagger\) is also \(K\)-linear. The unscaled Gram of \(M\) is integral since \(M\) lies in both \(L\) and its unscaled dual.

Compute the finest ordinary orthogonal decomposition of \(M\). Its uniqueness means that every component lies on one side of the displayed split, even if the two sides are isometric. The marking permutes the components on each side. The rational span of any component orbit is nonzero and \(J\)-invariant, hence spans its entire \(K\)-line by irreducibility of \(X^n+1\). There are exactly two component orbits, and their spans recover the two lines. [Component-orbit argument](../../INDECOMPOSABLE_REDUCTION.md)

For a zero-error certificate, check dimension \(n\), \(J\)-stability and orthogonality of both proposed spaces \(W_i\), and verify \(M=(M\cap W_1)\perp(M\cap W_2)\) at index one. Any passing split partitions the actual indecomposables into unions of their two actual component orbits. Its ranks force the two actual lines. Retry a bounded-error decomposition call on failure. A constant success probability gives the stated expected bound. All verifications, saturations, rational projections and induced Grams use polynomial bit work. To see the height bound for actual output spaces, project a written basis of \(M\) onto either orthogonal integral summand. Its images generate the summand, are integral in the \(M\)-basis, and have lengths bounded by the original basis lengths. The least eigenvalue bound from the determinant and trace of the Gram then bounds their coordinate bit lengths polynomially.

## When line recovery gives the shortest shell

Compute the saturated pure lattice and the projected image on each line. The pure first lattice is \(A\), and the projection onto the second line is \(B\). To identify this ordering, test these two lattices for self-duality in the unscaled pairing. The true ordering passes. In the opposite ordering, the pure second lattice \(\{b\in B:Tb\in A\}\) is a sublattice of the self-dual \(B\). It can itself be self-dual only if it equals \(B\). Then \(TB\subseteq A\), the lattice is \(A\perp B\), and either ordering works.

Let \(\mu_A,\mu_B\) be the unscaled squared minima. If \(\mu_A\le\mu_B\), the scaled minimum is \(c\mu_A\), and all first-lane minimizers occur. If \(\mu_A=\mu_B\), also take the second-lane minimum words \(b\in B\) for which \((0,b)\in L\), tested in the input coordinates. Indeed any nonzero second projection costs at least \(\mu_B\), and a tie with \(\mu_A\) then forces the first coordinate to vanish. Two unary full-shell solvers on the recovered \(A,B\) therefore suffice, with their actual costs added. In particular this conclusion applies when \(A=B\) with the same metric.

## The equal-slope odd-glue family

Let \(U\) be the scalar extension of \(P/\bar P\) for \(P=(449,\zeta_{64}-24)\) in degree 32, with its unimodular coefficient metric and squared minimum three. Let \(h=v\bar v\) for the base word \(v=1+\zeta_{64}^2+\zeta_{64}^{22}\), whose value has degree eight and norm 449 in its field. Take \(A=B=U\), \(T=s/h\) with \(s=1+\zeta+\zeta^2\), and \(c=449^2\). The scalar \(s=(1-\zeta^3)/(1-\zeta)\) is a unit because its numerator and denominator generate the same dyadic prime. The identity gives \(M=hU\perp hU\). The pure first and second lattices are \(U\) and \(hU\), and the projected second lattice is \(U\). For \(0\ne x\in U\), the element \(x\bar x\) is a nonzero algebraic integer. Thus \(\operatorname{GM}(x\bar x)\ge1\), and each nonzero word in \(hU\) costs at least \(\operatorname{GM}(h)^2=449^{1/4}>3\) before scaling. The whole shortest shell is the first-lane shell, at squared length \(3\cdot449^2\).

The earlier degree-32 descent algorithm solves both recovered copies of \(U\) deterministically in polynomial time from their unary presentations. The resulting full-shell computation uses the public Gram and marking and needs no bound on the index of the pure sublattice. The prescribed-profile cover provides another reconstruction when the target is supplied. [Degree-32 family and descent solver](../../BOUNDED_PROFILE_DESCENT.md#exact-finite-check) · [Profile cover](CYCLIC_PROFILE_AUDIT.md#covering-a-whole-prescribed-profile-by-integral-sublattices)

## Unequal minima can put every shortest vector off both lines

In degree 32 take \(A=U,\ B=R,\ T=v/3\) with the same \(v\), and \(c=9\). Thus \(\mu_A=3\) and \(\mu_B=1\). The original squared cost of \((x+vy/3,y)\) is
\[
       q_0(3x+vy)+9q_0(y),\qquad x\in U,\ y\in R.
\]
Its Gram is integral because both linear images in the displayed sum lie in integral lattices. At every prime over three, \(U_{\mathfrak p}=R_{\mathfrak p}\) and \(v\) is a unit there. Indeed \(U=P/\bar P\) is supported above 449 and \(v\bar v=h\) has absolute norm a power of 449. Consequently \(vy\in3U\) for \(y\in R\) exactly when \(y\in3R\), using \(vR\subseteq U\) for the converse. The pure first and second minima are therefore 27 and 81.

For \(q_0(y)=1\), the element \(y\) is a signed root and \(3x+vy\) is a nonzero word of \(U\) by reduction at three. Its contribution is at least three. Equality occurs for \(x=0\) and every signed root \(y\). Two distinct norm-three words in this class would differ by a nonzero element of \(3U\), whose squared length is at least 27, whereas their squared distance is at most twelve. Thus this representative is unique. For \(q_0(y)\ge2\), the second contribution alone is at least eighteen. The exact minimum is twelve, there are exactly \(2n=64\) signed minimizers, and **every minimizer is mixed**. The two axes remain exactly recoverable. Their recovery alone does not price the coupled cosets in this range.

## A short affine lift can certify the entire mixed shell

Suppose the recovered projection \(B\) is marked-isometric to the coefficient cube \((R,q_0)\) and \(A\) is not. Both conditions are decidable deterministically in polynomial time by the unary prescribed-generator test. If the line ordering is ambiguous, test the two possible orderings. On a successful cube test it also gives a root \(b\in B\). The \(2n\) signed scalar rotations of \(b\) are exactly the vectors of squared norm one in \(B\). All other nonzero vectors of \(B\) have squared norm at least two. Since \(A\) is integral, unimodular and of ring rank one, the minimum-at-most-two classification gives \(\mu_A\ge3\): the classified models have determinants \(4^j\), and the \(j=0\) model is the cube. [Unary classification, determinant and recognition algorithm](../../SMALL_ENERGY.md)

Fix a rational squared residual budget \(0<C<1\) **independently of the input**. If the fiber above \(b\) contains a first coordinate of squared norm at most \(C\), one can find the entire shortest shell in zero-error expected quantum \(n^{O_C(\log(2n))}\operatorname{poly}(\beta)\) time. To do so, use integer linear algebra to take one lift \((w,b)\in L\). Its first coordinates form \(w+A\), and \(-w\) has rational coordinates in the recovered \(A\)-basis. The minimum normalized subdeterminant of \(A\), in length units, is one: its irreducible scalar action forces its canonical filtration to be trivial, and self-duality gives determinant one. Choose a fixed rational \(1<\gamma<1/\sqrt C\). Apply Theorem B(a) to \(A\) at center \(-w\). In zero-error quasipolynomial time it returns a reported radius \(\rho\ge1/\gamma\) and the complete list of \(a\in A\) through that distance. Test \(q_A(w+a)\le C\) exactly. An empty filtered list certifies that this sufficient condition fails. The list size is bounded by a constant depending on \(\gamma\). [Unary semistability](../../HN_LINE_EXPOSURE.md) · [Theorem B(a), exact radius, output and cost](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

Otherwise let \(d\) be the least residual squared norm found. The completeness radius exceeds \(\sqrt C\), so the filtered list contains all residuals at the actual minimum \(d\). The physical squared minimum is \(c(1+d)\). Indeed \(1+d<2\), whereas every word with second projection zero costs at least \(\mu_A\) if nonzero, and a nonzero second projection other than a root alone costs at least two. Scalar rotation carries the entire minimizing fiber above \(b\) to that above each of the other cube roots, preserving all costs. Thus the full shell consists of the \(2n\) rotations of the pairs \((w+a,b)\) associated to all the least residuals. No search for a shortest vector of \(A\) is needed. The cost estimate uses fixed \(\gamma>1\); it does not give the same uniform bound for margins tending arbitrarily quickly to zero.

There is exactly one residual in the minimizing fiber whenever \(d<3/4\). Two distinct such residuals would differ by a nonzero vector of \(A\) with squared length at most \(4d<3\). In particular \(\gamma=4/3\) guarantees radius at least \(3/4\) in **length**, covering squared costs through \(9/16\). In the \(T=v/3\) example above \(d=1/3\); the algorithm recovers all \(2n\) mixed minima from one affine list call, after line acquisition. The uniqueness cutoff is sharp. In the same example with \(T=v/2\), every doubled residual above \(b=1\) belongs to \(v+2U\) and is nonzero since \(v\notin2U\). It therefore costs at least three before dividing by four. The two residuals \(\pm v/2\) attain \(d=3/4\). A third would have to be at distance at least \(\sqrt3\) from both, the diameter of this sphere, which is impossible. There are exactly \(4n\) signed shortest vectors, still recovered at any fixed \(C\in[3/4,1)\).

## Higher module ranks

If \(A,B\) have arbitrary positive ring ranks \(r_A,r_B\) and \(T\) is any \(K\)-linear matrix, the membership identities and orthogonal split of \(M\) are unchanged. The determinant root now has degree \(D=n(r_A+r_B)\). Each component orbit of \(M\) spans a nonzero \(K\)-space, so there are at most \(r_A+r_B\) orbits. Each hidden block is a union of these orbits. Enumerating all unions gives a collection of at most \(2^{r_A+r_B}\) rational subspaces containing both hidden blocks. The quantum decomposition costs \(D^{O(\log(2D))}\operatorname{poly}(\beta)\), with bounded-error completeness for this collection. Several unions can have the desired ranks. The two-orbit uniqueness certificate above uses the unary block hypotheses, and optimizing within proposed blocks retains the cost of their lattice problems.
