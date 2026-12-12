# Exact SVP with a known conductor involution

Let \(n\ge4\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), and \(L\) an integral \(R\)-module lattice of ring rank \(r\), given by an integral Gram matrix \(G\) and scalar isometry \(J\). Write \(\mu\) for the **squared** length of a shortest nonzero vector. A conductor involution is an integral isometry \(T\) with \(T^2=1\) and \(TJ=-JT\). Its fixed lattice is a module of rank \(r\) over the field of half the degree.

**Theorem.** Given any such input and rational \(0<\epsilon<1\), a deterministic polynomial-bit-time construction at the same degree gives an orthogonally indecomposable lattice \(W\) of ring rank \(2r\), with a known conductor involution \(T\). Every shortest vector of \(W\) yields a shortest vector of \(L\) by reading its nonzero component. The only conductor involutions of \(W\) are \(T\) and \(-T\). For each of their fixed lattices \(C\),
\[
                    2-\epsilon < \frac{\mu(C)}{\mu(W)} < 2.
\]
The construction accepts nonfree modules and arbitrary invariant input metrics. Consequently, a uniform quasipolynomial exact solver on this restricted class would solve the full fixed-rank problem with the same type of running time. The field degree stays fixed during the reduction and the input length grows polynomially. The outstanding algorithmic question is how to find a shortest vector of the symmetric parent. The fixed sublattices by themselves can miss every parent minimizer.

## Why the upper bound is two

On any input with a conductor involution the two eigenspaces are orthogonal, and \(J\) carries one eigensublattice isometrically onto the other. A shortest vector in either eigenspace already gives the fixed lattice its minimum. For a mixed shortest vector \(v\), both \(v+Tv\) and \(J^{-1}(v-Tv)\) are nonzero fixed vectors. Their squared lengths sum to \(4\mu(L)\), proving \(\mu(L)\le\mu(L^T)\le2\mu(L)\).

At rank one the fixed lattice attains the parent minimum for every such involution. The rank-two example below attains the factor two exactly, even after testing every integral isometric conductor involution. [Rank-one conductor theorem](CONDUCTOR_FOLD.md)

## Encoding the input into the symmetric parent

Use the underlying abelian group \(W=L\oplus L\), with operators and initial Gram
\[
 Z=\operatorname{diag}(J,-J),\qquad T(x,y)=(y,x),\qquad H_0=G\oplus G.
\]
Both operators preserve \(H_0\), and \(TZT=-Z\). The second copy has its scalar action twisted by the field automorphism \(\sigma(\zeta)=-\zeta\), with \(\zeta=\zeta_{2n}\). Choose a rational basis \(B_1,\ldots,B_t\) of the invariant symmetric forms, consisting of integer matrices. One way to do this is to sum each elementary symmetric matrix under conjugation \(B\mapsto g^{\mathsf T}Bg\) over \(g=Z^jT^e\), \(0\le j<n\), \(e\in\{0,1\}\). Central signs have identical action on forms. These sums span the invariant space since averaging fixes each invariant form up to the nonzero group-size factor. Select independent sums by rational elimination.

Let \(D=2rn\) and \(M=\max_i(H_0)_{ii}\). With \(\|B_j\|_{\max}\) the greatest absolute entry, take
\[
 C_0=\max\left(1,\left\lceil D\max_j\|B_j\|_{\max}\operatorname{tr}(H_0^{-1})\right\rceil\right),\qquad
 b=2+\max\left(8C_0(M+1),\left\lceil8C_0/\epsilon\right\rceil\right).
\]
Output the integral Gram \(H=b^t H_0+\sum_{j=1}^t b^{t-j}B_j\). Put \(\eta=C_0/(b-1)\). For every \(x,y\),
\[
 |x^{\mathsf T}B_jy|\le C_0\sqrt{H_0[x]H_0[y]},\qquad
 (1-\eta)H_0\preceq b^{-t}H\preceq(1+\eta)H_0.
\]
The first inequality follows from the Euclidean operator norm bound on the matrix and the trace bound on the largest eigenvalue of \(H_0^{-1}\). The second follows by summing the geometric series. In particular \(H\) is positive definite.

Write \(h=\mu(L)\le M\). A minimizer for \(H_0\) has one component zero and the other of energy \(h\) in \(G\). Every nonzero vector outside this shell has integral \(H_0\)-energy at least \(h+1\). Since \((1-\eta)(h+1)>(1+\eta)h\), every \(H\)-minimizer belongs to the original shell. On either fixed lattice \(\{(x,\pm x)\}\), the least initial energy is \(2h\). Hence the ratio of its new minimum to the new parent minimum is at least \(2(1-\eta)/(1+\eta)>2-\epsilon\). For the planted presentation, a child minimizer also projects to an original \(G\)-minimum by the same integral gap applied to \(2G\). Exact recovery by this projection uses the two displayed components. Viewed over the lower field the child has ring rank \(2r\).

There are \(O(D^2)\) forms before elimination. Powers through \(n\) of the integral input matrices, invariant sums, rational elimination pivots and \(H_0^{-1}\) all have polynomial bit length by matrix multiplication and minor bounds. The output entries need \(O(t\log b)\) additional bits beyond the largest constituent. Thus the price includes writing the full Gram and depends polynomially on the input and the bit length of \(\epsilon\).

## Determining every integral symmetry and projection

If \(U\) is an integral isometry of \(H\), then \(H_0[Ue_i]\le2M\) on every basis vector by the two metric bounds. Thus each integer difference
\[
 (Ue_i)^{\mathsf T}B_j(Ue_k)-e_i^{\mathsf T} B_j e_k
\]
has absolute value at most \(3C_0M<b\). The equality for \(H\) gives an integer base-\(b\) relation on these differences. Reduction modulo \(b\), division by \(b\), and repetition show that every difference vanishes, including that for the leading \(H_0\). It follows that \(U\) commutes with every \(H_0^{-1}B_j\).

An orthogonal direct sum of \(W\) would provide an integral \(H\)-orthogonal projection \(P\). Both \(P\) and \(1-P\) are contractions for \(H\). So \(H_0[Pe_i]\) and \(H_0[(1-P)e_i]\) are at most \(2M\). Apply the same base-\(b\) argument to \((Pe_i)^{\mathsf T}H(1-P)e_k=0\). Each constituent form pairs the two summands orthogonally. In particular \(P\) is \(H_0\)-self-adjoint and commutes with all \(H_0^{-1}B_j\).

Let \(K=\mathbb Q(\zeta)\) and \(F=\mathbb Q(\zeta^2)\). The algebra generated by \(Z,T\) is
\[
 \mathcal A=\{a(Z)+b'(Z)T : a,b'\in K\}\ \cong\ \operatorname{End}_F(K)=M_2(F).
\]
Indeed the relation is \(Ta(Z)=\sigma(a)(Z)T\). In the model on \(K\), \(x\mapsto ax+b'\sigma x\) is zero only if \(a=b'=0\), as evaluation on \(1,\zeta\) shows. These maps have the full \(F\)-dimension four. On \(W\), the diagonal and off-diagonal blocks are likewise independent. The \(F\)-dimension of \(W_{\mathbb Q}\) is \(4r\), so the standard two-dimensional representation has multiplicity \(k=2r\). Its commuting algebra is \(\mathcal E=M_k(F)\) and the commutant of \(\mathcal E\) in rational endomorphisms is \(\mathcal A\), as one sees using matrix units.

The \(H_0^{-1}B_j\) span the \(H_0\)-self-adjoint part of \(\mathcal E\). They generate the **entire** \(\mathcal E\) as a rational algebra. To see this, the adjoint sends the central scalar \(Z^2\) to \(Z^{-2}\), hence acts on \(F\) by complex conjugation. After extending scalars to \(\mathbb C\) the matrix factors of \(\mathcal E\) come in pairs indexed by conjugate embeddings of \(F\). The extended adjoint interchanges the factors by a linear anti-isomorphism \(A\mapsto A^\dagger\). All pairs \((A,A^\dagger)\), supported on this pair, lie in the complexified self-adjoint span because self-adjointness is a rational linear system. Choose matrices with nonzero commutator \(D_1\), possible for \(k\ge2\). Commuting their self-adjoint pairs gives \((D_1,-D_1^\dagger)\), and \((D_1,D_1^\dagger)\) is also available. Their sum isolates a nonzero matrix in the first factor. Left and right multiplication by the available pairs generates that entire factor since a full matrix algebra is simple. The second factor follows in the same way. This proves generation after extension and hence over \(\mathbb Q\).

Consequently every \(U\) and \(P\) above belongs to \(\mathcal A\). For an integral operator \(a(Z)+b'(Z)T\), its top two blocks imply \(aL\subseteq L\) and \(b'L\subseteq L\). Their integral multiplication matrices imply that both field elements are algebraic integers, hence \(a,b'\in R\). This argument also applies to nonfree \(L\).

In the two-dimensional representation over \(F\), a nontrivial idempotent has trace one. The trace of \(a+b'\sigma\) is \(a+\sigma a\), since \(b'\sigma\) has trace zero on the basis \(1,\zeta\). For integral \(a\), writing \(R=O_F\oplus\zeta O_F\) shows \(a+\sigma a\in2O_F\). Therefore every integral orthogonal projection is zero or the identity, which proves indecomposability.

For a full integral isometry \(U=a(Z)+b'(Z)T\), the identity component of \(U^*U=1\) in \(\mathcal A\), with the \(H_0\)-adjoint, gives
\[
                    \bar a a+\sigma(\overline{b'}b')=1.
\]
Take the normalized trace from \(K\) to \(\mathbb Q\). The dyadic power basis is orthonormal for this trace pairing, so the sum of the squares of all the integer coefficients of \(a,b'\) is one. Thus all isometries belong to \(\{Z^j,Z^jT:0\le j<2n\}\), and each listed operator preserves \(H\) by construction. A conductor involution has the second form. Its square is \(Z^{(n+2)j}\). Since \(\gcd(n+2,2n)=2\), only \(T\) and \(-T\) qualify.

In fact every parent minimum has trivial stabilizer in the full isometry group. More generally, evaluating the rational span of all isometries on a minimum is injective. On a minimum \((v,0)\) the operator \(a(Z)+b'(Z)T\) returns \((a(J)v,b'(-J)v)\). Since \(v\ne0\) and both scalar actions are field actions, this vanishes only for \(a=b'=0\). The second copy follows by applying \(T\). Thus even the kernels of all nonzero rational operators in this span miss every shortest vector. This statement also excludes using the images of its proper idempotents as a covering family, since an idempotent's image is the kernel of its complement.

The upper endpoint is strict for the encoded inputs. The \(n\) vectors \(J^jv\), \(0\le j<n\), are rationally independent. Choose an integral functional \(\ell\) vanishing on all except \(v\), with \(\ell(v)\ne0\). On the two copies use the symmetric cross pairing
\[
 F_\ell(x,y)=\sum_{j=0}^{n-1}(-1)^j\ell(J^j x)\ell(J^j y).
\]
Since \(F_\ell(Jx,Jy)=-F_\ell(x,y)\), the form with this cross block, its transpose, and zero diagonal blocks is \(Z,T\)-invariant. On the pair \((v,0),(0,v)\) it takes value \(\ell(v)^2\). Thus some \(B_j\) also pairs these vectors nontrivially. Each integer pairing on this pair has magnitude at most \(C_0 M<b\). The base-\(b\) argument shows their encoded cross pairing is nonzero. The two energies \(H[(v,\pm v)]\) have mean \(2\mu(W)\) and are distinct. The two fixed lattices are isometric under \(Z\), so each has minimum strictly below \(2\mu(W)\).

## A sharp rank-two family

On \(R^2\) use the ordinary power bases, let \(X\) denote the signed shift, and put \(A=X+X^{-1}\), \(B=X-X^{-1}\). The scalar acts by \(J=\operatorname{diag}(X,X)\). Give the lattice the Gram
\[
 5I+E,\qquad E=\begin{pmatrix} A&B\\-B&-A\end{pmatrix},\qquad
 T(u,v)=(\sigma v,\sigma u).
\]
Here \(E\) is symmetric, \(E^2=4I\), and \(T\) is an isometric conductor involution. Every signed coordinate vector has energy five. Every other nonzero integral vector has energy at least six since \(5I+E\succeq3I\). The graph of nonorthogonal basis vectors is connected. The \(A\) entries join neighboring sites within each half, and \(B\) joins the halves. In an integral orthogonal decomposition a shortest vector must belong to a single summand. Connectedness therefore places the entire basis in the same summand.

Every scalar-linear isometry must permute the two signed scalar orbits of shortest vectors. It preserves each orbit because the inner product of an axis with its first rotation is \(+1\) in the first orbit and \(-1\) in the second. Hence it acts on each by a scalar power of \(X\). The nonzero cross block \(B\), which is invertible over the field, forces those powers to agree. Composing with \(T\) gives all conductor-semilinear isometries and the square test again yields only \(\pm T\). Their fixed words are \((u,\pm\sigma u)\). For a signed monomial \(u\) the energy is ten, since \(A,B\) have zero diagonal. Every \(u\) with coefficient squared length at least two gives energy at least twelve. Thus the parent minimum is exactly five and both fixed minima are exactly ten at every dyadic degree \(n\ge4\).

## Two tests for an exact degree drop

These tests use any specified isometric conductor involution on the actual input. Write \(C=L^T\), \(m=n/2\), \(i=J^{n/2}\), and \(c=\mu(C)\).

1. Compute whether \((1+T)L\subseteq (1+i)L\) by integral linear algebra. The same condition holds for \(1-T\) since \(2=(1+i)(1-i)\). For a mixed minimum \(v\), divide both fixed vectors in the upper-bound proof by \(1+i\). They remain integral and nonzero, and their squared lengths now sum to \(2\mu(L)\). The smaller is a minimum in \(C\). Pure minima already have a fixed representative.
2. For rank at least two, let \(D_{2m}\) be any proved lower bound on the covolume of a rank-\(2m\) sublattice of \(C\) in its span. If
   \[
                         D_{2m}>[2(c-1)]^m ,
   \]
   then \(\mu(L)=c\). At rank two set \(D_{2m}=\sqrt{\det G_C}\). This requires only an integer determinant and the child minimum.

For the second test, suppose \(\mu(L)<c\) and take a parent minimizer \(v\). If \(Tv\in Kv\), then \(L\cap Kv\) is an integral rank-one lattice preserved by \(T\). Its fixed child attains its minimum, giving a vector of energy \(\mu(L)\) in \(C\), a contradiction by the rank-one theorem. Thus \(v,Tv\) are field-independent. Consequently \(a=v+Tv\) and \(b'=J^{-1}(v-Tv)\) are \(F\)-independent since \(v,Tv\) are in their \(K\)-span. Their \(m\) rotations each by \(J^2\) give \(2m\) independent integral vectors in \(C\). Hadamard's inequality bounds their covolume by
\[
       \big(q(a)q(b')\big)^{m/2}
            \le \left(\frac{q(a)+q(b')}{2}\right)^m=(2\mu(L))^m.
\]
Integer energies give \(\mu(L)\le c-1\), contradicting the test. If squared energies were first scaled to integers, use those scaled units throughout. [Rank-one fixed-child theorem](CONDUCTOR_FOLD.md)

In higher rank the canonical filtration of \(C\) supplies \(D_{2m}\). List the normalized covolumes of its semistable quotients in increasing order, each repeated by its rational dimension. Use the product of the first \(2m\) entries. For any sublattice, intersect it with the filtration and use the induced chain on the sublattice. Projecting a successive piece orthogonally off the entire preceding filtration space can only reduce its covolume relative to projecting off its own preceding space. Its integral image in the filtration quotient has covolume at least that quotient's normalized covolume raised to the image rank, by semistability. Multiplying the inequalities proves the claimed lower bound. At fixed ring rank the covolume comparison is exact by squaring and taking common powers. The filtration spaces are invariant under \(J^2\), so their dimensions are multiples of \(m\) and there are at most \(r\) pieces. [Canonical filtration computation, Corollary 9.9](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L388)

For an example where the determinant test adds a case, keep the same \(J,T\) on \(R^2\) and use \(q(u,v)=\|u+v\|^2+5\|u-v\|^2\) in the coefficient norm. The first test fails already on \((1,0)\). Writing \(u=a+Xb'\) in the lower power bases gives \(q(u,\sigma u)=4\|a\|^2+20\|b'\|^2\). Hence \(c=4\) and \(\det G_C=80^m>36^m=[2(c-1)]^{2m}\). The cut certifies an exact minimum at every degree.

## The remaining search is a match between two child residues

For any supplied \(T\), the trace coordinates \((a,b')=((1+T)v,J^{-1}(1-T)v)\) have inverse \(v=(a+Jb')/2\) and satisfy \(4q(v)=q(a)+q(b')\). Their image in \(C^2\) is exactly the set with \(a+Jb'\in2L\). Modulo \(2C\) this image is the graph of an isomorphism \(\phi:D\to D\) on a subgroup of \(C/2C\). Indeed, if one residue is zero, original membership forces the other to be zero because both eigensublattices are saturated. Multiplication by \(J\) sends \((a,b')\) to \((J^2 b',a)\), so the two projections coincide, and \(\phi^2=J^{-2}\) on \(D\). Integer normal form computes the graph from the input.

Write \(e(z)=\min_{x\in z+2C}q(x)\) for a residue in \(C/2C\). The zero residue pair has least nonzero parent energy \(c\). Every other compatible pair of residues permits independent choices of representatives. Thus
\[
           \mu(L)=\min\left(c,\ \frac14\min_{0\ne z\in D}
                                      \big(e(z)+e(\phi z)\big)\right),
\]
with the inner minimum infinite when \(D=0\). In particular \(\mu(L)=c/2\) precisely when two child minima have compatible nonzero residues. A single verified pair then certifies optimality.

In the general reduction, any parent minimizer yields two compatible child vectors with individual energies between \(c\) and \(\frac{2+\epsilon}{2-\epsilon}c\). Indeed both traces are nonzero and their energies sum to \(4\mu(W)\). Consequently it suffices to find the least compatible pair among child vectors in this arbitrarily narrow relative energy interval, given \(c\). A list of those vectors can be joined by indexing the least energy at each attained residue. A uniform quasipolynomial bound for computing the minimum and finding a compatible pair, including the recursive work, is still needed.

For recovering the original input answer one can even use **any** compatible nonzero pair in a sufficiently narrow interval. Set \(\delta=1/[4(M+1)]\) and choose \(\epsilon=\delta/4\) in the reduction. The ratio \((2+\epsilon)/(2-\epsilon)\) is less than \(1+\delta\), so the requested pair exists with both energies at most \((1+\delta)c\). Every such pair yields a parent vector \(w\) satisfying
\[
        0<H_0[w]\ \le\
          \frac{(1+\delta)(1+\eta)}{1-\eta}\,\mu(L)<\mu(L)+1 .
\]
Here \(c\le 2b^t(1+\eta)\mu(L)\), \(\eta<\delta/32\), and \(\mu(L)\le M\). Its integral initial energy therefore equals \(\mu(L)\), so reading the nonzero component solves the original instance. The relative window width has polynomial bit length. Each nonzero residue even has at most one pair of opposite representatives of energy below \(2c\). If \(x,y\) represented the same residue with \(x\ne\pm y\), both \((x+y)/2\) and \((x-y)/2\) would be nonzero in \(C\), forcing \(q(x)+q(y)\ge4c\). This isolates the outstanding selection problem to identifying a compatible residue with short representatives on both sides.

At the exact endpoint, one child minimum can supply both representatives. Enumerate its orbit under lower-field-linear isometries of \(C\) and test all pairs for \(a+Jb'\in2L\). A match gives a shortest parent vector by the formula above. The orbit bound and acquisition cost are given below. On the sharp family, writing \(C=\{(u,\sigma u)\}\), its Gram on \(u\) is \(10I+4P\), where \(P\) exchanges sites \(2j,2j+1\). Indeed \(A+B\sigma=2P\). Both \(P\) and \(X^2\) are lower-field-linear child isometries. Their actions reach every signed monomial from any child minimum, including a compatible pair for the parent word \((1,0)\). At every deeper edge the same two coefficients per lower-field site have a constant Gram, so coefficientwise substitution \(Y\mapsto -Y\) preserves the lattice and satisfies the divisibility test above. This gives an exact search through the entire tower for this family. On the encoded inputs with strict ratio below two, two child minima can never supply a compatible nonzero pair.

The actual matching map matters even when the complete child metric is available. For \(m=n/2\ge4\), take \(S=\mathbb Z[\eta]\) with \(\eta=\zeta^2\), put \(P=S^2\), and form
\[
  L_A=\{(u,v)\in P^2:v\equiv Au\bmod 2P\},\quad
  J(u,v)=(\eta v,u),\quad T(u,v)=(u,-v)
\]
in the ordinary coefficient norm. Over \(S/2S\) choose
\[
 A_0=\begin{pmatrix}0&\eta^{-1}\\1&0\end{pmatrix},\qquad
 U=\begin{pmatrix}1&s\\0&1\end{pmatrix},\qquad
 s=1+\eta+\eta^2,\qquad A_1=U A_0 U^{-1}.
\]
Both graphs have \(\eta A^2=1\), as required for scalar stability. The fixed lattices are identical copies of \(2P\), of squared minimum four, and the two residue actions are conjugate by \(U\). For \(A_0\), the pair of unit vectors \((e_1,e_2)\) gives parent energy two, which is optimal. For \(A_1\), its diagonal entries are \(s\), of binary weight three. The same holds up to rotation for \(A_1^{-1}=\eta A_1\). A mixed pair of energy at most three would have a signed unit on one side and energy at most two on the other. Every relevant column rotation has at least three nonzero binary sites, excluding that pair. A pure fixed vector attains four. Hence the same child lattice and isomorphic residue actions allow either endpoint of the factor-two bound.

For a full residue graph on a rank-two fixed child, a compatible integral square root of squared distortion at most three can be recovered in quantum quasipolynomial time. It reduces the parent search to a single changed metric on the child. Growing examples force the first compatible pair arbitrarily far down the list of distinct child energies. [Input-only operator recovery and exact examples](CONDUCTOR_SQUARE_ROOT_LIFTS.md)

## Cost of finding the involutions

Use the module-isometry algorithm between \((G,J)\) and \((G,-J)\). Its output describes all intertwining isometries by coset representatives and generators. Enumerate the finite sets and keep the involutions. All surviving matrices can be checked exactly. [Module isometries, Theorem 31.5](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean#L340)

To bound the enumeration, embed the finite group \(H\) of scalar-linear isometries in \(\mathrm{GL}_r(\mathbb C)\) by one fixed embedding of \(K\). Each eigenvalue is a root of unity of degree at most \(rn\) over \(\mathbb Q\). Its order \(s\) satisfies \(\varphi(s)\ge\sqrt{s/2}\), directly from the product formula for \(\varphi\). There are therefore \(O((rn)^4)\) possible eigenvalues, and at most \((2rn)^{O(r)}\) possible traces. Choose a basis of the complex span of \(H\) from among its elements \(h_1,\ldots,h_e\), with \(e\le r^2\). The readings \(\operatorname{Tr}(g h_j)\) distinguish all \(g\in H\). Indeed, after unitarizing this finite representation, the adjoint of the difference of two group elements belongs to the same span. Equal readings would force the squared Hilbert–Schmidt norm of the difference to vanish. Thus \(|H|\le(2rn)^{O(r^3)}\). The intertwining isometries are empty or a coset of \(H\), giving the same bound on distinct branches.

Compute all fixed children down to degree two. At the leaves solve ordinary SVP in dimension \(2r\). Propagate an exact child witness when the rank-one theorem or either displayed test certifies equality. Also test the orbit of a returned child witness for an exact endpoint match, obtaining the child automorphisms by the same isometry algorithm on \(C\). A node with no such witness is inconclusive. The resulting algorithm finds a witness on every chain where the equality tests pass or every returned minimum at a required matching edge has a compatible pair in its orbit. Its total bounded-error cost at fixed rank is \(n^{O_r(\log n)}\operatorname{poly}(S)\), where \(S\) is the input bit length. Indeed, the product of the polynomial branching bounds over \(\log_2 n\) levels is quasipolynomial, as is the per-node filtration and isometry cost. Choose the local error bound using the total node bound. A cutoff at a constant multiple of the expected total work keeps the probability of exceeding the budget bounded by Markov's inequality.

For bit complexity, \(2L\subseteq C\oplus JC\subseteq L\). Orthogonality gives \(\det G_C=[L:C\oplus JC]\sqrt{\det G}\), so \(\log_2\det G_C\le rn+\tfrac12\log_2\det G\). Refresh bases by exact size-reduced LLL at each node. Integrality and the Lovász inequalities bound the successive squared Gram–Schmidt lengths from below by \(2^{1-j}\), and their product is the Gram determinant. This gives polynomial bit length for each reduced Gram, its inverse and every isometry on it. Normal forms, basis changes and witness transport along a logarithmic-depth branch retain polynomial bit length. The sharp rank-two family above fails every first-edge equality test.

## Exact replays

- Run **python3 experiments/conductor_symmetry_reduction.py** for the integer construction. It checks an index-17 prime ideal in a nonorthonormal lattice basis and a free rank-two module. On both, complete bounded enumeration verifies that every parent minimizer decodes correctly and both fixed-child ratios exceed \(15/8\). It also computes the algebra generated by the invariant forms until its dimension stabilizes. [Reduction and verification](../code/experiments/conductor_symmetry_reduction.py)
- Run **python3 experiments/conductor_symmetry_examples.py** for degrees 4, 8 and 16. At degree 8 it checks all 512 possible semilinear actions on the two shortest orbits, finds exactly the two involutions, and verifies squared minima 5 and 10. Joining the orbit of one child minimum recovers all 32 parent minima. On the determinant example at the same degree it verifies \(40{,}960{,}000>1{,}679{,}616\) and independently obtains the parent minimum 4. It also checks the two distinct residue maps at degrees 8 and 16. [Sharp examples and certificate](../code/experiments/conductor_symmetry_examples.py)
