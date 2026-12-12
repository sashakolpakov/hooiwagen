# An even unimodular rank-two graph with no integral reflection in a shortest line

Two free lattices over \(R=\mathbb Z[\zeta_{32}]\), with the same marked scalar action and the coefficient metric, have squared minima 2 and 4. The second has **146,880 shortest vectors on 4,186 distinct \(K\)-lines**, where \(K=\mathbb Q(\zeta_{32})\). The orthogonal reflection in every one of these lines fails to preserve the lattice. Both conclusions persist in every dyadic extension of \(K\).

## Inputs and witnesses

Write \(X=\zeta_{32}\), \(q(x)=\sum_{j=0}^{15}x_j^2\) in the power basis, and use the sum metric on \(K^2\). For \(f\in R\) take the graph
\[
 L(f)=\tfrac12\{(x,y)\in R^2:y\equiv fx\pmod {4R}\}.
\]
Its free \(R\)-basis is \((1,f)/2,(0,2)\). Thus the signed cyclic shift on each basis vector gives the same integral scalar matrix for both inputs. If \(C_f\) denotes negacyclic multiplication by \(f\), the integral-coordinate Gram is
\[
 G(f)=\frac14\begin{pmatrix}I+C_f^{\mathsf T}C_f&4C_f^{\mathsf T}\\4C_f&16I\end{pmatrix}.
\]
The graph has covolume \(4^{16}/2^{32}=1\). The two conditions \(f\bar f\equiv-1\bmod 4R\) and \(q(f)\equiv7\bmod8\) make the Gram integral with even diagonal. This is Construction A for a Type II code over \(\mathbb Z/4\mathbb Z\). Extremal length-32 codes in this construction have an extensive literature. The calculation below concerns the specified scalar and its integral line reflections. [Harada, *On the residue codes of extremal Type II \(\mathbb Z_4\)-codes of lengths 32 and 40*](https://arxiv.org/abs/1104.3925)

* For \(f_0=1+X^4-X^8+2X^{12}\), the first basis vector already has squared norm 2. The four coefficient residues modulo 4 split \(L(f_0)\) orthogonally into four equal degree-four graphs. In the smaller ring the slope \((1,1,-1,2)\) has signed autocorrelations \((7,-4,0,4)\). Each graph has 240 norm-two vectors, as a direct four-coordinate enumeration verifies, giving 960 in \(L(f_0)\).
* For the second graph take the slope \(f\) with ascending coefficients
  \[
  (1,0,2,1,2,-1,2,2,1,0,2,-1,1,-1,0,2).
  \]
  Its autocorrelations \(\langle f,X^jf\rangle\) are \((31,0,12,4,8,4,8,0,0,0,-8,-4,-8,-4,-12,0)\). The vector \((0,2)\) has squared norm 4. The following exhaustive count certifies its minimality.

## Exact first shell

In unscaled coordinates the map \((x,y)\mapsto(\bar y,-\bar x)\) exchanges the two energies and preserves the graph congruence by \(f\bar f\equiv-1\bmod4\). A putative norm-two vector has \(q(x)+q(y)=8\), so we may take \(q(x)\le4\). If \(x=0\), a nonzero \(y\in4R\) costs at least 16. For each other \(x\), the least possible \(q(y)\) is the sum of \(0,1,4,1\) over the residue digits \(0,1,2,3\) of \(fx\). The least total over all 34,144 nonzero \(x\) with \(q(x)\le4\) is 16. Evenness then proves that the exhibited norm 4 is the minimum.

For the full shell, one track has energy at most 8. The table counts all choices for that track, followed by all compatible second tracks of exactly the complementary energy. A residue digit 2 gives two nearest lifts. For \(x\ne0\) any second track in a shortest vector must be such a nearest lift, since replacing a more expensive lift leaves a nonzero graph vector of smaller norm.

| \(q(x)\) | First-track vectors tested | Pairs with \(q(x)+q(y)=16\) |
|---:|---:|---:|
| 0 | 1 | 32 |
| 1 | 32 | 0 |
| 2 | 480 | 0 |
| 3 | 4,480 | 704 |
| 4 | 29,152 | 3,648 |
| 5 | 140,736 | 10,688 |
| 6 | 525,952 | 19,200 |
| 7 | 1,580,800 | 25,472 |
| 8 | 3,994,080 | 27,392 |

Double the last column for energies below 8 and count its final row once. This gives 146,880. In the convention \(\Theta_L(u)=\sum_{v\in L}u^{q(v)}\), the two first shells therefore give \(1+960u^2+O(u^4)\) and \(1+146880u^4+O(u^6)\).

## Line reflections

Fix an unscaled shell word \(v=(x,y)\). Put \(s=(y-fx)/4\in R\) and \(h=x\bar x+y\bar y\in K^+\). The \(K\)-linear orthogonal reflection acting by \(-1\) on \(Kv\) and \(+1\) on its Hermitian orthogonal complement has matrix \(I-D_v\) in the unscaled graph basis \((1,f),(0,4)\), where
\[
     D_v=\frac2h\begin{pmatrix}x\\s\end{pmatrix}
                  \begin{pmatrix}\bar x+f\bar y&4\bar y\end{pmatrix}.
\]
Because the basis is free and the reflection is an involution, it preserves the graph exactly when all four entries of \(D_v\) belong to \(R\). For example the witness \((0,4)\) has denominator 2 in this test.

The 32 signed scalar rotations of each word have identical \(D_v\). The replay removes the complete orbit from the enumerated shell and tests a representative by polynomial Euclid modulo \(X^{16}+1\). **Zero of the 4,590 orbits give an integral reflection.** The smallest common denominator of the four entries is 2 on 78 orbits, and the largest is 18,817 on 216. Independently grouping by the projective slope \(y/x\), with a separate vertical line, gives the following count. The denominator agrees across every group.

| Signed rotation orbits on one \(K\)-line | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Distinct lines | 3,892 | 228 | 42 | 12 | 4 | 8 |

In fact the \(R\)-linear isometries stabilizing any one of these lines are exactly the central scalar roots of unity. Such an isometry preserves the Hermitian form, since its traces against all scalars recover the full form. Hence it preserves the two orthogonal \(K\)-lines. Its eigenvalues on them preserve the two rank-one fractional ideals obtained by intersecting with the graph, so they are units of \(R\). Their absolute values are one at every embedding, hence both are roots of unity. If they differ, divide by the eigenvalue on the perpendicular line. The ratio has nontrivial power-of-two order, and a power of the resulting integral isometry would give precisely the excluded reflection.

### Exact cost of making a reflection integral

Write \(s_v=I-D_v\), \(L=L(f)\), and \(\Delta(v)=[L:L\cap s_vL]\). This is the order of the image of \(D_v\) in \((d^{-1}L)/L\), where \(d\) is its least positive common denominator. All the denominators in the fixture are squarefree, by exact factorization. Let \(A\) be the \(32\times32\) integral-coordinate matrix of \(dD_v\). The Chinese remainder theorem gives
\[
                 \Delta(v)=\prod_{p\mid d}p^{\operatorname{rank}_{\mathbb F_p}(A\bmod p)} .
\]
The smallest index is **64 on two distinct shortest lines**. The next indices are 961 on 24 lines and 1,024 on eight. One unscaled witness for 64 is
\[
  x=-2+X^4+X^7+X^9-X^{12}-X^{13}-X^{14},\qquad
  y=-X^7+X^9-X^{10}+X^{11}-X^{13}-X^{15}.
\]
Here \(q(x)+q(y)=10+6=16\), \(d=2\), and \(2D_v\) has binary rank six. The coordinate-axis witness has index \(2^{16}\).

For \(N=16t\) dyadic, put \(R'=\mathbb Z[\xi]\) with \(\xi=\zeta_{2N}\) and \(X=\xi^t\). Extend either graph to \(R'\), retaining the coefficient metric. The basis \(1,\xi,\ldots,\xi^{t-1}\) over \(R\) splits the expanded graphs as \(t\) orthogonal coefficient blocks. Every shortest vector lies in a single block, so the second graph has \(146880t\) minimum vectors \(\xi^jv\). The phase \(\xi^j\) cancels from \(D_{\xi^jv}\), whose entries lie in \(K\), and the matrix acts on each block by \(D_v\). The index for that line is exactly \(\Delta(v)^t\), and the 4,186 base lines remain distinct over the larger field.

For any full commensurable lattice \(M\) preserved by the reflection \(s\), set \(U=M\cap L'\) with \(L'=R'L\). The injection \(U/(U\cap sU)\hookrightarrow M/sU\) gives \([L':L'\cap sL']\le[L':U][M:U]\). Taking \(M=L'\cap sL'\) attains equality. Consequently the smallest index product needed to make **any** shortest-line reflection integral is exactly \(64^t=2^{3N/8}\). This conclusion also applies to searching neighbors for nonscalar \(R'\)-linear isometries stabilizing a shortest line, by the eigenphase argument above. [General neighbor-index formula](REFLECTION_NEIGHBOR_INDEX.md)

The replay uses Python 3 and python-flint. Run the following command from the repository root for both slopes, the full denominator histogram and all shell counts. [Exact replay](../code/experiments/even_rank_two_graph.py)

    python3 experiments/even_rank_two_graph.py

## Locally isometric even rank-two lattices with linearly separated minima

There is also a construction with growing minimum. Let \(n\ge4\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), and \(U=J/\bar J\) a rank-one fractional ideal with coefficient norm. At each rational prime \(\ell\), take a generator \(j\) of \(J\otimes\mathbb Z_\ell\). Multiplication by \(\bar j/j\) identifies \(U\otimes\mathbb Z_\ell\) isometrically with \(R\otimes\mathbb Z_\ell\). Thus \(U\) is odd and unimodular. Choose a characteristic \(k\in U\), so \(\langle k,x\rangle\equiv q(x)\bmod2\). Such a class exists uniquely modulo \(2U\) by unimodularity. Form
\[
 D=\{(x,y)\in U\oplus\bar U:q(x)+q(y)\equiv0\bmod2\},\qquad
 w=(k,\bar k)/2,\qquad E(U)=D+\mathbb Zw.
\]
In the local cube at two every coordinate of \(k\) is odd, giving \(q(k)\equiv n\bmod8\). Hence \(q(w)=q(k)/2\) is even. The characteristic congruence gives \(\langle w,D\rangle\subseteq\mathbb Z\), and \(2w\in D\) while \(w\notin U\oplus\bar U\). The two index-two changes make \(E(U)\) even unimodular. Scalar multiplication preserves \(D\). For \(\zeta=\zeta_{2n}\), put \(z=(\zeta-1)k/2\in U\), using the uniqueness of the characteristic class. Then \((\zeta-1)w=(z,-\overline{\zeta^{-1}z})\in D\). The two index-two quotients have the same order ideal, the unique prime above 2, so \(E(U)\) has the same Steinitz class as \(U\oplus\bar U\), which is free because \(U\bar U=R\).

These rank-two lattices are mutually isometric over every \(\mathbb Z_\ell\) by isometries respecting all marked scalars. At odd primes the two changes have no effect. At two use the conjugate local isometries on the two tracks. In the cube the transported characteristic differs from the all-ones characteristic by \(2z'\). The change of \(w\) is \((z',\bar z')\), which belongs to the transported \(D\). The marked even neighbor is therefore independent of \(U\) locally.

Every nonzero vector in \(D\) costs at least \(\mu(U)\). In \(w+D\), twice each track is a nonzero vector of \(U\) or \(\bar U\), hence the total cost is at least \(\mu(U)/2\). The vectors \((v,\bar v)\in D\) give the opposite bound \(\mu(E(U))\le2\mu(U)\). Choose a degree-\(n\) ideal \(U_1\) with \(\mu(U_1)>cn\) from the relative-class count. For a fixed dyadic \(t>8/c\), extend such an ideal from degree \(n/t\) to obtain \(U_2\). The extension splits orthogonally and the unimodular cube bound gives \(cn/t<\mu(U_2)\le n/t\). Thus both marked even rank-two lattices have linearly growing minima, and their minima differ by at least \(cn/4\), despite agreement of all local data. The ideals have polynomial-bit presentations, and the characteristic class and the resulting neighbor require only integral linear algebra. [Relative-class bound and input sizes](IDEAL_CLASS_MINIMUM.md) · [Local isometries and the extension argument](THETA_LOCAL_DATA_GAP.md)

Rank two is the smallest possible ring rank for a positive even unimodular lattice with this marked action. In ring rank \(r\) the quotient \(L/(1-\zeta)L\) has order \(2^r\). It has the perfect alternating pairing \(\langle(1-\zeta)^{-1}x,y\rangle\bmod\mathbb Z\). Indeed, conjugating \(\zeta\) gives its adjoint, and \((1-\zeta^{-1})(1-\zeta)^{-1}=-\zeta^{-1}\) makes the pairing well-defined. Unimodularity gives nondegeneracy, and \((1-\zeta)^{-1}+(1-\zeta^{-1})^{-1}=1\) gives diagonal \(q(x)/2\in\mathbb Z\). Its order is therefore a square, forcing \(r\) even.
