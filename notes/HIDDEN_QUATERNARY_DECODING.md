# Finding shortest vectors in hidden quaternary code lattices

The input consists of a positive integral Gram matrix and an integral isometry \(J\) with \(J^n=-I\), where \(n\ge2\) is a power of two. Their integer dimension is \(D=rn\). Consider inputs isometric to
\[
       L(C)=\tfrac12\{z\in\mathbb Z^D:z\bmod4\in C\}.
\]
Here \(C\) is a Type II code over \(\mathbb Z/4\mathbb Z\): it is self-dual for the coordinate dot product, and all its Euclidean weights are divisible by eight. In these coordinates \(J\) acts by \(r\) negative signed cycles of length \(n\). Neither this frame nor the code is supplied. The lattice is even and unimodular, and each hidden axis supplies a vector \(2e_i\) of squared length four. The task is to return a shortest vector in the **supplied integer basis**.

Write \(C_1=C\bmod2\). Let \(S_C\) be the space of binary masks whose coordinate sign changes preserve \(L(C)\). Partition the coordinates by declaring \(i,j\) equivalent if every such mask takes the same value at \(i,j\). Write \(b\) for the smallest class size.

**Theorem.** At fixed ring rank, given an upper bound \(b_0\ge b\), there is a bounded-error quantum exact shortest-vector algorithm of bit complexity
\[
           n^{O_r(\log(2n))}\,2^{O(b_0)}\,\operatorname{poly}(\beta)
\]
where \(\beta\) is the input length. In particular a polylogarithmic bound suffices for quasipolynomial time. One small coordinate direct summand of the binary residue code suffices. The other components may be large, and the quaternary lift is arbitrary. Besides the numerical stopping dimension the algorithm uses only the Gram and scalar matrices.

## Why coordinate signs reveal a short vector

Write \(C_2=\{w\in\mathbb F_2^D:2w\in C\}\). Self-duality gives \(C_2=C_1^\perp\), since \(2w\) is orthogonal to \(C\) modulo four exactly when \(w\) is orthogonal to \(C_1\) modulo two. A sign change with mask \(s\) subtracts \(2(s*z)\) from a word lift, where \(*\) denotes coordinatewise multiplication. Consequently
\[
       S_C=\{s:(s*u)\cdot v=0\text{ for all }u,v\in C_1\}
           =\langle u*v:u,v\in C_1\rangle^\perp .
\]
Rains studied this kernel of coordinate negations in the classification of lifts of a binary residue code. The displayed formula expresses the kernel using just the binary data. [Rains, §§2–3](https://doi.org/10.1016/S0012-365X(98)00358-6)

The mask space is rotation-invariant and contains the all-ones mask. A coordinate summand of \(C_1\) is self-orthogonal since \(C_1\) is; its support indicator belongs to \(S_C\), so the summand contains at least one class. These facts prove the promise without requiring access to a binary code during search.

Follow the support of a chosen smallest class. On this branch the current scalar \(A\) has \(k\le r\) signed cycles of one common length \(m\). The masks on the remaining coordinates obtained by restricting \(S_C\) preserve the restricted lattice. Their vector space \(V\) is stable under the permutation \(P\) of \(A\). If some \(P\)-fixed mask is nonconstant, its sign change commutes with \(A\); its eigensupports separate whole cycles. Keep the one containing the chosen class. This decreases \(k\). If every mask is constant, the remaining coordinates are precisely the chosen class.

Otherwise some mask \(v\) varies and the fixed masks are zero and one. Because \(m\) is a power of two, \((1+P)^m=0\) over \(\mathbb F_2\). In the chain starting at \(v\), the last nonzero derivative is fixed, hence all ones. Its predecessor \(w\) satisfies \(w+Pw=1\). Its sign isometry \(T\) satisfies \(TA=-AT\) and \(T^2=I\). It splits each cycle into even and odd positions. Keep the chosen eigensupport with scalar \(A^2\); \(m\) halves and \(k\) stays the same. The restricted masks remain invariant under the new permutation. Earlier splits kept the entire chosen class, so at most \(r-1+\log_2 n\) proper splits isolate it. The eigenspace intersections are with the original lattice in their rational spans. The surviving lattice therefore contains \(2e_i\) for each coordinate of the class.

## Implementing the descent in an arbitrary basis

At each node enumerate the isometries intertwining \((G,A)\) with \((G,A)\), and, at field degree \(m\ge2\), with \((G,-A)\). Use Theorem 31.5 of *Galactic quasi-polynomial quantum algorithms for integral and module lattices*. Keep involutions and compute their proper nonzero eigensublattices by saturated integer kernels. For a commuting split retain \(A\); for an anticommuting split use \(A^2\). For every proper commuting split the ring rank decreases. In an anticommuting split \(A\) exchanges the two rational eigenspaces, so both their integer dimension and the field degree halve, even on spurious branches. At field degree one the integer dimension is at most \(r\) and one can solve directly. [Published isometry theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L338)

At nodes of dimension at most the search threshold solve ordinary exact SVP and carry the result back to the input basis. Separately run the repository's root algorithm on the original Gram and action. If a root exists, it is shortest. Otherwise every nonzero vector costs at least four, and the true terminal node attains four. All vectors are verified in the input Gram. An early search can stop as soon as it has acquired a word of squared length four and tested for roots. [Root acquisition](REFLECTIVE_VECTORS.md) · [Micciancio–Voulgaris exact SVP](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf)

For each intertwining problem the solutions form, when nonempty, one coset of the scalar-linear isometry group. Its order is at most \(D^{O(r^3)}\), bounding every branch count. There are \(n^{O_r(\log(2n))}\) nodes. Isometry entry bit lengths are linear in the Gram entry bit lengths times a polynomial in dimension, by positive definiteness and the determinant bound. Saturated kernel bases may be taken with this same kind of bound by integer minors and Hermite form. Thus after all basis changes bit lengths grow by a factor at most \(D^{O_r(\log(2n))}\). Amplify the one-sided completeness guarantees for the whole tree budget. If only a promise \(b\le(\log(2\beta))^a\) is specified, use this bound for the terminal threshold; no code-dependent number is required. [Group size and small-index search](BLIND_SMALL_GLUE_FRAMES.md) · [Earlier hidden-coordinate descent](RECURSIVE_NEAR_ISOMETRY.md)

## A family of growing ordinarily indecomposable lattices

Consider a systematic graph over \(R_n=\mathbb Z[X]/(X^n+1)\),
\[
            L(f)=\tfrac12\{(u,v)\in R_n^2:v=fu\bmod4\}.
\]
The congruences \(f\bar f=-1\bmod4\) and \(q_0(f)=7\bmod8\) give a Type II graph, with \(q_0\) squared coefficient length. If the support of \(f\bmod2\) lies in one coset of \((n/d)\mathbb Z/n\), its binary graph splits into \(n/d\) blocks of size \(2d\), up to rotating one lane. Every Type II lift of this residue is covered at polylogarithmic \(d\).

The true branch is also explicit. Rotate the second lane to move the coset to the subfield itself. For \(d\mid m\mid n\), write \(Z=X^{n/m}\), \(R_m=\mathbb Z[Z]\), and \(f=\sum_{\ell<n/m}X^\ell f_\ell(Z)\). The lattice supported in the two pure subfield lanes consists of \((u,v)/2\) with
\[
  u\in I_m=\{u\in R_m:f_\ell u\in4R_m\ \text{for every }\ell>0\},
       \qquad v\equiv f_0u\bmod4R_m .
\]
This ideal contains \(4R_m\), so it is a power of the unique prime above two (possibly the unit ideal) and is Galois-invariant. When \(m>d\) the odd coefficients of \(f_0\) are even. The sign flip \(Z\mapsto-Z\) therefore preserves the displayed lattice, and its plus part is exactly the next pure subfield lattice. The vector \((0,2)\) survives at every degree.

Take the \(2^{n/2}\) lifts of the binary seed of \(1+X^{n/4}-X^{n/2}+2X^{3n/4}\) in the [four-frame class count](FOUR_FRAME_GRAPH_CLASSES.md). A proportion \(1-n^{O(1)}2^{-n/16}\) are rootless, and each marked isometry class accounts for at most \(n^{O(1)}\) slopes. The even coefficients include a unit modulo two. The odd lift coefficients vanish together with probability \(2^{-n/4}\): in the symmetric lift parameter the \(n/4\) odd pairs are independent, and multiplication by the binary seed is invertible in the half-degree ring. Thus almost all the slopes are rootless with mixed parity in their **quaternary** support.

On a rootless graph all \(2e_i\) are shortest. In an ordinary orthogonal decomposition every such axis lies in a single summand. Since the axes span, each summand is a coordinate subspace intersected with the lattice. Project a systematic word \((e_i,f e_i)/2\) onto a different summand. Its first lane is zero, so its second-lane numerator vanishes modulo four. Thus every nonzero output coordinate of \(f e_i\bmod4\) lies in the same summand as \(i\). These edges form a bipartite graph on the two lanes. Two coefficient indices of opposite parity give a difference generating \(\mathbb Z/n\), so this graph is connected. This proves that exponentially many pairwise marked-nonisometric, ordinarily indecomposable hidden lattices of increasing dimension admit the algorithm. The split used in the proof is in the binary residue; the quaternary lattice itself can stay coupled across all coordinates.

## A one-step alternative for large binary blocks

There is a second way to acquire a short vector even when the binary blocks are large. For \(n=2m\) suppose the binary slope belongs to the half-field ring \(A_m=\mathbb F_2[Y]/((1+Y)^m)\), \(Y=X^2\). Write the quaternary slope as \(f_e(Y)+2Xh(Y)\). At the first fixed lattice the additional congruence is \(hu=0\bmod2\). Its sublattice with \(u\) even has index \(2^t\), where \(t=\min(m,v_{1+Y}(h\bmod2))\). Enumerate the hidden sublattices with this small cyclic quotient. On the true one the two physical coordinates are integral and reduce to the binary graph \(v=f_e u\bmod2\) in physical coordinates (after dividing the numerator coordinates by two). That binary graph is self-dual since \(f_e\bar f_e=1\bmod2\), so its Gram is divisible by two. Dividing the Gram by two makes the hidden vector \((0,2)\) a root. Test divisibility and run root recovery on every candidate satisfying it. The valuation only needs to be polylogarithmic. A related restriction before taking fixed points covers some connected binary graphs. [Both small-index algorithms and their precise conditions](HIDDEN_QUATERNARY_LOW_INDEX.md)

For any fixed half-field binary residue admitting at least one Type II lift, uniform sampling among all its Type II lifts gives \(\Pr(t\ge s)\le2^{-\lfloor s/2\rfloor}\) for \(0\le s\le m\). To see this, fix any one such lift \(f_*\). The others are \(f_*(1+2a)\) modulo four where \(a\) is binary, invariant under conjugation, and \(a_{n/2}=0\). Indeed the norm condition gives \(a=\bar a\); the change in squared coefficient length divided by four is \(a_0+q_0(a)=a_{n/2}\bmod2\), using binary unitarity of \(f_*\). The \(m/2\) bits specifying the reciprocal pairs in the odd slice \(a_o\) are independent. This slice has basis
\[
             (1+Y^{-1})(Y+Y^{-1})^j,\qquad 0\le j<m/2.
\]
Each basis vector is fixed by \(b\mapsto Y^{-1}\bar b\), and their distinct valuations \(1+2j\) prove independence. The actual \(h\) runs over an affine translate of this space multiplied by the fixed binary slope, a unit. Reduction modulo \((1+Y)^s\) therefore has rank \(\lfloor s/2\rfloor\), which gives the tail bound including cosets for which the event is empty. No distribution on arbitrary hidden Gram matrices is being assumed.

## Provenance and classical checks

Construction A for Type II quaternary codes, its four-frame, and the role of binary residue codes are classical. The external algorithmic inputs are the module-isometry theorem and the exact solver for small integer dimensions. The repository supplies the hidden-coordinate eigenspace descent, its group-size and bit-cost arguments, and the recovery of all norm-two vectors using the scalar action. The deduction here is that binary signs force a discoverable chain retaining a frame vector in **every** Type II lift satisfying the stated support condition. [Harada on Type II residue codes](https://arxiv.org/abs/1104.3925) · [Group enumeration](BLIND_SMALL_GLUE_FRAMES.md) · [Root recovery](REFLECTIVE_VECTORS.md)

The exact classical replay takes only scrambled Gram and action matrices into its witness search. In degree 16 it found an involution at each of degrees 16 and 8. A single final degree-four sublattice gave a vector of squared length four in the original coordinates. Independent parent enumeration excluded roots. In degree eight the same search returned a root of squared length two. The replay uses PARI isometry calculations and exact enumeration in these finite examples. The theoretical complexity relies on the quantum isometry theorem. Independent structural controls at degree 32 checked 24 subfield intersections in twelve lifts using their known graphs. [Executable replay](../code/experiments/hidden_quaternary_acquisition.py)
