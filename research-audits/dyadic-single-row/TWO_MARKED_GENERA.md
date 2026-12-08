# Two marked genera for the scalar dyadic graph

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(E=\mathbb Q(\zeta_{2n}+\zeta_{2n}^{-1})\), \(K=\mathbb Q(\zeta_{2n})\), and \(Q=2^t\). For \(H\in R\) with \(H\equiv1\bmod 2R\), give \(L_H=\{(x,y)\in R^2:y-Hx\in QR\}\) its coefficient Euclidean metric and specified scalar action by \(\zeta_{2n}\). The associated Hermitian form is \(\bar x x'+\bar y y'\). The scalar products of an integer pair and all its marked rotations recover that Hermitian form coefficient by coefficient. Marked isometry over the integer lattices or their completions therefore preserves it.

**Classification.** For each \(n\) and \(Q\ge4\), the graphs occupy exactly two marked integral genera. Compute
\[
 F_H=(1+H\bar H)/2,\qquad d_H=N_{E/\mathbb Q}(F_H)\bmod4.
\]
The class with \(d_H=1\) contains \(H=1\); the class with \(d_H=3\) contains \(H=1+2\zeta_{2n}\). These statements include \(n=2\), where \(E=\mathbb Q\). For \(Q=2\), the congruence on \(H\) gives only one graph. A genus here specifies isometry over each \(\mathbb Z_\ell\) and over the reals.

**The norm bit.** There is a single place above two. Write \(E_2,K_2\) for its completions. Since \(i=\zeta_{2n}^{n/2}\), \(K_2=E_2(i)\). The unit \(a\in\mathcal O_{E_2}^{\times}\) is a \(K_2/E_2\) norm exactly when \(N_{E_2/\mathbb Q_2}(a)\equiv1\bmod 4\). Indeed the norm character of \(E_2(i)/E_2\) is the character of \(\mathbb Q_2(i)/\mathbb Q_2\) composed with \(N_{E_2/\mathbb Q_2}\), by the functoriality of local reciprocity. The latter character is nontrivial of order two and detects the class \(3\bmod4\) on odd units: ratios of sums of two squares of equal 2-adic valuation have odd unit part \(1\bmod4\). Conversely \(-1\) fails to be a norm, and the index-two norm subgroup contains an element of valuation one, \(N(1+i)=2\); thus the norm units are all of \(1+4\mathbb Z_2\). A unit in the image has a unit preimage by the valuation formula. In particular \(1+4\mathcal O_{E_2}\) consists of norms. Writing \(H=1+2C\) gives \(F_H=1+C+\bar C+2C\bar C\), which is one in the residue field \(\mathbb F_2\) and hence a unit. [Milne, *Class Field Theory*, local reciprocity, norm groups and functoriality](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [Sharifi, Chapter 9, local reciprocity and the quadratic Hilbert symbol](https://math.ucla.edu/~sharifi/notes/algnum-ch09.html)

**Sufficiency.** Put \(v_H=(1,H)^{\mathsf T}\) and
\[
 B_H=\begin{pmatrix}1&-\bar H\\H&1\end{pmatrix},\qquad
 A=B_{H'}B_H^*/2 .
\]
The entries of \(A\) are integral at two since \(H,H'\equiv1\bmod2R\). The identities \(B_H^*B_H=2F_H I_2\) and \(A v_H=F_H v_{H'}\) give \(A^*A=F_HF_{H'}I_2\). When the norm bits agree, choose a local unit \(u\) with \(u\bar u=F_HF_{H'}\). Then \(u^{-1}A\) is an ambient integral unitary matrix taking the line of \(v_H\) modulo \(Q\) to that of \(v_{H'}\), because its scalar on that line is a unit. It takes the entire graph to the other graph. At odd primes \(Q\) is a unit and both lattices are \(R_\ell^2\); at infinity they have the same ambient space.

**Necessity.** In the graph basis \(v_H,e=(0,Q)^{\mathsf T}\), subtract \((Q\bar H/(2F_H))v_H\) from \(e\). This is an integral change of local basis. The diagonal Gram becomes \((2F_H,Q^2/(2F_H))\). In the form divided by two, every unit value has the exact class of \(F_H\) modulo norms. In fact, writing the value as \(F_H x\bar x+(Q/2)^2F_H^{-1}y\bar y\), the first coordinate \(x\) has to be a unit. The ratio of the value to \(F_H x\bar x\) is in \(1+4\mathcal O_{E_2}\) because \(Q\ge4\). Conversely \(y=0\) realizes the whole indicated unit norm class. The represented units therefore distinguish the two marked genera. This argument also proves that changing the lift of \(H\bmod Q\) leaves the bit unchanged.

For \(H=1+2\zeta_{2n}\), \(F_H=3+\theta\) with \(\theta=\zeta_{2n}+\zeta_{2n}^{-1}\). If \([E:\mathbb Q]=1\), its norm is 3. In higher dyadic degrees, the monic minimal polynomials satisfy \(P_1(X)=X\), \(P_{2a}(X)=P_a(X)^2-2\), by angle doubling and the field degrees. At any odd 2-adic input each \(P_{2a}\) is \(3\bmod4\). Thus \(d_H=3\), giving the second representative in every degree. More generally \(H=h+2\zeta_{2n}\) with odd integer \(h\) has \(F_H=c+h\theta\), \(c=(h^2+5)/2\equiv3\bmod4\), with the same norm bit. In the even-degree case use \(h^{[E:\mathbb Q]}P_{[E:\mathbb Q]}(-c/h)\).

The bit is computable in deterministic polynomial time in \(n,\log Q\) and the written input. Reduce a lift of \(H\) modulo \(Q\), multiply negacyclic coefficient arrays, take the exact half, and compute the determinant of multiplication by \(F_H\) on the real subfield. One can also take the determinant on all of \(K\) and its **positive** integer square root: \(F_H\) is totally positive, and that determinant is \(N_E(F_H)^2\). Ordinary integer matrix, determinant and square-root bit bounds apply. The classification algorithm computes the bit without constructing a local norm preimage.

## Separated global minima within each genus

Choose \(a=2^j\ge16\), \(Q=a^2\), and \(h=a-1\). In genus 1 the slopes \(1,h\) have squared minima \(2,1+h^2\). In genus 3 the slopes \(1+2\zeta_{2n},h+2\zeta_{2n}\) have squared minima \(6,h^2+5\). Thus a single genus can contain examples with a minimum ratio of order \(Q\). These examples have no prime-supply assumption.

For a sparse slope \(G\) here, the word \((1,G)\) has squared cost \(b=1+\|G\|^2<Q\). Every graph word through \(b\) satisfies \(|(y-Gx)_j|\le\sqrt b\,\|(x,y)\|\le b<Q\) for every coefficient, since each residual row has Euclidean length \(\sqrt b\). Divisibility by \(Q\) forces \(y=Gx\). For scalar slopes the minimum now follows directly. For \(G=h+2\zeta_{2n}\), all singular values of multiplication by \(G\) are at least \(h-2\); with \(\|x\|^2\ge2\) the cost is at least \(2(1+(h-2)^2)>h^2+5\). The signed monomials attain \(h^2+5\). For \(G=1+2\zeta_{2n}\), every nonzero \(x\) has cost strictly greater than \(2\|x\|^2\), because \(-1\) is not a primitive \(2n\)-th root. For \(\|x\|^2=2\), the cost is \(12+4\langle x,Jx\rangle\ge8\): when \(n\ge4\) a pair of sites has at most one overlap with its one-step shift, and when \(n=2\) the mixed inner product vanishes identically. The axes cost six.

In genus 1 a useful explicit isometry for every odd scalar \(h\) uses \(u=(h+1)/2\), \(v=(h-1)/2\), \(f=u+vi\). The odd integer \(f\bar f=(h^2+1)/2\) makes \(f\) a dyadic unit. Then \(f^{-1}\left(\begin{smallmatrix}u&v\\-v&u\end{smallmatrix}\right)\) is unitary and sends \((1,h)\) to \((\bar f,\bar f)\).

Uniformly sampled residue vectors on two locally isometric lattices have identical distributions of their entire marked Hermitian Gram matrices modulo every given integer, jointly for every finite number of vectors. Local isometries descend to the corresponding finite quotients; CRT combines them. Consequently all quadratic Gauss sums and Rényi entropies *of these intrinsic Gram distributions* agree within each genus. A marked physical coefficient, or an externally chosen vector that the isometry does not transport, can distinguish them. Ordinary Archimedean Gaussian weights depend on such global lengths and are outside this argument.

## A global finite harmonic observable

The physical unit-coordinate steps do retain the shortest-vector value. Put \(D=2n\), \(M=32Q^2\), \(L=L_H\), and take the discrete torus
\[
 A=\mathbb Z^D/(M L^\#)
\]
with the signed steps \(\pm e_j\). It has a polynomial-bit presentation since \(Q L^\#\subset\mathbb Z^D\) and the graph basis is written. Its size is \(M^D/Q^n\). The graph Laplacian on this Cayley graph has characters indexed by \(x\in L/M\mathbb Z^D\) and eigenvalues \(4\sum_j\sin^2(\pi x_j/M)\). These are the usual finite-torus eigenvalues. [Chinta, Jorgenson and Karlsson, *Complexity and heights of tori*, Section 2](https://www.unige.ch/~karlssob/cjk2.pdf)

Let \(\lambda\) be its first positive eigenvalue. Then the nearest integer to \(M^2\lambda/(4\pi^2)\) is exactly \(\mu(L)\). Moreover each minimizing character, centered coefficientwise modulo \(M\), is a shortest lattice word. To prove it, \((0,Q)\) gives \(\mu\le Q^2\), and \(|\sin u|\le |u|\) puts the scaled gap at most \(\mu\). Center a minimizing character. The elementary bound \(\sin u\ge2u/\pi\) on \([0,\pi/2]\) bounds its squared length \(b\) by \(\pi^2 Q^2/4\). Now \(0\le u^2-\sin^2 u\le u^4/3\) throughout that interval, so
\[
 0\le b-\frac{M^2\lambda}{4\pi^2}
 \le \frac{\pi^2 b^2}{3M^2}<0.021.
\]
The centered representative remains in \(L\) and is nonzero. Integrality gives \(b=\mu\), with ample room for an additive \(1/M^2\) error in the unscaled gap. The precision has polynomial binary length. Enumerating the character group, or obtaining a minimizing label, has a separate computational cost.

In fact even low-order *global* walk moments can coincide on the separated examples. For the ordinary or lazy step walk, a closed word of length \(j\) can differ from a closed word on \(\mathbb Z^D\) only if its displacement is a nonzero element of \(M L^\#\) of Lee weight at most \(j\). The identity \(Q L^\#=\{(-\bar y,\bar x):(x,y)\in L\}\) preserves Lee weight. Each odd-slope graph has no word of Lee weight one because its reduction modulo two has equal tracks. Hence every length \(j<2M/Q\) has the same normalized return trace as the infinite grid, for every such input. This is sharp for slope 1, since \((1,1)\) has Lee weight two. Each finite torus at this \(n,Q\) has the same number of vertices. For the positive semidefinite lazy transition matrix divided by its trace, every integer-order trace power below \(2M/Q\), and thus every integer-order Rényi entropy from 2 up to that cutoff, is identical across slopes. An evaluation that uses exponentially large powers in succinct form or otherwise finds the global spectral gap is not priced by the local classification. The earlier binary-layer result concerns the size of exact coordinate cuts. [Earlier coefficient-trellis analysis](HALVING_AND_BINARY_TRELLIS.md)
