# Exponentially many dyadic rank-two classes of minimum four

Let \(n\ge8\) be dyadic, \(R=\mathbf Z[X]/(X^n+1)\), and use the standard coefficient metric on \(K^2\), where \(K=\mathbf Q(\zeta_{2n})\). There are at least \(2^{n/2}/n^{O(1)}\) pairwise \(R\)-nonisometric even unimodular rank-two lattices of squared minimum four for sufficiently large \(n\). Each contains the same full orthogonal frame \(2e_i\) of squared length four. In particular testing isometry against a fixed list of quasipolynomially many positive lattices cannot recognize every one of these classes by a match. The result concerns matching the whole input at the same rank. It leaves room for algorithms that measure the input or recognize a construction with a variable parameter.

## The family

For \(f\in R/4R\), use the free lattice
\[
                L(f)=\tfrac12\{(x,y)\in R^2:y\equiv fx\bmod 4R\}.
\]
It has covolume one since its unscaled congruence group has index \(4^n\). If \(f\bar f\equiv-1\bmod4R\) its Gram in the basis \((1,f)/2,(0,2)\) is integral. It is even when \(q_0(f)\equiv7\bmod8\), with \(q_0\) the coefficient squared length of any integral lift. These facts follow by pairing the scalar rotations of the two displayed vectors. [Graph Gram and individual examples](EVEN_RANK_TWO_GRAPH.md)

Put \(T=X^{n/4}\), \(g=1+T-T^2+2T^3\). Its length is seven. Multiplying with \(T^4=-1\) gives \(g\bar g=7-4T+4T^3\), so \(g\bar g\equiv-1\bmod4\). In the binary ring \(A=\mathbf F_2[X]/((X+1)^n)\), let \(V\) consist of the \(a=\bar a\) with coefficient \(a_{n/2}=0\). It has dimension \(n/2\), from the free coefficient \(a_0\) and the \(n/2-1\) reciprocal pairs. Define
\[
                              f=g(1+2a)\pmod4 .
\]
These \(2^{n/2}\) residues are distinct since \(g\) is a unit modulo two. They satisfy \(f\bar f\equiv-1\bmod4\). For any integral lift of \(a\),
\[
 q_0(f)-q_0(g)\equiv4\bigl(\langle g,ga\rangle+q_0(ga)\bigr)
 \equiv4\bigl(a_0+a(1)\bigr)=0\bmod8 .
\]
Here \(g\bar g\equiv1\bmod2\), \(g(1)\equiv1\bmod2\), and \(a(1)=a_0\) in the binary ring, by reciprocal pairing. Every member is even unimodular and contains \(2R^2\).

## Uniformly few graphs have roots

Choose \(a\) uniformly in \(V\). A vector of squared length two would give integral \(x,y\) with \(q_0(x)+q_0(y)=8\) and \(y=fx\bmod4\). There are \(n^{O(1)}\) choices for this pair since at most eight of its \(2n\) coefficients are nonzero, each of magnitude at most two. The slope is a unit, so neither stream can vanish at this budget. If \(x\) is even then \(y\) is also even; both must be twice a signed monomial, which is impossible since the binary slope has weight three.

Otherwise \(x_2=x\bmod2\in A\) is nonzero with support size \(s\le8\). The image of multiplication by \(x_2\) has dimension \(k\ge n/s\). Indeed choose a basis of the span from the cyclic shifts themselves. Their supports must cover all \(n\) sites since the full span contains every shift. The annihilator of \(x_2\) in the binary chain ring is therefore \(((X+1)^k)\). For fixed \(x,y\), the congruence fixes \(a\) modulo this annihilator if it is feasible, because \(g\) is a unit.

The space \(V\) has image of dimension at least \(\lceil k/2\rceil\) modulo this ideal. Its elements \((X+X^{-1})^j\) for \(0\le2j<k\) have distinct \((X+1)\)-valuations \(2j\), using \(X+X^{-1}=(X+1)^2/X\). Their supports avoid the middle coefficient since \(j<n/2\). Hence the probability for this pair is at most \(2^{-\lceil k/2\rceil}\le2^{-n/16}\). The union bound gives a rootless proportion of at least \(1-n^{O(1)}2^{-n/16}\). On every rootless member the frame proves that the squared minimum is four.

## Counting marked isometry classes

Every \(R\)-linear isometry between two of the explicit graphs extends to a \(K\)-linear unitary matrix \(U\) on \(K^2\). Since \(2R^2\subseteq L(f)\subseteq\tfrac12R^2\), its matrix \(4U\) is integral. Unitarity gives squared coefficient length 16 for each of its two columns. There are \(n^{O(1)}\) such column pairs. Fixing a source, each matrix determines its image lattice, and distinct slopes give distinct lattices by projecting the unscaled congruence to the first coordinate \(1\). Dividing the count of rootless slopes by this polynomial class-size bound proves the assertion.

The construction also controls the integral-coordinate part of any fixed energy shell. At cap \(E\), a word with at least one odd numerator has \(s\le4E\), so the same calculation bounds the probability of any such word by \(n^{O(E)}2^{-n/(8E)}\). For fixed \(E\), outside this exceptional set every word through the cap lies in
\[
                   L(f)\cap R^2=\{(u,v)\in R^2:v=gu\bmod2\},
\]
independent of \(a\). Thus even complete bounded shell data in the displayed common chart can agree on exponentially many different marked isometry classes. In native rank two, an ordinary class contains at most \(O(n^2)\) inequivalent marks, so the same \(2^{n/2}/n^{O(1)}\) lower bound holds for ordinary Euclidean isometry classes. [Fixed-rank conjugacy count](VANDERMONDE_SWITCH_LIMITS.md#distinct-marked-classes-can-be-ordinarily-isometric)

## Exact finite checks

The standard-Python replay exhausts the family in degrees 8 and 16, verifies unimodularity and evenness by the two residue tests, and checks the full norm-two decision on every graph. The norm-preserving swap \((x,y)\mapsto(\bar y,-\bar x)\) allows the smaller numerator track to be placed first. All its vectors of squared length at most four, up to sign, are tested against the exact minimum length of the other track in its residue class. All 16 slopes at degree 8 have roots. At degree 16, 128 of 256 slopes have roots and 128 have minimum four. The replay also verifies the exact dyadic-valuation distribution of the half odd slice of each slope. [Run the exact replay](../code/experiments/four_frame_graph_classes.py)
