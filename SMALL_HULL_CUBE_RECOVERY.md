# Recovering a Construction A presentation when the code has a small hull

Let \(p\) be prime, \(C\subseteq\mathbb F_p^N\) a linear code, and \(J=\{x\in\mathbb Z^N:x\bmod p\in C\}\). The input is a rational Gram matrix \(G\) for an arbitrary integer basis of \(J\), at positive rational squared scale \(c\). No coordinate axes or scalar action are given. Write \(h=\dim(C\cap C^\perp)\) for the Euclidean hull dimension and \(\beta\) for the input bit length.

**Theorem.** For \(p=2,3\), there is a Las Vegas quantum algorithm returning a binary or ternary Construction A presentation, the entire shortest shell, and vectors attaining all successive minima. At fixed \(h\) its expected time is \(N^{O(\log N)}\operatorname{poly}(\beta)\). More generally it is
\[
             p^{h(h+1)/2+O(1)}\,N^{O(\log N)}\operatorname{poly}(\beta)
             \qquad(p=2,3).
\]
In particular \(h=O(\log N)\) preserves this same strict quasipolynomial dependence on \(N\). Polylogarithmic \(h\) gives \(\exp((\log N)^{O(1)})\operatorname{poly}(\beta)\). The scale may be unknown. The returned coordinate presentation is verified and may be different from the one used to create the input. For a uniformly random \(k\)-dimensional code at either prime, the expected number of maximal isotropic subspaces visited in one complete pass is \(O(1)\), uniformly in \(N,k\). This gives expected quasipolynomial time over both the code and the quantum calls for inputs of uniformly bounded written length \(\beta\). [Quantum search ZLIP, Theorem 1.1](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Cases.lean)

The cube-recovery step works at every prime \(p\), with a factor \(p^{O(1)}\) to construct hyperbolic pairs by direct finite-field search. In known cube coordinates the final enumeration costs \((2N+1)^{p^2}\operatorname{poly}(\beta,\log p)\). Thus fixed primes give a polynomial classical final step and polylogarithmic primes give a quasipolynomial one.

Ducas and Gibbons identify the lattice hull with the lift of the code hull. Biasse, Hostetler and Jaindungarwal extend hull attacks to nontrivial hulls. For a uniform \(k\)-dimensional code over \(\mathbb F_p\), their Corollary 4 finds an isometry between two lattices promised isometric to its lift in \(2^{O(N)}\operatorname{poly}(\log p)\) time, with success probability tending to one. Here enumeration in the discriminant group of a single input yields a verified cube presentation and the shortest shell. A supplied dyadic action also permits binary frame recovery at arbitrary hull dimension. [Ducas–Gibbons, Lemma 4](https://eprint.iacr.org/2023/194) · [Biasse–Hostetler–Jaindungarwal, Corollary 4](https://sacworkshop.org/SAC26/preproceedings/SAC2026_1-final42.pdf#page=19) · [Marked binary hull and frame recovery](BINARY_HULL_FRAME_RECOVERY.md)

## The finite search for an ambient cube

First take the correct \(c\), use the metric \(G/c\), and let \(L\) be the written lattice and \(L^\vee\) its dual in this metric. The subgroup
\[
                         M=L+pL^\vee
\]
is the lift of \(C+C^\perp=H^\perp\), where \(H=C\cap C^\perp\). Indeed \(pJ^\vee\) is the lift of \(C^\perp\). Thus \(M\) is integral, has index \(p^h\) in the native cube, and \(pM^\vee\) lifts \(H\subseteq H^\perp\). Its discriminant group \(V=M^\vee/M\) is an \(\mathbb F_p\)-vector space of dimension \(2h\). It has the nondegenerate symmetric bilinear form
\[
                      B(\bar u,\bar v)=p\langle u,v\rangle\bmod p.
\]
All these groups, pairings and lifts can be computed by rational linear algebra, Smith form and Hermite form. The scale \(c\) need not be supplied: if \(s\) is the positive rational content of the original Gram entries, then \(s/c\) is a positive divisor of \(p^2\), since the native lattice is integral and contains \(p e_i\) of squared length \(p^2\). Try \(s,s/p,s/p^2\). Reject a guess failing the integrality, exponent, order or nondegeneracy checks. Dovetail the remaining guesses so an expensive incorrect discriminant does not delay the correct one. If the prime is only known to belong to a fixed small menu, dovetail those primes too.

Integral unimodular intermediate lattices \(M\subseteq A\subseteq M^\vee\) correspond exactly to the \(h\)-dimensional totally isotropic subspaces of \(V\). The native cube is among them. Lift each subspace to \(A\), require \(pA\subseteq L\subseteq A\), and run quantum search ZLIP on the induced integral Gram of \(A\). On any cube this procedure has expected time \(T=N^{O(\log N)}\operatorname{poly}(\beta)\); choose a fixed bound of this form for the polynomial-bit HNF presentations here. Truncate every call after a constant multiple of \(T\), including on noncubes. Accept only an exactly verified unimodular basis change giving the identity Gram. Repeat complete passes with fresh randomness if necessary. A pass on the correct parameters succeeds with probability at least \(1/2\) by Markov's inequality on the actual cube call. Any verified cube and sandwich give a valid presentation, regardless of the guesses that led to them. The code is the image of \(L\) modulo \(pA\) in these coordinates.

All \(N\) independent coordinate multiples \(p e_i\) are in the presented lattice, so every successive minimum occurs by squared length \(cp^2\). Enumerate the integer vectors of squared norm at most \(p^2\) in cube coordinates and filter exact \(L\)-membership. There are at most \((2N+1)^{p^2}\) ordered sums to try because \(\sum_i |x_i|\le\sum_i x_i^2\). Sorting by exact cost and taking ranks gives all successive minima and their attaining independent vectors; the first positive cost gives all shortest ties. This stage is classical and polynomial at either prime. The case \(h=0\) has \(M=A\), recovering the LCD construction directly. [LCD hull recovery](REVERSIBLE_HIDDEN_DECODING.md)

## Enumerating maximal isotropic subspaces without traversing all flags

For odd \(p\), a nondegenerate symmetric \(2h\)-space admitting a maximal isotropic \(h\)-space is split. For an alternating space choose a hyperbolic pair \(e,f\) with \(B(e,f)=1\); in the odd symmetric case choose it with both self-pairings zero. A pair can be found in polynomial time for \(p=3\): diagonalize, find an isotropic vector on at most three nonzero diagonal coordinates (three entries of signs \(\pm1\) always admit one), then adjust a pairing partner \(f_0\) by \(-B(f_0,f_0)e/2\) after normalizing \(B(e,f_0)=1\). For any odd prime, three nonsingular diagonal entries \(a,b,c\) admit an isotropic vector: \(\{ax^2\}\) and \(\{-c-by^2\}\) have \((p+1)/2\) members each and must meet. A nonsplit two-dimensional residual at odd \(p\) has no output. For an alternating space the pair follows from ordinary row operations. Decompose as \(\langle e,f\rangle\perp V'\).

Recursively enumerate each maximal isotropic \(W'\subseteq V'\) once. The unique corresponding space containing \(e\) is \(\langle e\rangle+W'\). For the spaces omitting \(e\), let \(\ell\) run over the linear functionals on \(W'\). Take the hyperplane \(\{u+\ell(u)e:u\in W'\}\) and adjoin \(f+y+te\), where \(y\) is a fixed linear-algebra solution of \(B(y,u)=-\ell(u)\) in \(V'\), unique modulo \(W'\). In the odd symmetric case \(t=-B(y,y)/2\); in the alternating case every \(t\in\mathbb F_p\) works. These spaces are distinct, since the hyperplane fixes \(W',\ell\), and fixing the representative \(y\) makes \(t\) unique. Every maximal space omitting \(e\) occurs, by intersecting it with \(e^\perp\) and projecting to \(V'\). Each recursion level enumerates a single lower-dimensional instance and does polynomial work per lifted output. The resulting counts are \(\prod_{i=1}^h(1+p^{i-1})\) in the split odd symmetric case and \(\prod_{i=1}^h(1+p^i)\) in the alternating case.

For a nonalternating symmetric form over \(\mathbb F_2\), compute its nonzero characteristic vector \(a\) from \(B(a,v)=B(v,v)\). Every maximal isotropic \(W=W^\perp\) contains \(a\). If \(a\notin a^\perp\) there is no output; otherwise the subspaces correspond bijectively to the maximal isotropic spaces in the nondegenerate alternating quotient \(a^\perp/\langle a\rangle\). This includes dimension two. The zero-dimensional space has one output. In all cases the total is at most a constant times \(p^{h(h+1)/2}\) for fixed \(p\). The recursion and the polynomial-time basis changes charge this number rather than the number of all \(h\)-spaces or all isotropic flags.

## Hull tails for uniform binary and ternary codes

Sendrier gives exact counts of linear codes by hull dimension and their fixed-hull asymptotics. We use a uniform finite-length tail bound to control the cost of subspace enumeration. [Sendrier, *On the Dimension of the Hull*](https://doi.org/10.1137/S0895480195294027)

For \(p=2,3\) there is a constant \(K_p\) independent of \(N,k,t\) such that
\[
       \Pr_{C\ \mathrm{uniform\ in}\ {\rm Gr}(k,N)}
             \{\dim(C\cap C^\perp)\ge t\}
               \ \le\ K_p p^{-t(t+1)/2}.
\]
For \(t>\min(k,N-k)\) the event is empty. Otherwise it implies \(U\subseteq C\subseteq U^\perp\) for some totally isotropic \(t\)-space \(U\). For a fixed \(U\) the probability is
\[
                  {N-2t\brack k-t}_p/{N\brack k}_p
                       \le K'_p\,p^{-tN+t^2}.
\]
This uses the Gaussian binomial product and \(\prod_{j\ge1}(1-p^{-j})>0\).

We bound the number of eligible \(U\) by \(O_p(p^{tN-t^2-t(t+1)/2})\). Over \(\mathbb F_3\), a previously chosen isotropic \(i\)-space leaves a nondegenerate quotient \(U_i^\perp/U_i\) of dimension \(d=N-2i\). In a nondegenerate quadratic space over an odd prime field the number of zeros is \(p^{d-1}\) at odd \(d\) and at most \(p^{d-1}(1+(p-1)p^{-d/2})\) at even \(d\). To see this, diagonalize the form and express its zero indicator as \(p^{-1}\sum_{s\bmod p}\exp(2\pi i sQ/p)\). For \(s\ne0\) each diagonal quadratic sum has absolute value \(\sqrt p\), by squaring the sum and substituting the difference and sum of the two arguments. Its sign factor under \(s\) is the quadratic character of \(s\); summing this factor gives zero for odd \(d\). Thus at most \(p^{N-i-1}\) choices of the next basis vector occur, up to factors whose product over the even quotient dimensions is bounded by \(\prod_{j\ge1}(1+(p-1)p^{-j})\). Divide the resulting count by \(|{\rm GL}_t(p)|\ge c_p p^{t^2}\).

In the binary standard dot product, write \(a=(1,\ldots,1)\). A self-orthogonal vector is orthogonal to \(a\). If \(a\notin U\), at step \(i\) the next vector must lie in \(U_i^\perp\cap a^\perp\), of dimension \(N-i-1\). Dividing by the ordered basis count gives the same bound. If \(a\in U\), the dimension \(N\) is even and \(U/\langle a\rangle\) is totally isotropic in the alternating space \(a^\perp/\langle a\rangle\) of dimension \(N-2\). Successively enforcing pairwise orthogonality there gives at most
\[
 O\!\left(2^{(t-1)(N-2)-(t-1)(t-2)/2-(t-1)^2}\right)
\]
choices. Its exponent differs from \(tN-t^2-t(t+1)/2\) by \(2t-N\le0\). The union bound proves the claimed tail in both characteristics.

Taking \(t=\lceil A\log N\rceil\) gives failure at most \(\exp(-\Omega_{p,A}((\log N)^2))\) for every fixed \(A>0\), including any fixed rate. Moreover
\[
   \mathbb E[p^{h(h+1)/2}]
   \le\sum_{t=0}^{\lfloor N/2\rfloor}p^{t(t+1)/2}\Pr(h\ge t)
   =O_p(N).
\]
Together with the output-sensitive subspace enumeration, this controls the average cost of the whole search. Enumerating *all* \(h\)-dimensional subspaces at cost \(p^{h^2}\) would still prove the high-probability quasipolynomial bound, but it would not give this average bound.

## Constant expected number of candidate cubes

For the ternary form the sharper subspace count \(O(3^{h(h-1)/2})\) and the preceding hull tail give a convergent sum of order \(\sum_{t\ge0}3^{-t}\). In the binary nonalternating case the symplectic quotient has dimension \(2h-2\), likewise giving \(O(2^{h(h-1)/2})\) candidates. To charge the remaining binary case, note that \(M^\vee=\frac12\Lambda(H)\), where \(\Lambda(H)\) is the integer lift of \(H\). For \(y\in\Lambda(H)\),
\[
            B(y/2,y/2)= (y\cdot y)/2\bmod2
                       =\operatorname{wt}(y\bmod2)/2\bmod2 .
\]
Thus the discriminant is alternating precisely when \(H\) is doubly even.

On the even-weight space \(a^\perp\), the function \(Q(v)=\operatorname{wt}(v)/2\bmod2\) is a quadratic refinement of the dot product. On an \(s\)-space where its polar form has rank \(r\) there are at most \(2^{s-1}(1+2^{-r/2})\) zeros: squaring \(\sum_v(-1)^{Q(v)}\) and substituting \(v+w=u\) bounds its absolute square by \(2^s|\operatorname{rad}B|\). For a partial doubly-even basis spanning \(U_i\) and avoiding \(a\), the space \(S=U_i^\perp\cap a^\perp\) has dimension \(N-i-1\) and polar rank at least \(N-2i-2\), since \(S^\perp=U_i+\langle a\rangle\). Compared with the previous count, enforcing \(Q=0\) at every step supplies a factor \(O(2^{-t})\): the product of the factors \(1+2^{-(N-2i-2)/2}\) is bounded uniformly when \(i<t\le N/2\). If \(a\in U\), necessarily \(Q(a)=0\); the quadratic form descends to \(a^\perp/\langle a\rangle\). At its \(i\)th step, the perpendicular of the partial \(i\)-space has polar rank \(N-2-2i\). The same argument supplies \(O(2^{-(t-1)})\) compared with the earlier count for this case. Therefore
\[
    \Pr(h=t,\ H\text{ doubly even})\le
             O\!\left(2^{-t(t+1)/2-t}\right).
\]
Multiplying by the alternating-space count \(O(2^{t(t+1)/2})\) now leaves a geometric summand. Thus at both primes the expected number of integral unimodular candidates on the correct parameter branch is bounded independently of \(N,k\). Computing each candidate and testing whether it is a cube still uses the stated bit and quantum time bounds.

## Two hidden presentations of the same lattice

The [working manuscript](working-papers/hidden-code-lattices/shortest-vectors-without-the-coordinates.tex) extends the one-input calculation to search lattice isomorphism. Given two Gram matrices for the lift of the same uniform random \(k\)-dimensional code, it finds an integer matrix \(U\) of determinant \(\pm1\) with \(U^{\mathsf T}G_2U=G_1\) in zero-error expected quantum quasipolynomial time. The result is uniform in \(k\) and in the supplied prime, whose bit length is charged. Both input bases can be arbitrary. The average is over one code and the algorithm's randomness.

Write \(K=\prod_{i=1}^h(1+p^i)\). The hyperbolic-plane enumeration gives random access to each possible ambient lattice. A quantum search finds one verified cube on the first input in \(O(\sqrt K)\) expected cube trials. On the second input search jointly for a cube and an \(h\)-subset of its coordinates. The subset records where an information set for the first hull can be sent. A promised isometry transports the first cube, so every basis of its image admits a successful subset. Duplicating the selected positions on each side makes the extended codes have trivial hull. Their orthogonal projectors give a signed graph isomorphism test. Truncated cube trials and amplitude amplification cost \(O(\sqrt{K\binom Nh})\) expected tests. The hull tail leaves a factor \(p^{-h(h+1)/4}\) to pay for the subsets. The final matrix is checked against both input Grams. [Amplitude amplification](https://arxiv.org/abs/quant-ph/0005055) · [Code equivalence and graph isomorphism](https://arxiv.org/abs/1905.00073) · [Babai](https://arxiv.org/abs/1512.03547)

Biasse, Hostetler and Jaindungarwal's Corollary 4 gives a single-exponential Monte Carlo algorithm for the same search problem. Section 7 asks for a Las Vegas average-time bound. Classically, a deterministic unit-vector test and at most \(\binom Nh\le2^N\) graph comparisons per candidate cost \(K\,2^{O(N)}\) up to polynomial bit factors. Averaging over the code answers their single-exponential question in the classical model. Corollary 42.6(a) of the Galactic manuscript had already treated isometry search for LCD codes in quantum quasipolynomial time. Nonzero hulls and their aggregate search cost are essential to the new comparison. The manuscript gives a quantum Las Vegas bound using the repository's finite-space algorithm and published cube recognition. For exact shortest vectors at large primes, a separate bound on the support of all minimizers is still needed. [Prior theorem and question](https://sacworkshop.org/SAC26/preproceedings/SAC2026_1-final42.pdf#page=19) · [Quantum cube recognition](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf)
