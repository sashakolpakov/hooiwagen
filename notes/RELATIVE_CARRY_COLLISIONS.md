# Whole-subfield cuts from native carry collisions

In the native lattice a single input-selected scale gives a rational integer carry on every lattice word. Equality at all relative rotations of two scales gives a hyperplane over a conductor subfield. The mean square of these integer vectors supplies an input-computable certificate that a finite union of such hyperplanes contains every native word of a prescribed energy cap. At degree eight the certificate recovers an entire shortest shell missed by the original rotation menu.

## The exact child

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and let \(p\) be an odd prime with a given root \(\omega\) of order \(2n\). Write \(P=\ker(R\to\mathbb F_p,\zeta\mapsto\omega)\), \(q(x)=\sum_i x_i^2\) in the power basis, and let \(J\) be multiplication by \(\zeta=\zeta_{2n}\). Fix \(d\mid n\), put \(m=n/d\) and \(F=\mathbb Q(\zeta^m)\). Let \(c_p\) be the centered representative in \([-(p-1)/2,(p-1)/2]\). For \(s\in\mathbb F_p^*\), define

\[
 a_s=\sum_{i=0}^{n-1} c_p(s\omega^i)\zeta^i,\qquad
 U_s=p^{-1}\big(c_p(s\omega^i)\big)_{0\le i<n},\qquad
 H_s(x)=\big(U_s^\mathsf{T}J^{jm}x\big)_{0\le j<d}.
\]

Every entry of \(H_s(x)\) is integral for \(x\in P\). The signed power-basis shift accounts for the negacyclic wrap. For distinct \(s,t\), equality of the two vectors is equivalent to

\[
 \operatorname{Tr}_{K/F}\big((\overline{a_s}-\overline{a_t})x\big)=0.
\]

Indeed the coefficient dot product equals \(n^{-1}\operatorname{Tr}_{K/\mathbb Q}(\overline a x)\). Vanishing of the \(d\) entries pairs the relative trace with a rational basis of \(F\), and the trace pairing on \(F\) is nondegenerate. Also \(a_s-a_t\ne0\) by its constant coefficient. The kernel has \(F\)-codimension one. Every integral vector in the kernel already belongs to \(P\), since its first rational row reduces to \((s-t)x(\omega)=0\bmod p\). An integer kernel computation therefore gives the full child lattice with its original energy. At \(d=n/2\) this is a single line over the half-field for each pair of distinct scales.

## Computing the mean and certifying a cover

Write \(C=\mathbb E_s U_sU_s^\mathsf{T}\) for uniform \(s\ne0\), and \(N=p-1\). Each shifted scale \(s\omega^{jm}\) is uniform, hence

\[
 \mathbb E_s\|H_s(x)\|^2=d\,x^\mathsf{T}Cx.
\]

The classical Dedekind sum is \(D(v,p)=\sum_{a=1}^{p-1}((a/p))((va/p))\), with sawtooth \(((z))=z-\lfloor z\rfloor-1/2\) off the integers and zero on them. At a nonzero residue, \(c_p(a)/p=((2a/p))-((a/p))\). Thus, for \(v=\omega^{j-i}\bmod p\),

\[
 C_{ij}=\big(2D(v,p)-D(2v,p)-D(v/2,p)\big)/N,
\]

where the arguments in the numerator are taken modulo \(p\). For positive coprime \(a,b\), the reciprocity formula \(D(a,b)+D(b,a)=(a/b+b/a+1/(ab))/12-1/4\), periodicity, and \(D(0,1)=0\) give an exact Euclidean algorithm. The signed symmetry leaves \(O(n)\) distinct entries, each requiring \(O(\log p)\) rational operations of polynomial bit cost. [Dedekind sums and reciprocity, Beck and Robins](https://arxiv.org/abs/math/0112076)

More generally take any finite distribution \(w_s\) of scales, including a chosen prefix. Certify \(v\) such that \(\sum_s w_s\|H_s(x)\|^2\le v\) throughout the cap \(q(x)\le B\). One sufficient certificate uses \(B\) times a rational upper bound on the largest eigenvalue of \(\sum_{s,j} w_s (J^{jm})^\mathsf{T}U_sU_s^\mathsf{T}J^{jm}\), with an exact semidefinite comparison. At uniform scales it suffices to use \(dBC\) in this comparison.

For integer \(K>v\) set

\[
 \beta_d(K,v)=\frac{(K-v)^2}{\sum_{y\in\mathbb Z^d}(K-\|y\|^2)_+^2}.
\]

For a fixed native \(x\) the signature distribution \(p_y=\sum_{s:H_s(x)=y}w_s\) is supported on \(\mathbb Z^d\). Its pairing with \((K-\|y\|^2)_+\) is at least \(K-v\). Cauchy–Schwarz implies \(\sum_y p_y^2\ge\beta_d(K,v)\). Two independent scale draws therefore give an equality at distinct scales with probability at least \(\beta_d(K,v)-\sum_s w_s^2\). For distinct uniform scales sampled without replacement the lower bound is \((N\beta_d(K,v)-1)/(N-1)\) whenever positive.

If \(\beta_d(K,v)>\sum_s w_s^2\), **all** native words through \(B\) lie in the union of the proper subfield kernels for distinct supported scales. A list of the actual scale pairs can be priced in either order and duplicate children can be merged. Exact prices for every child give an exact threshold decision, including emptiness. When using random draws alone, the probability estimate pertains to each fixed word.

Compute the denominator from the coefficients through grade \(K-1\) of \((\sum_{z^2<K}T^{z^2})^d\) by truncated convolution. Its input cost is polynomial in \(d,K\), with coefficient bit lengths \(O(d\log(2K))\). A search for \(\beta_d(K,v)\ge1/Q\) only needs \(K=O(Q^2)\): the points \((j,0,\ldots,0)\) with \(j^2\le K/2\) each contribute at least \(K^2/4\), while the numerator is at most \(K^2\). This charges the numerical dependence on \(K\), including caps specified in binary.

## Producing a deterministic short list from the all-scale covariance

Suppose the all-scale bound exceeds \(\lceil N/L\rceil/N\) for an integer \(1\le L\le N\). Partition \([1,N]\) into \(L\) consecutive intervals of lengths \(\lfloor N/L\rfloor\) or \(\lceil N/L\rceil\). Within an interval preserve its **exact** mean of the \(D=n(n+1)/2\) entries of \(U_sU_s^\mathsf{T}\) by the following reduction.

1. Start with the whole interval. Split each retained nonsingleton interval into two near-equal halves and compute the mean vector of each child. The original slice mean is in their convex hull together with the means of any retained singletons.
2. Find a basic solution of the rational convex feasibility problem at that original mean. Retain the at most \(D+1\) positively weighted intervals. After \(O(\log p)\) rounds these are single scales.
3. Assign to those scales the computed probabilities multiplied by the original slice mass. The slices are disjoint, so each atom has weight at most \(\lceil N/L\rceil/N\). All averaged rotated quadratic forms are preserved because they are linear transforms of the preserved matrix.

For a slice \([l,r]\), one entry of its mean sums \((as-pu)(bs-pv)\) over integer triples \((s,u,v)\) satisfying \(l\le s\le r\) and \(|as-pu|,|bs-pv|\le(p-1)/2\), where \(a,b\) are written representatives of the two powers of \(\omega\). Each \(s\) has unique quotients. Divide the sum by \((r-l+1)p^2\). A short lattice-point generating function for this three-dimensional bounded polytope evaluates its quadratic weight by logarithmic differentiation and the removable specialization at one. This is polynomial in \(\log p\) at fixed dimension and degree. Each mean vector has a common denominator at most \(p^3\) and polynomial-bit numerators. Re-solving at the original slice mean avoids growth from nested convex coefficients. Clearing the denominators per column and applying Cramer's rule yields basic weights with \(O(D(\log p+\log(2D)))\) bits. [Fixed-dimensional lattice-point generating functions, Barvinok and Pommersheim](https://library.slmath.org/books/Book38/files/barvinok.pdf)

The output contains at most \(L(D+1)\) scales, with deterministic construction cost \(L\operatorname{poly}(n,\log p)\). Its identical-scale probability satisfies \(\sum_s w_s^2\le\max_s w_s\le\lceil N/L\rceil/N\). Thus all capped native words are covered by at most \(\binom{L(D+1)}2\) named subfield cuts. When \(\beta\ge1/Q\) and \(\beta>1/N\), one can take \(L=O(Q)\): use all scales if \(N\le4Q\), otherwise take \(L=\lceil 2Q\rceil\). The strict diagonal test still applies to small prefixes chosen directly, through their own covariance.

## Restricted nodes and total cost

In an already known \(F\)-space \(W\), group scales with identical relative-trace functionals on an explicit \(F\)-basis of \(W\). If the group masses are \(w_G\), set \(b_W=\sum_G w_G^2\). Compute the energy comparison on the original physical metric restricted to \(W\). The strict inequality \(\beta_d(K,v)>b_W\) guarantees that every capped native word of \(W\) belongs to a **proper** \(F\)-hyperplane of \(W\) in the supplied menu. Construction and grouping take polynomial work per listed scale. This test discards pairs whose equality holds identically on the current space.

Every passed restricted test decreases \(F\)-rank by one on every child. If branching at successive depths is bounded by \(M_1,\ldots,M_h\), the deterministic work is bounded by the sum over levels of the products of previous branching bounds times their per-node costs, including the exact terminal optimization. Thus a quasipolynomial first-cut list gives a total quasipolynomial result when the sum of the branching logarithms and the logarithms of the node and leaf costs stay polylogarithmic in input size. On the native conductor-half edge the child still requires its own price in the inherited lattice and metric.

There is a concrete limitation to the mean-square certificate. The diagonal of \(C\) is \((p+1)/(12p)\). At the unreduced native root the upper bound \(v=dB\lambda_{\max}(C)\) therefore exceeds \(d\) when \(B\ge12\). Whenever \(v\ge d\), the uniform distribution on \(\{-1,1\}^d\) has second moment \(d\) and collision probability \(2^{-d}\), so the same Cauchy–Schwarz inequality forces \(\beta_d(K,v)\le2^{-d}\) for every \(K\). At \(d=n/2\) and \(p\asymp2^{n/4}\) this falls below the unavoidable all-scale diagonal. This calculation limits the scalar second-moment criterion. The actual field signatures have additional arithmetic structure.

## Degree-eight replay

The input-only prefix test at \((n,p,\omega,d,B)=(8,337,191,4,6)\) tries multiples of eight in increasing order. The first certified prefix is \(1\le s\le64\). At \(K=4\) its exact variance upper bound \(269/128\) gives \(\beta=2187/131072>1/64\). Its 2,016 unordered scale pairs give 647 distinct rank-four children. Exact child searches visit 3,255 enumeration nodes and find a word of energy six at the pair \((1,28)\), with physical coefficients \((-1,0,0,0,-2,1,0,0)\). Coverage certifies all lower energies empty. Independent enumeration verifies the 16 minima. On each minimum the original 16 signed rotation scales have 16 distinct signatures. Each minimum has between 31 and 80 colliding pairs in the new 64-scale prefix.

For comparison, over the full scale set the certified variance bound is \(557/256\). At \(K=4\) the collision lower bound for distinct uniform scales is \(1231711/98795520\). The replay checks every entry of the Dedekind covariance against direct summation, then checks the signed shifts and the child results. [Exact replay](../code/experiments/relative_carry_collisions.py)

A smaller menu on the same input uses a deterministic greedy rule. Generate rotations of the first 32 scales, group scales giving the same rotated quadratic form, and greedily minimize the squared Frobenius norm of the updated sum as detailed in the replay. Fourteen scales give \(v=17/16\) and \(\beta_4(2,v)=75/1024>1/14\). Their 91 pairs give **33 distinct rank-four lattices**. Exact enumeration in these children totals 183 nodes and returns \((-1,0,0,-1,0,0,0,-2)\) at scales \((9,67)\). Node counts exclude construction, kernel computation and basis reduction, which the replay also performs. The independent degree-sixteen test at \((p,\omega,B)=(1153,194,4)\) certifies a degree-eight first cut with a prefix of 896 scales. That test stops at coverage of the first edge.

## A limit for arbitrary input-selected weights

Suppose \(p\asymp 2^{n/4}\), \(B\ge c n\) for a fixed \(c>0\), and use the operator-norm upper bound on the full physical space. The following bound also permits an input-chosen common translation \(U_s-u_0\) for \(u_0\in P^*\), which preserves integral signatures and all pairwise equality tests. Let \(a\) be the mass of the zero translated row, zero if it never occurs. Every nonzero element \(w\) of the coefficient dual satisfies
\[
 q(w)\ge p^{-2/n}.
\]
Indeed \(P^*/\mathbb Z^n\) is generated by the class of \((1,\omega,\ldots,\omega^{n-1})/p\) using any integer lifts. Thus \(pw\) modulo \(p\) vanishes at all but at most one split root, by the geometric sum. Its nonzero integer norm is divisible by \(p^{n-1}\). AM–GM over the embeddings in the normalized trace metric gives the bound. The vectors \(U_s\) for distinct \(s\) are distinct even modulo \(\mathbb Z^n\).

The trace of the weighted rotated matrix is at least \(d(1-a)p^{-2/n}\). Its spectral energy bound \(v\) is therefore at least \((B/n)d(1-a)p^{-2/n}\). Choose a fixed \(0<c'<1/2\) below \((B/n)p^{-2/n}\) throughout the family, and set \(j=\lfloor c'd\rfloor\). At large \(d\), put a model mass \(a\) at zero and spread the remainder uniformly over the \(\binom dj\) binary integer signatures of weight \(j\). Its mean squared norm is at most \(v\) and its collision probability is \(a^2+(1-a)^2/\binom dj\). The actual scale diagonal is at least \(a^2\). Applying the tent inequality to the model proves that for **every** such weighting, integral translation and tent parameter the certified excess is at most \(2^{-\Omega_c(d)}\). The bound concerns the guarantee derivable from this second moment on the full space. It does not bound the true number of colliding scale pairs on a minimum, a restricted node's spectral bound, or an arithmetic witness for a collision.

## Selecting an exposed pair at tiny collision mass

There is a separate deterministic price for a hidden polynomial that singles out good pairs. Let \(z(s)\) contain the ordinary integer \(s\) and the \(n\) positive integers \(p+c_p(s\omega^i)\). Write \(V_k(s)\) for all monomials through degree \(k\) in these features. An input-only set \(A_k\) of at most \(D_k=\binom{n+1+k}{k}\) scales can be computed such that \(V_k(A_k)\) spans the vectors of all scales over the rationals.

Compute the Gram sum of \(V_k\) on any scale interval. Each entry sums products of at most \(2k\) positive integer factors. For each centered site introduce its unique quotient as above. For each occurrence of a factor introduce an independent integer between one and the value of that factor. The lattice point count of this bounded polytope is exactly the monomial sum. It has \(O(k+1)\) variables and inequalities with \(O(\log p)\)-bit coefficients. Its dimension-explicit Barvinok cost is \(2^{\mathrm{poly}(k+1)}(2+\log p)^{\mathrm{poly}(k+1)}\). In equation (1) of the cited analysis the number of normal cones is bounded by the number of constraint bases after an integer-equivalent simple perturbation, and Hadamard bounds \(\log(2+\Delta)=O((k+1)\log((k+2)p))\). The counts have \(O((k+1)\log p)\) bits. [Gribanov, Shumilov and Malyshev, §1.4](https://arxiv.org/pdf/2110.01732)

Take a rational basis of the current span's orthogonal complement. If a basis row has positive square sum on the full interval, follow a positive half by bisection and append its singleton scale. Otherwise the span is complete. At most \(D_k\) augmentations suffice. Actual evaluation entries are at most \((2p)^k\), so the required rational linear algebra has polynomial bit cost in \(D_k,k,\log p\). The total is quasipolynomial at polylogarithmic \(k\).

Fix a native word \(x\). Suppose an unknown rational polynomial of degree at most \(k-1\) in each of \(z(s),z(t)\) vanishes whenever \(H_s(x)\ne H_t(x)\) and is nonzero on some distinct agreeing pair. Multiplying by \(s-t\) kills the diagonal. The resulting bilinear evaluation in \(V_k(s),V_k(t)\) cannot vanish on \(A_k\times A_k\) since these vectors span both factors. Testing the named pairs thus retains \(x\), even if its collision probability is tiny. No witness coefficients or matching signature are supplied. For instance, if there are at most \(b\) distinct positive values of \(\|H_s(x)-H_t(x)\|^2\) and at least one off-diagonal equality, the product over those \(b\) factors in the squared norm gives the witness with \(k=2b+1\). A hit gives an original word. Certifying an empty shell this way requires a separate coverage argument for its possible words.

## Packing relative signatures up to signed rotation

Choose \(r\) scale classes modulo \(\langle\omega^m\rangle\), representatives \(s_i\), and probabilities \(w_1\ge\cdots\ge w_r>0\). Let \(\lambda_j\) be the squared length of a shortest representative of the \(j\)-th nonzero signed negacyclic rotation orbit of \(\mathbb Z^d\), ordered by length with one entry per orbit. Advancing the scale by \(\omega^m\) advances the signature by one signed rotation since \(J^{dm}=-1\). This action is free away from zero. Identifying the coordinates with \(\mathbb Z[Y]/(Y^d+1)\) makes the shift multiplication by \(Y\) or its inverse, according to coordinate order. Since \(d\) is dyadic, this ring is a domain and \(Y\) has order \(2d\). No smaller positive power fixes a nonzero vector.

Suppose the input certifies \(\sum_i w_i\|H_{s_i}(x)\|^2\le v\) throughout the cap and
\[
v<\sum_{i=1}^r w_i\lambda_i.
\]
Then every capped native word satisfies at least one of the following homogeneous equations:
\[
 H_{s_i}(x)=0,\qquad
 H_{s_i}(x)=H_{s_j\omega^{hm}}(x)
 \quad(i<j,\ 0\le h<2d).
\]
Indeed avoiding every equation would occupy \(r\) distinct nonzero orbits. Their weighted total is smallest when the largest weight occupies the shortest available orbit, giving the displayed contradiction. To compute the threshold, divide each positive-grade coefficient of the integer theta series by \(2d\), accumulating counts until \(r\) orbits are reached. Grades through \(r^2\) always suffice by using the different lengths of the vectors \(je_1\), \(1\le j\le r\).

The zero-signature equation has the same proper relative-trace kernel as a pair with one scale equal to zero. Its first row reduces to \(s_i x(\omega)=0\bmod p\), and \(a_{s_i}\ne0\). The other equations use distinct scales by construction. Thus at the native root there are at most \(r+2d\binom r2\) genuine hyperplanes to price. At a restricted node one can apply this count with representatives whose restrictions are nonzero and belong to distinct rotation classes of functionals. These conditions ensure that all the resulting cuts remain proper at that node.

On the degree-eight example the search starts from integer seeds 1 through 32, groups them into 23 lower-field rotation classes, and tests representative pairs in increasing lexicographic order. At the 128th test, scales 9 and 23 with equal weights certify \(v\le181/128\). There is one orbit of squared length one and the next length is two. Hence \(181/128<3/2\) forces coverage. Both zero kernels and all eight relative comparisons were priced. The ten distinct four-dimensional lattices took 76 enumeration nodes in total and returned the energy-six word \((-1,0,0,-1,0,0,0,-2)\) from scales 9 and 67. The direct physical audit independently found all 16 minima. The input cap is \(B=6\). The search chooses scale classes before computing any minimizing word. [Exact replay](../code/experiments/relative_carry_collisions.py)

## Averaging over the original orientations

For native SVP the original rotations preserve the ideal and the energy. Let \(m=n/d\) and choose two scales \(s,t\) in distinct cosets of \(\langle\omega^m\rangle\). Write \(M\) for the Gram matrix of \((H_s,H_t)/\sqrt 2\). The two zero-signature kernels and the \(2d\) kernels comparing \(H_s\) to a signed cyclic shift of \(H_t\) are explicit proper \(F\)-hyperplanes. If a word misses this entire list, both integer signatures are nonzero. Every integer vector of squared norm one is a signed coordinate vector, and those vectors form a single shift orbit. Consequently at least one signature has squared norm two or greater, giving \(x^\mathsf{T}Mx\ge3/2\).

Define \(\overline M=m^{-1}\sum_{j=0}^{m-1}(J^j)^\mathsf{T}MJ^j\). The remaining rotations already act on each signature by signed cyclic shifts. A strict certificate \(B\lambda_{\max}(\overline M)<3/2\) forces some \(J^jx\) into the original list for **each** native \(x\) through \(B\). Hence pricing those \(2d+2\) children suffices for exact SVP through the cap. Each child keeps its original metric. Recovering all physical orientations requires closing the result under the original rotations. This argument applies on a restricted node only for rotations preserving its admissible set and energy, or with separately paid orientation branches. Computing the averaged matrix costs at most \(m\) signed matrix permutations and additions per tested pair.

The input \((n,p,\omega,d,B)=(8,97,8,4,4)\) gives 12 distinct relative-rotation classes from scale seeds through \(4n\). Lexicographic pair search first passes at its sixth pair, \((1,10)\). The original strict matrix test fails and its certified eigenvalue upper bound times \(B\) is \(151/64\). The two-orientation bound is \(23/16<3/2\). All ten rank-four children together take 56 enumeration nodes and return a word of energy four. Independent physical enumeration finds 16 minima. Eight miss every original child in their given orientation, and applying \(J\) recovers all eight. For example, the signatures of \((-1,0,-1,0,0,-1,-1,0)\) are \((1,0,0,1)\) and \((0,0,-1,0)\); applying \(J\) makes the first signature zero. [Exact replay](../code/experiments/relative_carry_collisions.py)

At the same degree-eight input, explicitly pricing nonzero targets reduces the problem to four original affine subfield fibers. Both nonzero fibers attain the original minimum, whereas both zero fibers have a strictly larger minimum. [Affine conductor targets and exact prices](RELATIVE_AFFINE_CHILDREN.md)
