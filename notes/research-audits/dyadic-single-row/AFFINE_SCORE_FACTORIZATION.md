# Factoring an affine centered-square score on a finite label group

Alexander Kolpakov

Let \(C\) be a finite abelian group given by integer matrices, with coordinate readings \(a_i:C\to\mathbb Z/Q\), shifts \(b_i\in\mathbb Z/Q\), and positive rational weights \(w_i\). Write
\[
 x_i(t)=[b_i+a_i(t)]_Q,\qquad F(t)=\sum_{i=1}^D w_i x_i(t)^2.
\]
Use one interval of \(Q\) consecutive centered integers, choosing \(-Q/2\) at an even tie. A physical congruence coset \(b+L\bmod Q\) has this presentation by Smith normal form. Its label group is the image, so each centered physical word has a unique label.

**Given the prime factorization of the exponent of \(C\), the finest additive direct-product decomposition of \(F\) after quotienting its exact period group is computable in deterministic polynomial bit time.** This allows all linear reparametrizations of the label group. At zero shift the same holds for arbitrary \(Q\) without factoring. The block functions have polynomial-time evaluation and compatible lifts. Exact minimization costs
\[
 \operatorname{poly}(\text{input bits})
 \left(1+\sum_j\min\{N_j,(2+m_j)^{O(m_j)}\}\right),
\]
where \(N_j\) is the block order and \(m_j\) counts its nonconstant physical rows after averaging. The acquisition makes no assumption about either parameter.

## Exact conditional second moments

Regard \(a_i\) as an element of the character group \(C^\vee\) by dividing its reading by \(Q\) in \(\mathbb Q/\mathbb Z\). The Fourier support of each summand lies in \(\langle a_i\rangle\), since the summand is constant on the annihilator of that cyclic group. With normalized counting measure, for a subgroup \(U\subset C^\vee\) set
\[
 T(U)=\mathbb E_{t\in C,\ h\in U^\perp}F(t)F(t+h)
     =\sum_{\chi\in U}|\widehat F(\chi)|^2 .
\]
The second equality is character orthogonality, with \(t,h\) independent. To evaluate the first expression expand the \(D^2\) terms. Each term depends on two affine residues, \(b_i+a_i(t)\) and \(b_j+a_j(t+h)\). Their joint law is uniform on an affine subgroup coset of \((\mathbb Z/Q)^2\). Smith and Hermite forms compute its image size and a lift to an affine lattice containing the periods in its direction. Sum the resulting quartic over the centered box by fixed-dimensional weighted lattice-point counting, then divide by the image size. The same calculation works for a fixed number of affine residues, including a coordinate restricted to a specified integer interval. Counts, weights, and normalizations have polynomial bit length. [Weighted floor sums](COUPLED_FLOOR_SUM_AUDIT.md) · [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1](https://arxiv.org/pdf/math/0410111#page=3)

Enumerate the distinct nontrivial subgroups \(U\subseteq\langle a_i\rangle\). There are at most \(D\log_2 Q\) on a \(p\)-primary group. Then \(T(U)-T(pU)>0\) precisely when some supported Fourier character generates \(U\), since all proper subgroups of a cyclic \(p\)-group lie in \(pU\). Keep the maximal positive subgroups \(U_1,\ldots,U_s\). They contain the entire nonconstant support, and each has a supported generator. Hence \(H=\sum_j U_j\) is the exact span of the Fourier support, and \(H^\perp\) is the period group of \(F\). The empty list gives a constant score.

## Computing and using the finest split

Take a generator of each \(U_j\), form the surjection \(\mathbb Z^s\to H\) sending the axes to these generators, and compute the full-rank kernel's column Hermite normal form \(R\). Join indices \(i,j\) if \(i\ne j\) and \(R_{ij}\ne0\). The connected components give the unique finest partition for which the associated subgroup sums \(H_j\) form an internal direct sum. Indeed a cut gives a group direct sum exactly when every kernel relation splits into two kernel relations on its two sides. In that case interleaving the two zero-padded column Hermite forms in the original coordinate order gives the global Hermite form by uniqueness. Conversely a block-supported Hermite form gives the required splitting. Generators, kernels, and lifts are computed by integer linear algebra at the original binary precision.

Fourier inversion now gives additive separability across the dual blocks. Conversely in any group direct-product coordinates in which \(F\) is a sum of block functions, every nonconstant supported character belongs to one individual dual block. The supported generator of each \(U_j\) forces that whole subgroup into that block. Thus every such decomposition of the effective label group coarsens the computed one.

Concretely the restriction \(C\to H^\vee=\bigoplus_j H_j^\vee\) is surjective by finite abelian duality. For a label \(u\in H_j^\vee\) solve the restriction equations in \(C\) with all other blocks zero. If \(t_j(u)\) is any solution, the block function is \(F(t_j(u))-F(0)\). For a tuple of labels, its score equals \(F(0)\) plus the sum of those block functions. The sum of the chosen lifts is a physical witness.

One forbidden label costs one extra best distinct value per block. If the composed witness equals the forbidden label, first add a nonzero period if available. With trivial period, require one block to differ from its forbidden value and take the least total over those choices, including ties. A singleton domain with its sole label excluded is empty. For an affine physical coset the centered origin is a forbidden label only if it is actually attained. For the homogeneous unweighted lattice containing \(Q\mathbb Z^D\), compare the best nonzero residue with the grade \(Q^2\) from the zero class.

At \(Q=2\) the affine four-coordinate word \((u,v,u+v,1+u+v)\) has score \(u+v+1\) for \(u,v\in\{0,1\}\), with residue additions in the word. The offsets cancel the mixed reading, which couples the same two bits in the homogeneous four-coordinate presentation. The affine test detects this cancellation.

## Unshifted scores at arbitrary moduli

For \(b=0\), take the maximal cyclic groups among the written nonzero readings themselves. Every such group \(U\) has a supported generator. In fact only rows generating that same \(U\) contribute at its generators. A row of order \(d=|U|>1\) gives a positive multiple of the centered-square function \(f_d(s)=[s]_d^2\) up to a unit permutation of the cyclic input. The sum of its normalized Fourier coefficients over primitive frequencies is
\[
 \frac{d^2}{\pi^2}\sum_{j\ge1,\ (j,d)=1}\frac{(-1)^j}{j^2}<0 .
\]
The identity follows by sampling the absolutely convergent Fourier series of the shifted periodic Bernoulli polynomial \(B_2(s+1/2)\). The endpoint values give the same squared half-residue at an even modulus. For even \(d\) every summand is negative. For odd \(d\) the unsigned even terms sum to one quarter of the unsigned total. The strictly negative sums of the contributing rows cannot cancel. The Hermite decomposition therefore works directly without listing divisors. Here it represents an ordinary coordinatewise product decomposition of the homogeneous code after removing any invisible labels. The earlier lattice decomposition allows general orthogonal summands. [Full cyclic-score Fourier calculation](CHANGED_RAYS_OF_THE_CYCLIC_SCORE.md#which-multiplicative-isometries-does-the-full-score-have) · [Orthogonal lattice decomposition](../../INDECOMPOSABLE_REDUCTION.md)

## Affine composite moduli

Let \(G=C^\vee\). From the prime factorization of its exponent, integer Chinese-remainder projectors give \(G=\bigoplus_p G_p\). Write \(G_{p'}=\bigoplus_{l\ne p}G_l\), with \(l\) running over the other primes. For every nonzero cyclic subgroup \(U\) on the chains of the \(p\)-components of the written readings, compute
\[
 T(U\oplus G_{p'})-T(pU\oplus G_{p'}).
\]
This is precisely the Fourier mass of all characters whose \(p\)-component generates \(U\), with all other components unrestricted. The maximal positive \(U\)'s span \(H_p\) and the relation-lattice Hermite calculation partitions them into the finest local blocks. The span \(H\) of the actual Fourier support is exactly \(\bigoplus_p H_p\), since applying an integer CRT projector to a supported character keeps its projection in the subgroup that character generates.

For two blocks \(A,B\) at different primes, let \(H_{\setminus A}\) denote the sum of all the local blocks except \(A\), and use the corresponding notation for dropping both. Join \(A\) to \(B\) if
\[
 T(H)-T(H_{\setminus A})-T(H_{\setminus B})+T(H_{\setminus\{A,B\}})>0.
\]
Inclusion–exclusion counts exactly the mass of supported characters with both components nonzero. A supported character uses at most one local block at any one prime. Its nonzero components therefore belong to a single connected component of this graph, proving that the component sums suffice. Conversely every global direct summand is preserved by the integer CRT projectors. A supported projected generator forces its cyclic subgroup into that summand's \(p\)-part, every local block must stay intact by its Hermite test, and every joining edge must be internal. This proves global fineness. The total number of candidate subgroups is at most \(\sum_i\log_2\operatorname{ord}(a_i)\le D\log_2Q\). All calls for the chains and block pairs use the same two-coordinate calculation. If the factorization is absent, verified quantum factoring supplies it in expected polynomial time. [Shor](https://arxiv.org/abs/quant-ph/9508027)

## Pricing a block by its physical rows

For \(K_j=\ker(C\to H_j^\vee)\), average \(F\) over the fiber of a block label \(u\). Additive separability shows this conditional mean differs from the block function by a constant independent of \(u\). For row \(i\), write \(a_i(K_j)=d_i\mathbb Z/Q\), \(s_i=Q/d_i\). If \(z=b_i+a_i(t)\) at one lift \(t\), the centered residues of this row on that fiber are \(s_i\) equally spaced points at distance \(d_i\). Their mean lies in \([-d_i/2,d_i/2)\) and is congruent to \(z+(s_i-1)d_i/2\) modulo \(d_i\). Their variance is \((Q^2-d_i^2)/12\). Thus their mean squared cost is
\[
 \left[z+(s_i-1)d_i/2\right]_{d_i}^{\,2}+(Q^2-d_i^2)/12,
\]
where the bracket now permits a half-integer input. Multiply by \(w_i\) and sum. Both the divisors and the projected affine residue image come from integer matrices. A row whose square is constant on this image can be dropped, as detected from its one-coordinate minimum and maximum or from its variance. Denote the number of remaining rows by \(m_j\).

The remaining joint residues still distinguish all labels of the effective block. Any common kernel element preserves their sum at every input and hence gives a period of the block function, which has trivial period by the definition of \(H_j\). Select one centered representative per residue and double the coordinates to clear half-integral shifts. The resulting feasible set is a box intersected with an explicitly computable affine lattice in \(m_j\) dimensions. Its objective is a positive diagonal quadratic and the attaining block label is recovered by an HNF lift. To forbid one block label, remove its single centered tuple with signed coordinate branches. In an affine lattice basis there are \(m_j\) integer variables. Binary search on cleared integer grades uses the continuous formulation of each interpolated univariate square, whose size is linear in its coordinate bit length. Mixed-integer linear programming then costs \((2+m_j)^{O(m_j)}\operatorname{poly}(\text{input bits})\), independently of the block order. [Interpolation and mixed-integer bound](TOTALLY_UNIMODULAR_FIBERS_AT_THE_FIRST_MINIMUM.md#pricing-the-square-exactly)

For a limit at every low-bit prefix, take the native graph \(y=(1+2X)x\bmod Q\), with dyadic \(Q\) and \(n\ge4\). Fix arbitrary bottom \(j\) bits of every input coordinate. The remaining group is \((\mathbb Z/d)^n\), \(d=Q/2^j\). For \(d\ge4\), the \(n\) coordinate rows and the \(n\) consecutive rows \(e_i\pm2e_{i-1}\) with the negacyclic seam generate distinct maximal cyclic groups of order \(d\). Each individual shifted square has a primitive frequency, since invariance under translation by \(d/2\) would require all its \(d\) distinct physical residues to have centered absolute value \(Q/4\), which at most two residues can do. No other row contributes at these primitive frequencies. If consecutive axes lay in different local blocks, \(e_i\pm2e_{i-1}\) would have nonzero components in both, which its supported generator precludes. Thus every prefix with \(d\ge4\) leaves one effective block of order \(d^n\). The unconditioned input already has a word of grade at most six from one input axis.

## The affine span of all changed departures

There is a separate polynomial-bit calculation for every \(Q\). Work on an injectively labeled affine physical coset, optionally deleting one forbidden label \(t_*\). Choose additive generator moves on \(C\), skipping the deleted label on each translation cycle. Each move then differs from its translation on at most one allowed input. The resulting moves connect the allowed labels. After translating \(t_*\) to zero, a segment \(a,0,b\) between nonzero signed generators can be replaced by \(a,a+b,b\) when \(a+b\ne0\), and the skip edge handles \(b=-a\). A repeated endpoint needs no step. Inverses can be included in the bank.

For these moves \(\sigma\) compute
\[
 V(t)=\sum_\sigma(F(\sigma t)-F(t))^2,\qquad
 M=\sum_{t\ {\rm allowed}} V(t)(1,x(t))(1,x(t))^{\mathsf T}.
\]
Every matrix entry is a sum of products involving at most four physical residues. Use the fixed-dimensional pushforward above, subtract the forbidden input and correct the explicitly changed successor values. Nonnegativity makes \(\ker M\) exactly the set of affine linear equations vanishing on all departures with \(V(t)>0\). Thus one matrix computation recovers their actual joint affine span \(A\). If \(M=0\), any permitted label attains the common score.

Otherwise minimize the diagonal quadratic over the intersection of \(A\), the centered integer box, and the original affine physical lattice. Integer linear equations give an affine HNF parametrization of dimension at most \(\dim A\). A forbidden centered word can be removed by signed coordinate branches. The feasible set contains a minimizer because, when the minimum level is proper, connectivity gives an edge leaving it. Every returned feasible point represents an allowed original label. This gives polynomial bit time for fixed \(\dim A\) with no dependence on the number of changed labels. A high-dimensional span still requires its own integer optimization. [Changed-line stopping test](CHANGED_RAYS_OF_THE_CYCLIC_SCORE.md) · [Fixed-dimensional convex integer optimization](https://arxiv.org/abs/1006.4661)
