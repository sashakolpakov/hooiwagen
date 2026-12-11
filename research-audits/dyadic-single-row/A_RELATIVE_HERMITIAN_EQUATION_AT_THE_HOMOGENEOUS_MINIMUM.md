# A single relative Hermitian equation at the homogeneous minimum

There is a bounded-error polynomial-time nonadaptive reduction from Exact Cover by 3-Sets to the following constrained shortest-vector decision. The input is an integral unimodular lattice of fixed rank over \(R_N=\mathbb Z[X]/(X^N+1)\), with its Euclidean metric and scalar mark. It includes a written rational \(R_N\)-linear coordinate \(v\), a standard lower field \(K_k\subset K_N=\mathbb Q(\zeta_{2N})\), and a squared cutoff \(G\). Among nonzero lattice words satisfying
\[
       {1\over [K_N:K_k]}\operatorname{Tr}_{K_N/K_k}(v\bar v)
                  ={1\over N}\operatorname{Tr}_{K_N/\mathbb Q}(v\bar v),
                                                                    \tag{1}
\]
does any have squared length at most \(G\)? The right side is regarded as an element of \(K_k\). This is a homogeneous, rotation-invariant quadratic equation over the lower field. In the reduction, a single scalar equality in a prime field, computed from two reciprocal vector evaluations, suffices on the entire tested ball. The global equation or the finite version gives the same decision there.

On the success event, an occupied query attains its homogeneous minimum subject to (1) at exactly the source threshold. Evaluating (1) on a written candidate has polynomial bit cost. Its zero set need not be a lattice, so this gives a hardness result for an additional constraint on SVP. Ordinary homogeneous Euclidean SVP on a fixed-rank marked lattice remains outside this result.

## Counting the even-block words with constant relative value

Let \(N=ek\) with \(e,k\) dyadic and \(k\ge4\). Write \(\eta=X^e\) and \(v=\sum_{a=0}^{e-1}X^a V_a(\eta)\). In the integral cubic coordinates put
\[
 q_0(v)=\sum_{a,j}v_{a,j}^2,\qquad
 H(v)=\sum_a V_a(\eta)\overline{V_a(\eta)} .
\]
The power basis over \(K_k\) gives the left side of (1) as \(H(v)\). Its constant coefficient and its normalized trace are \(q_0(v)\). A word with one signed monomial in each of the \(e\) blocks has \(H(v)=e\), for all its independent choices of positions and signs. These words supplied the full odd-block fiber in the earlier split-prime construction. [The dyadic block condition and signed fibers](../lee-local-density/SPLIT_PRIME_WINDOW.md)

Suppose next that every block of \(v\in R_N\) has an even coefficient sum, \(q_0(v)\le B\le2e\), and \(H(v)=q_0(v)\). The number of these words, including zero, is at most
\[
               (2e+1)(48e^{5/2})^B\,k^{3B/4}.                        \tag{2}
\]
Powers of \(e\) in this expression refer to the integer number of blocks.

Let \(s_a\) be the number of occupied sites in block \(a\), \(s=\sum s_a\), and \(o\) the number of odd \(s_a\). An odd-sized support whose coefficient sum is even contains an even nonzero coefficient. Thus \(q_0(v)\ge s+3o\). Label the \(s\) sites, fix their block labels and nonzero signed coefficients, and pair disjoint sites in each block in increasing label order. There are \(t=(s-o)/2\ge(4s-B)/6\) selected pairs.

For a pair of distinct sites in the same block with offsets \(i,j\bmod k\), its contribution to \(H(v)\) away from the constant coefficient is its nonzero coefficient product times \(\eta^{i-j}+\eta^{j-i}\). This vanishes at \(i-j=k/2\bmod k\). Otherwise it is a signed copy of \(\eta^d+\eta^{-d}\) for \(1\le d<k/2\). These latter elements are linearly independent over \(\mathbb Q\), by their disjoint pairs of power-basis positions. Consequently every selected pair either has the single imaginary lag \(k/2\), or some *other* unordered pair in one block has the same lag up to sign modulo \(k\). For each selected pair choose such a witness. At most \(1+2s^2\) choices suffice.

Each witness gives a linear equation on the \(s\) within-block offsets modulo \(k\), with at most four variables and integer coefficient one-norm at most four. In every consistent system the row genuinely involves both endpoints of the selected pair. If another pair shares one endpoint and that variable cancels, the two other endpoints lie in the same block and the equation identifies their offsets. That is impossible for distinct sites. A shared endpoint with noncancelling coefficients causes no problem. A partner sharing both endpoints would be the same unordered pair and was excluded.

All \(2t\) disjoint selected endpoints therefore occur in the union of the row supports. A rational row basis must collectively contain all these variable indices. Since each row has at most four, the rational rank \(r_0\) is at least \(t/2\). Fix a nonzero square minor of order \(r_0\); Hadamard gives absolute determinant at most \(4^{r_0}\). After fixing the \(s-r_0\) other variables, the number of solutions of the minor system modulo \(k\) is at most that absolute determinant by Smith form. This works also at the composite dyadic modulus \(k\). The total offset count per witness pattern is at most \(4^s k^{s-t/2}\), and
\[
                  s-t/2\le(8s+B)/12\le3B/4 .
\]
There are at most \(e^s(2\sqrt B)^s\) labelled block/coefficient choices and \((1+2s^2)^t\) witness choices, with \(s\le B\) and \(t\le B/2\). Summing over at most \(2e+1\) support sizes gives (2), using \(2\sqrt{2e}\le4\sqrt e\) and \(1+8e^2\le9e^2\). Overcounting orders, coefficient sums and incompatible witnesses is harmless.

For \(k=e^{32}\) and \(B=e+O(e^{3/8})\), (2) is at most \(\exp((27+o(1))e\log e)\), while the odd singletons number \(F=(2k)^e=\exp((32+o(1))e\log e)\). Without (1) the doubleton population at the exact floor already exceeds \(F\) by an exponential factor. [Homogeneous boundary population and linear moment tests](../lee-local-density/BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md#compressing-a-longer-bank-of-split-prime-checks-at-the-true-floor)

## The constrained first-grade reduction

Use the Exact Cover by 3-Sets data \(a,t_0,\Delta,h,s_{\rm in},d_0\) of the cited near-first reduction: every feasible multiplier at the least allowed squared distance \(\Delta\) has exactly \(h\) Boolean ones, and every other one has distance at least \(\Delta+4\). There are \(s_{\rm in}\) source triples, \(Z\le2^{s_{\rm in}}\) covers, and \(d_0\) bounds the numerical input parameters there. Choose \(e\) dyadic above \(\max(e_0,d_0^8)\), \(k=e^{32}\), \(N=ek\), \(K=h+1\), and \(S=2^{\lceil\log_2(e)/4\rceil}\). Embed the source's dyadic field in \(K_N\). Define
\[
           L_0=2S(h+K\Delta),\quad W=L_0+2S+1,\quad G=e+W+L_0 .
\]
The squared metric and first modular equation on the three integral parameters are
\[
 {\cal Q}(u,z,v)=2S q_0(u)+2SK q_0(au-t_0z)+Wq_0(z)+q_0(v),\qquad
 v=(1+\cdots+X^{e-1})z\pmod{(2,X^e+1)} .                              \tag{3}
\]
For odd augmentation of \(z\), all block parities of \(v\) are odd. A nonroot such \(z\) then costs at least \(e+3W>G\). For root \(z\), divide by that root and use \(z=1\). Orthogonal lower packets and the gap \(4K>h\) show that the entire through-\(G\) fiber consists exactly of an actual lower cover multiplier and any signed singleton in each block. It has grade exactly \(G\) and automatically satisfies (1). This argument only uses dyadic extension, and permits the present larger \(k\). [Physical metric, source sizes and all root normalizations](HARDNESS_OF_A_NEAR_FIRST_ODD_GRADE_WITH_A_SUPPLIED_SHORTEST_SHELL.md#the-exact-cover-coordinates) · [Liu–Feng–Pan, Lemma 3.4 and Theorems 3.5–3.6](https://arxiv.org/html/2608.23828v2#S3.SS2)

For even augmentation of \(z\), the block coefficient sums are even. Through \(G=e+O(e^{3/8})\) the choices of \(v\) satisfying (1) obey (2). The \(u,z\) tracks cost at least \(S(q_0(u)+q_0(z))\) before adding the other nonnegative terms in (3), so they together contribute \(\exp(O(e^{3/4}\log N))=\exp(o(e))\) possible pairs. Thus all nonzero even-augmentation triples through \(G\) that satisfy (1) number at most \(\exp((28+o(1))e\log e)\).

For \(0\le i\le s_{\rm in}\) use \(Q_i=8N^8 F\,2^i\), sample uniformly a rational split prime \(p\in[Q_i,2Q_i]\) and a place \(P\mid p\), and take uniform \(b,c\in\mathbb F_p\). Require
\[
                             v(P)+bu(P)+cz(P)=0.                        \tag{4}
\]
The probability that a fixed nonzero triple survives is at most \(N^8/Q_i\) for large \(N\). If \(u(P)\) or \(z(P)\) is nonzero use the uniform coefficient. In the remaining cases use the absolute norm of a nonzero integral coordinate; its logarithm is \(O(N\log N)\) by AM–GM through this cap. There are \(\gg Q_i/(N\log Q_i)\) split primes in the interval by the dyadic progression estimate. Here \(2N=O((\log Q_i)^{34})\), so Siegel–Walfisz also gives this estimate asymptotically. The failure of (4) to exclude every nonzero even-augmentation flat word is \(\exp(-\Omega(e\log e))\). It costs expected polynomial bit time to sample these primes, with a fixed polynomial timeout if desired.

On a positive source there are \(FZ\) original normalized pairs \((u,v)\) at \(z=1\). Two distinct pairs collide under \(v(P)+bu(P)\) with probability at most \(N^8/Q_i\), by the same nonzero-difference norm bound. At \(i=\lceil\log_2 Z\rceil\), each pair is unique in its bucket with probability at least \(7/8\). The independent target \(-c\) therefore hits a singleton with probability at least \(7/(256N^8)\). Use \(O(N^8)\) independent trials per scale and OR the replies; the implied constant can make the missed positive-source probability less than \(1/12\). Bad even survivors remain negligible after the polynomial union. A negative source has no root-tag hits at any scale. These are nonadaptive polynomially many trials of polynomial numerical cap and bit size.

Already (3)–(4) give a fixed-rank marked lattice with the claimed homogeneous constrained decision, allowing arbitrary determinant. To obtain integral unimodular targets use the one-split-place graph compiler for the polynomial multiplications and four-square weights in (3), with its additional dyadic and split rows (3)–(4), through \(G\le C N\). Omit both independent sentinels from the earlier near-first construction. The single graph-pinning prime has \(O(N)\) bits and the other prime has \(O(e\log e+s_{\rm in})=o(N)\) bits. The uniform padding bound and a common graph prime give literal equality of the protected balls of the marked unimodular outputs with the corresponding parameter balls, with exponentially small failure. The supplied rational coordinate \(v\) is simply the projection onto its recorded original cubic track in that construction. It commutes with the mark and takes integral coefficient values on every word through \(G\) on the good event. All tests and timeouts use polynomial work in the original bit size, including negative trials and rare failures. [Original cap graph and one-copy completion](AN_EXACT_GRAPH_AT_ONE_SPLIT_PLACE_ON_THE_ORIGINAL_CAP.md) · [Handling both auxiliary places and a bounded probability budget](HARDNESS_OF_A_NEAR_FIRST_ODD_GRADE_WITH_A_SUPPLIED_SHORTEST_SHELL.md#the-physical-output-and-its-two-possible-odd-minima)

One may also give an explicit homogeneous quartic polynomial for the arbitrary-determinant parameter result. Write \(H(v)=q_0(v)+\sum_{1\le j<k/2}h_j(v)(\eta^j+\eta^{-j})\) with integral quadratic \(h_j\). On the lattice (3)–(4) minimize
\[
               {\cal Q}(u,z,v)^2 + (G^2+1)\sum_{j} h_j(v)^2 .
\]
The sublevel through \(G^2\) is exactly the locus (1) through grade \(G\). The polynomial has positive values away from zero and is a sum of squares. This formulation claims neither convexity of its fourth root nor an ordinary Euclidean lattice reduction.

## Two original-root values and the scope of linear tests

Choose \(p'\equiv1+2k\bmod4k\) with \(p'>(2G)^k\), disjoint from the graph and hash primes. Such a prime can be sampled classically in expected polynomial bit time in an interval whose lower endpoint is a fixed dyadic multiple of \((2G)^k\); the progression modulus is \(O(\log((2G)^k))\). The graph prime has \(\Theta(N)\) bits and the hash prime has \(O(e\log e+s_{\rm in})\) bits, whereas this prime has \(\Theta(k\log e)\) bits. For a cubic integral word through \(G\), \(H(v)\) is totally nonnegative and has conjugate mean \(q_0(v)\). Therefore a nonzero \(H(v)-q_0(v)\) has absolute \(K_k/\mathbb Q\) norm at most \((2G)^k\) by the triangle inequality for the mean followed by AM–GM. Reduction at a single place above \(p'\) is consequently an exact equality test on this entire ball. For the unimodular realization, the coordinate denominators away from the protected ball are also units at \(p'\), by choosing it outside the completion modulus.

Take \(\eta_0\in\mathbb F_{p'}\) of order \(2k\). Every root \(\xi\) of \(T^e-\eta_0\) has order \(2N\), and \(\operatorname{ord}_{2N}(p')=e\) by successive squaring of \(p'\equiv1+2k\bmod4k\). Thus \(\mathbb F_{p'^e}=\mathbb F_{p'}[\xi]\) has basis \(1,\ldots,\xi^{e-1}\), and the two reciprocal evaluations \(v(\xi),v(\xi^{-1})\) are at distinct places. Their single base-field test is
\[
       e^{-1}\operatorname{Tr}_{\mathbb F_{p'^e}/\mathbb F_{p'}}
                        \big(v(\xi)v(\xi^{-1})\big)=q_0(v)\bmod p'.      \tag{5}
\]
The off-diagonal packet powers have zero trace for \(0<|a-b|<e\) by the minimal polynomial \(T^e-\eta_0\). This proves that (5) computes \(H(v)(\eta_0)\) on the left. Both finite-field operations and the integer squared coefficient norm on the right have polynomial bit cost.

At a prescribed nonzero grade \(q_0(v)=j\not\equiv0\bmod p'\), the local equation \(\operatorname{Tr}(A B)=ej\) in two degree-\(e\) coordinates has \((p'^e-1)p'^{e-1}\) solutions. In contrast, a system of \(R_N\)-linear affine equations on this one local track projects to a singleton or the whole field in each of the two reciprocal factors, independently. Projection of extra linear witness variables has the same property. Any such affine set contained in this nonzero level must be a single point, since an unrestricted component could take the value zero. For a fixed cover multiplier \(u\) and normalized tag \(z=1\), either individual evaluation determines all \(V_a(\eta_0)\) or all \(V_a(\eta_0^{-1})\) by the field basis. Each is a signed monomial in a cyclic group of order \(2k\), so its sign and site are uniquely determined. Thus a nontrivial linear fiber at these two places retains at most one such plant. This limits this specific local linearization; an affine condition away from these places or a physical metric favoring a smaller set is a different proposal.

For a small check, let \(e=4,k=8\). There are \(65{,}536\) signed singletons, all with \(H=4\). The even-block words through grade four have raw nonzero counts \(448\) at grade two and \(79{,}808\) at grade four. Imposing (1) leaves \(64\) and \(10{,}816\). Of the \(75{,}264\) doubleton words occupying two of the four blocks, \(10{,}752\) remain. These integers follow by enumerating signed subsets of two or four distinct sites, retaining even occupancy in every block, and summing each lag with its sign in the basis \(\eta^j+\eta^{-j}\). The signed double axes add \(64\) to both grade-four counts. The example tests the finite profile and counting distinction, outside the large parameter range of the reduction.
