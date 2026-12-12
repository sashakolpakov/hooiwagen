# Global invariants of the norm-six and norm-twenty-two frames

On a proportion tending to one of both Construction A families, the full isometry group normalizing the marked scalar cycle is the same. A different global invariant distinguishes these families. The least squared norm of an integral skew-adjoint endomorphism commuting with the left quaternion action is **9 or 121**, respectively, on the strengthened families below. Its unique minimizing line determines the hidden coordinate frame. Finding this line from a Gram and marking remains unpriced. [Construction and original hypotheses](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md)

## Audit of the original theorem

Let \(n\) denote the dyadic field degree, \(d=n/2\), \(K=\mathbf Q(\zeta_{2n})\), \(R=O_K\), \(F=K^+\), \(p=3\) or \(11\), and \(m=2p\). Ordinary dimension is \(2n\). Write \(q_0\) for the sum of squared power-basis coefficients across all tracks. The binary multiplier \(a=a_0(X^{n/16})\) may be rotated. The odd multiplier has evaluations \(t,-t^{-1}\) at \(r,r^{-1}\) in \(k=\mathbf F_{p^d}\), where \(r\) has order \(2n\). Combine them to get \(f\bmod m\). The lattice is \(L_m=\{(x,y)\in R^2:y=fx\bmod m\}\), with \(q_m=q_0/m\). Its markings are scalar multiplication \(J\) by \(\zeta=\zeta_{2n}\) and \(S(x,y)=(-\bar y,\bar x)\).

The original odd graph has Hamming distance greater than \(m^2\), its multiplier has both parities of support, and \(t^2\notin\langle r\rangle\). Every nonzero word through \(m\) is a signed axis \(m e_j\): the odd residue vanishes by distance, and division by \(p\) leaves coefficient energy at most four in the binary graph of distance eight, forcing even coefficients. These axes span. An ordinary orthogonal decomposition therefore projects onto a partition of the coordinates. Opposite-parity offsets connect the systematic odd graph across every site, so this partition is trivial. A marked linear automorphism acts by two signed monomial shifts, possibly exchanging tracks; invertibility of \(f\) forces equal shifts in the track-preserving case, and exchange requires \(t^2\in\langle r\rangle\).

For the local comparison identify \(x+yS\) with a quaternion in \(D=K+KS\), where \(Sz=\bar zS,\ S^2=-1\). At two the binary graph agrees and \(11/3\equiv1\bmod8\) is a dyadic square. At every odd place \(v\) of \(F\) the left order is \(M_2(O_{F,v})\), by the étale quadratic algebra and a unit of norm \(-1\). Its full left lattices are \(M_2(O_{F,v})c\) by the matrix units. The determinant coefficient \(\det(c)/m\) is a unit by unimodularity, the perfect polar determinant pairing at odd places and unramified local trace. A right matrix of the prescribed unit determinant between the row models matches the two forms and both markings. At infinity one may rescale. Even the rational ambient spaces have a global marked isometry: right multiplication by \((5+2i+2S)/3\) has reduced norm \(11/3\), where \(i=\zeta^{n/2}\).

For a reflecting line of a full scalar-stable neighbor, either its primitive generator or its coroot has \(q_m\le2\), hence \(q_0\le2m\). A nonintegral numerator then has cyclic denominator index at least \(2^{n/(8m)}\). An integral numerator with nonzero odd syndrome has cyclic syndrome index at least \(p^d\). Zero odd syndrome and distance force divisibility by \(p\). For \(p=11\) the energy forces zero. For \(p=3\) a nonzero possibility reduces after division to a signed axis, giving binary syndrome index \(2^n\). The two intersection indices bound the cyclic indices of the reflector and its coroot, respectively, by unimodularity and lattice duality. This proves the bounds \(2^{n/48}\) and \(2^{n/176}\) for scalar-stable neighbors. [Denominator bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

## The full normalizer of the scalar cycle

Let \(G_J=\{U\in\mathrm{Aut}_{\mathbf Z}(L_m,q_m):U\langle J\rangle U^{-1}=\langle J\rangle\}\). Every \(U\) permutes the signed shortest axes. If \(UJU^{-1}=J^b\), it applies \(\zeta\mapsto\zeta^b\) to both tracks, then signed monomial shifts, optionally exchanging tracks. This follows by applying \(UJ=J^bU\) to one axis in each cycle.

Since \(p\) has order \(d\) modulo \(2n\) and \(-1\notin\langle p\rangle\), write \(b=\pm p^j,\ 0\le j<d\). At \(r\) the reindexed multiplier equals \(t^{p^j}\) or \(-t^{-p^j}\), respectively. Therefore preservation of the odd graph, allowing a swap, requires \(t^{p^j-1}\in\langle r\rangle\) or \(t^{p^j+1}\in\langle r\rangle\). For \(1\le j<d\), put \(g=\gcd(j,d)\le d/2\). The two power maps have kernel sizes \(p^g-1\) and \(p^g+1\) in \(k^*\), by the gcd formulas since \(j/g\) is odd and \(d/g\) is even. At most \(4n(p^{d/2}+1)\) slopes are excluded for each \(j\). At \(j=0\) the existing square condition excludes the exceptional swap or nonswap. Every automorphism inducing \(b=1\) is scalar, and every one inducing \(b=-1\) differs from \(S\) by a scalar. Consequently,
\[
                         G_J=\langle J,S\rangle,\qquad |G_J|=4n
\]
after deleting \(O(n^2p^{n/4})\) further choices from \(p^{n/2}-1\) parameters. The group and its rational representation agree for both moduli. This leaves open ordinary isometries outside the normalizer.

## A global invariant of the integral right order

In the written Gram put
\[
 {\cal A}=\{T\in\mathrm{End}_{\mathbf Z}L:TJ=JT,\ TS=ST\},\quad
 {\cal A}^-=\{T\in{\cal A}:T^\dagger=-T\},\quad
 Q(T)=\mathrm{Tr}_{\mathbf Q}(T^\dagger T)/(2n).
\]
Its additive lattice and Gram are computable by integer linear algebra. If only \(G,J\) are supplied, the marked isometry algorithm obtains \(S\) in quantum quasipolynomial time on these models. The right commutant is independent of its choice since two conjugation-semilinear isometries differ by a scalar marked automorphism. In the native chart these operators are right multiplications by \(c=u+vS\), with \(u,v\in K\). The adjoint is reduced conjugation and \(Q=q_0(c)\), by the reduced norm formula. Thus \({\cal A}^-\) has ordinary rank \(3n/2\). [Obtaining the anti-linear isometry](../../FRACTIONAL_ROOT_CUTOFF_SIX.md#completing-one-direction)

In the displayed right copy of \(K\) the exact order is \({\cal A}\cap K=O_F[pi]\). Indeed the first projection of \(L_m\) is \(R\), and right multiplication by \(z\in K\) acts by \((xz,y\bar z)\); it preserves \(L_m\) precisely when \(z\in R\) and \(z-\bar z\in 2pR\), since \(f\) is a unit. Then \(b=(z-\bar z)/(2pi)\) belongs to \(R\cap F=O_F\), and \(z-pib\in O_F\); the converse follows by substitution. Thus each model has an optimal embedding of this particular order. The displayed copy of \(K\) on the right is hidden. Its generator cannot be obtained merely by using \(J\), which lies in the left action. The units of \({\cal A}\) are precisely \(O_F^\times\): for a unit \(T\), \(T^\dagger T\) is a totally positive central unit, and in this dyadic real field it is the square of a real unit. After dividing \(T\) by such a square root the result is a scalar marked isometry commuting with \(S\), hence \(1\) or \(-1\). [Positive-unit theorem used in the frame construction](../../FRACTIONAL_ROOT_CUTOFF_SIX.md#completing-one-direction)

**Pure right-order minimum.** Strengthen the odd graph distance to **greater than \(m^2p^2\)**. Remove also the odd slopes counted in the next paragraph. These are additional restrictions. For \(Q(c)\le p^2\), the axis \(m\cdot1\in L_m\) implies \(mc\in L_m\). Its coefficient energy is at most \(m^2p^2\), so its odd residue is zero by distance. Hence \(c\in\tfrac12(R+RS)\). There are at most \((4n+1)^{4p^2}\) possible such \(c\): the integral coefficient vector of \(2c\) has squared norm and hence coordinate one-norm at most \(4p^2\). Encode it by that many signed coordinate letters and zero padding.

Over the odd prime, identify the quaternion order modulo \(p\) with \(M_2(k)\) by
\[
 u+vS\ \longmapsto\
 \begin{pmatrix}u(r)&-v(r)\\v(r^{-1})&u(r^{-1})\end{pmatrix}.
\]
The image of \(L_m\) consists of all matrices with both rows in \(k(1,-t)\) by CRT. Each candidate integral right endomorphism must preserve this row line. A nonscalar matrix over \(k\) has at most two invariant lines. Remove those at most two slopes for each nonscalar reduction of the half-integral candidates. Thus for the remaining \(t\) all integral right endomorphisms of \(Q\le p^2\) reduce to scalar matrices. If \(c\) is pure, its reduced trace is zero, so that scalar is zero in odd characteristic. Write \(c=pw/2\) with \(w\in R+RS\).

Since \(mc=p^2 w\in L_m\), the binary residue of \(w\) belongs to the binary graph. Its coefficient energy is at most four, so distance eight makes \(w\) even. Therefore \(c=pz\) with \(z\) integral of coefficient energy at most one. In the first coordinate the only nonzero pure possibilities are \(z=\pm i\). In the second they are \(z=\pm\zeta^j S\). Right \(pi\) acts by \(pi,-pi\), preserving the binary graph because the signs coincide there, and giving zero at \(p\). Right \(puS,\ u=\pm\zeta^j\), sends \((x,y)\) to \(p(-y\bar u,xu)\). Preservation of the binary graph would require \(u=a^2\bar u\bmod2\). The squared degree-16 seed has support \(0,4,6,8,12\): sites 1 and 9 cancel on squaring. Substitution into higher degree preserves these five sites, and an output rotation only shifts them. Thus \(a^2\) cannot equal the monomial \(u/\bar u\). This proves
\[
 \min_{0\ne T\in{\cal A}^-}Q(T)=p^2,\qquad
 \{T\in{\cal A}^-:Q(T)=p^2\}=\{\pm R_{pi}\},
\]
where \(R_{pi}\) denotes right multiplication. In particular the right order has a pure integral element satisfying \(T^2=-9\) throughout the original modulus-six family, but none on this strengthened modulus-twenty-two subfamily. For the latter assertion such an element would have \(Q=9\).

Given a minimizing matrix, \(m=2\sqrt{Q(T)}\). Its two \(K\)-eigenspaces for the eigenvalues \(pi,-pi\) are the native track lines. In native coordinates their intersections with \(L_m\) are \(mR\) and their restricted metrics are \(m q_0\) in the generator coordinates. From the lines, integral kernels and the polynomial-time prescribed-generator algorithm in the unary ideal charts recover the axes. The additive presentation of \({\cal A}^-\) does not supply its minimizing matrix. Finding it, or testing the indicated order embedding globally in quasipolynomial time, remains open here. The half-integral enumeration in the proof counts excluded slopes in native coordinates; it is unavailable to a hidden-input algorithm.

## Size of the strengthened subfamilies

An upper bound on the number of discarded slopes from the full pool of \(p^{n/2}-1\), with \(W=m^2p^2\), is
\[
 (1+2n(p-1))^{W}+2(4n+1)^{4p^2}+(4n^2+2)(p^{n/4}+1)+4n .
\]
The first term encodes an odd word of weight at most \(W\) by site, nonzero symbol and padding. Each nonzero word excludes at most one slope because a nonzero component of its first track determines \(t\) or \(-t^{-1}\); a zero first track excludes none. The other terms cover nonscalar half-integral operators, extra semilinear symmetries, single-parity support, and exceptional track exchange. The excluded fraction tends to zero for fixed \(p\).

Exact integer comparisons put this coarse full-pool bound below the pool at \(n=8192\) for \(p=3\) (4,861 versus 6,493 bits), and at \(n=1,048,576\) for \(p=11\) (1,424,390 versus 1,813,739 bits). These are sufficient degrees for this particular estimate. They represent no tested high-degree slopes, hidden Grams or recovered frames. For fixed \(p\) the strengthened conditions can be checked on a supplied slope in polynomial time with an impractically large exponent. Uniform slopes pass with probability tending to one. [Finite checks on the original construction](../../../code/experiments/six_twenty_two_frames.py)

## A priced uniform selector for the local line at three

The following rule is fixed for this audit. Its coverage is proved analytically; no high-dimensional selector run is claimed.

Fix the reference binary graph \(A=\{(x,y)\in R^2:y=ax\bmod2\}\) with metric \(q_A=q_0/2\), using the known seed. The prime three is tested on every input. No planted choice between moduli is given. Write \(Q_3=3^{n/2}\) and \(B=\min(Q_3+1,n^{\lceil\log_2 n\rceil})\). The two CRT idempotents of \(R/3\) split \(L/3L\) into two planes over \(\mathbf F_{Q_3}\); \(S\) interchanges them. Sample \(B\) distinct lines uniformly without replacement in the first plane and test **all** of them. For each line \(W\), take the inverse image \(M\) of \(W\oplus SW\) in \(L\) by HNF. Its index in \(L\) is \(3^n\). Such projective-line parametrizations are classical. Algorithms for quaternion ideal classes with fixed base field have no here-established quasipolynomial runtime for growing \(F\). [Kirschmer–Voight, Lemma 7.2, Algorithm 6.3 and Proposition 6.9](https://arxiv.org/abs/0808.3833)

Compare \((M,q_m)\) with \((A,3q_A)\) by the fixed-rank marked isometry algorithm, verifying any candidate integral isometry and the intertwining equations. If the canonical \(S\) is supplied in the chosen two models, use these markings. For an \(S\) recovered from \(G,J\), allow the \(2n\) scalar phases on the reference \(S_A\). This also accommodates the optional binary output rotation: the map \(\mathrm{diag}(1,\zeta^k)\) conjugates \(S_A\) to \(\zeta^k S_A\). The spaces \(W\oplus SW\) do not change under a scalar rephasing. The phase trials and coset enumeration have polynomial multiplicity. Each line construction costs polynomial-bit arithmetic, and each marked test costs \(\exp(O(\log^2 n))\operatorname{poly}(\text{input bits})\) at fixed error. [Marked isometry and fixed-rank group size](../../REFLECTIVE_VECTORS.md#the-algorithm)

In the positive native model \(3A\subset L_6\) has index \(3^n\), contains \(3L_6\), and is stable under \(S\). The two CRT pieces have equal dimension, so it occurs for one line. Its metric via multiplication by three is \(3q_A\). Conversely an isometric image of \((A,3q_A)\) sends every axis \(2e_j\) to a norm-six axis \(\pm6e_k\) in \(L_6\). The map is therefore \(3P\) for a signed permutation \(P\). The binary condition on \(3PA\subset L_6\) implies \(PA\subset A\), with equality by covolume. For a rotated seed the same argument uses the corresponding native binary graph on the right. Thus there is a unique viable line. The negative model has minimum 22 and no viable line.

On \(L_6\) the probability of including that line is exactly \(B/(Q_3+1)\). The expected number of nonviable lines tested is \(B-B/(Q_3+1)\); on \(L_{22}\) it is \(B\). With per-viable-line miss probability at most \(\delta\), certified acceptance on \(L_6\) lies between \((1-\delta)B/(Q_3+1)\) and \(B/(Q_3+1)\), and is zero on \(L_{22}\). For \(n=4096\), \(B=2^{144}\) and \(Q_3>2^{3246}\), giving coverage below \(2^{-3102}\). These are exact costs and probabilities for the specified uniform line selection, with no high-dimensional performance measurement or bound on a globally informed choice.

A coherent version of the same test does not supply a separating hidden-subgroup oracle. On \(\mathrm{SL}_2(k)\), the successful elements form one coset of the stabilizer of a line; all other cosets receive the same negative answer. Ordinary rejection or amplitude amplification must still account for the small successful fraction. No lower bound for algorithms exploiting further information in the Gram or the integral quaternion order follows from this observation.

## Which existing quaternion computations apply

The order \(O_F[3i]\) embeds optimally in every modulus-six right order by the displayed intersection calculation. It does not embed at all in the strengthened modulus-twenty-two orders: its generator would be a pure integral element with \(Q=9\). This is an individual-order representation problem. The two orders nevertheless have the same quaternion-order spinor genus. Local marked similarities are right multipliers of reduced norm \(11/3\), as is the rational multiplier above; their quotient is a norm-one finite adele. This is precisely a rational conjugation followed by a spinor-genus conjugation. A symbol testing existence in **some** order of that spinor genus consequently agrees on both inputs. It cannot replace the individual-order test. [Xue–Yu, Definition 1.2 and equation (1.9)](https://jvoight.github.io/articles/xue-yu-JV-051424.pdf#page=4)

The fixed-base-field hypothesis in definite-quaternion principalization is material here: \([F:\mathbf Q]=n/2\) grows. Neither that algorithm nor the spinor-genus predicate supplies the missing quasipolynomial acquisition of the minimizing right endomorphism. The full-unit-group observation above uses the maximal unit-signature rank of real dyadic cyclotomic fields. [Kirschmer–Voight, Proposition 6.9](https://arxiv.org/pdf/0808.3833#page=24) · [Dummit–Dummit–Kisilevsky, Proposition 2](https://arxiv.org/pdf/1809.02185#page=6)

## What the existing executable certifies

For the **original**, weaker distance requirement, the first dyadic degrees where the stated counting bounds certify existence are:

| Parameter pool | Minimum-six models | Minimum-twenty-two models |
| --- | ---: | ---: |
| Full nonzero field pool | 512 | 4096 |
| Restricted deterministic pool \(t=c+r\) | 1024 | 8192 |

At the first common full-pool degree \(4096\), ordinary dimension is \(8192\). Two dense 64-bit matrices for the Gram and marking occupy 1 GiB before reduction workspace; triangular Gram storage reduces this pair to about 768 MiB. The actual integer entries may require more than 64 bits after a basis change.

The existing replay checks all 65,535 nonzero words of the binary seed, small field-component examples at degree four, and counting margins. It supplies no full-degree odd slope with a distance certificate and no labelled hidden Gram pair with these minima. The planted axes give an upper bound; the ensemble count alone is not a certificate for a specified sampled slope. The stronger right-order theorem above requires larger sufficient degrees still. Independent exact integer comparisons verified the original full-pool margins, the two strengthened margins stated above, and the \(2^{-3102}\) coverage bound. These arithmetic checks are separate from a decoding experiment. [Existing replay](../../../code/experiments/six_twenty_two_frames.py)
