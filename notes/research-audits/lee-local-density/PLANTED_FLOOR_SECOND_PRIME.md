# A second prime separates competing tags below the quadratic prime bound

Alexander Kolpakov

Fix rational \(0<\epsilon<1/4\). For an Independent Set instance on \(s\) vertices let \(d\) be the least power of two at least \(C_\epsilon(s+2)^4\). Suppose every sufficiently large source size admits a dyadic \(n\) and a prime \(p\) satisfying
\[
 d^{K_\epsilon}\le n\le(s+2)^{O_\epsilon(1)},\qquad
 p\equiv\pm1\pmod{2n},\qquad p\le n^{2-\epsilon}.
\]
The constants in the lower bounds can be chosen in terms of \(\epsilon\) alone. Under this hypothesis Independent Set reduces in randomized polynomial time to a constant number of nonadaptive exact first-minimum decisions on integral dyadic marked lattices of ring rank two. With a search oracle every acceptance yields a directly verifiable independent set. Hence an unrestricted bounded-error quantum quasipolynomial shortest-vector algorithm would put NP in bounded-error quantum quasipolynomial time under this prime hypothesis.

The earlier single-query reduction assumes the golden-ratio prime bound. Here the first prime protects the zero-tag sector and leaves entropy to encode the graph. A second, much larger prime removes the other competitors. Its bit length is polynomial and its availability follows from unconditional prime-distribution estimates. [Earlier single-query theorem](SINGLE_QUERY_PLANTED_LEVELS.md) · [Odd-moment construction](BLOCK_FLOOR_FIRST_MINIMUM.md) · [Previous split-prime collision estimate](AFFINE_CVP_EMBEDDING_AUDIT.md)

## Counting competitors at the planted syndrome

Use \(R=\mathbb Z[X]/(X^n+1)\) and squared coefficient norm \(q_0\). Take the dyadic period \(Q=O(d^2)\) and block residues \(c_i\) of the earlier construction. These exhaust the classes modulo \(d\), and their nonzero ordered differences are distinct modulo \(Q\). Let \(V=\sum_i X^{c_i}\), let \(D_Q\) read the class-sum parities, and let \(S\) give the first \(k\) consecutive odd evaluations at a primitive \(2n\)-th root in \(\mathbb F_{p^e}\). Here \(e=1\) in the split case and \(e=2\) in the reciprocal case. Set
\[
 c=\epsilon/8,\quad a=\lceil cd\rceil,\quad h=d+a,\quad
 k=\lceil h/(2e)\rceil,\qquad l=ek .
\]
There are \(F_0=(2n/Q)^d\) signed plants using one signed monomial per prescribed block. Denote their number at syndrome \(b\) by \(F(b)\). A uniform plant \(w\) gives \(b=S(w)\) with probability \(F(b)/F_0\), and is conditionally uniform in its fiber.

Impose \(D_Q(x)=V D_Q(y)\) and \(S(x)=bS(y)\) on \((x,y)\in R^2\), with componentwise syndrome products. Through cost \(q_0(x)+a q_0(y)\le h\), the Lee distance excludes every nonzero zero-tag word since \(2l\ge h\). An odd coefficient-sum tag forces odd parity in all \(d\) classes of \(x\) modulo \(d\). It therefore forces \(y\) to be a signed monomial, total cost \(h\), and \(x/y\) to be a plant at syndrome \(b\). [Distance and tag classification](BLOCK_FLOOR_FIRST_MINIMUM.md)

Let \(B(b)\) count the pairs through \(h\) with a nonzero even tag. For \(W=\lceil 2+1/c\rceil\), such tags have \(2\le q_0(y)\le W\) and \(\|y\|_1\le W\). There are at most \((2n+1)^W\) choices of \(y\) and at most \((2n+1)^{d-a}\) choices of \(x\) for each, by encoding a word as a padded sum of signed coefficient units. With \(\tau=c/32\), every such tag vanishes on at most a fraction \(\tau\) of the selected evaluations for sufficiently large parameters. A fixed pair therefore permits at most \(p^{\tau l}\) syndromes. This use of the sparse-tag lemma is at fixed \(W,\tau\). [Sparse-tag lemma](TWO_SIDED_BLOCK_FLOOR.md#sparse-tags-vanish-at-few-of-the-chosen-checks)

Choose \(K_\epsilon\) so that \(\log_n Q<c/8\) eventually. Since \(l=(1+c)d/2+O(1)\),
\[
    F_0^{-1}\sum_b B(b)\le n^{-cd/2},\qquad F_0/p^l\ge n^{2cd}.
\]
Indeed \(\tau l\log_n p/d\le 2\tau+o(1)\), and \(1-(2-\epsilon)(1+c)/2\ge3c\). The identity \(\mathbb E_w[B(b)/F(b)]=F_0^{-1}\sum_{F(b)>0}B(b)\) now applies. Markov's inequality and counting the mass of fibers smaller than \(F_0/(100p^l)\) give, simultaneously with probability \(0.99-o(1)\) or greater,
\[
                  B(b)/F(b)\le n^{-cd/4},\qquad F(b)\ge n^{cd}.       \tag{1}
\]

## A public set of prime scales

Take \(\eta=c/64\). Try \(X_j=n^{\lfloor j\eta d\rfloor}\) for integers \(1\le j\le\lceil2/\eta\rceil\). For every \(b\) in (1), at least one scale satisfies
\[
             F(b)n^{-3\eta d}\le X_j\le F(b)n^{-\eta d}.             \tag{2}
\]
Indeed \(\log_n F(b)\in[cd,2d]\) and adjacent exponents differ by at most \(\eta d+1\). The reduction uses all scales. The choice used in the analysis depends only on \(b\).

At each scale draw a uniform prime \(P\in[X_j,2X_j]\) with \(P\equiv1\bmod 2n\) and a primitive \(2n\)-th root \(\omega'\bmod P\). Set \(b'=w(\omega')\), and add \(x(\omega')=b'y(\omega')\). The progression contains \(\gg X_j/(n\log X_j)\) primes for \(X_j\ge(2n)^C\) with absolute \(C\). Sampling progression elements with exact primality testing takes \(O(\log X_j)\) expected trials. A random nonzero residue raised to \((P-1)/(2n)\) has \(n\)-th power \(-1\) with probability \(1/2\). Capping each sampler at \(\lceil(\log_2 X_j)^2\rceil\) trials leaves \(o(1)\) abort probability and preserves uniformity on success. [Dyadic prime count and sampler](../../ONE_PLACE_ORBIT_PARITY.md) · [Sachpazis, Theorem 1.1](https://arxiv.org/abs/2209.14538)

For every plant \(w\), every nonconstant coefficient of \(w\bar w\) has absolute value at most one. A lag nonzero modulo \(Q\) selects at most one ordered pair of distinct blocks. At a nonzero lag divisible by \(Q\) no pair contributes. The constant coefficient is \(d\). Thus for \(j=q_0(y)\ge2\),
\[
              q_0(wy)\ge dj-(\|y\|_1^2-j)\ge dj-W^2.
\]
Every competing pair has \(z=x-wy\ne0\) for large \(d\). All embeddings satisfy \(|\sigma(z)|\le\|x\|_1+d\|y\|_1\), giving \(\log|N(z)|=O_\epsilon(n\log d)\). Passing the new check requires \(P\mid N(z)\). At most \(O_\epsilon(n\log d/\log X_j)\) primes in the interval can divide that nonzero norm. Thus one pair survives with probability at most \(O_\epsilon(n^2\log d/X_j)\), counting every root at each bad prime. By (1)–(2) a union bound for all \(B(b)\) pairs is \(o(1)\). This holds for each plant of the initial syndrome.

For fixed \(b,P,\omega'\) there are at most \(P\) refined fibers. A conditional uniform plant falls in one smaller than \(F(b)/(100P)\) with probability at most \(1/100\). Hence on the analytically selected scale, with probability at least \(0.98-o(1)\), the refined fiber is protected from every competing tag and has at least \(n^{\eta d/2}\) plants. Protection and cardinality are properties of \(b,P,\omega',b'\). Conditional on those data and this success event the plant remains uniform inside the refined fiber.

## First-minimum decisions and witness recovery

Apply the bit-depth and binary-matrix scoring construction at each scale. It takes a uniform plant in a protected fiber of size at least \(n^{\alpha d}\) for fixed \(\alpha>0\). Here use \(\alpha=\eta/2\) and choose \(C_\epsilon\) accordingly. On such a fiber a fixed maximum independent set is represented with probability bounded below in terms of \(\epsilon\). Its indicator is the difference of two integer matrix readings at the selected depth. Both bit vectors have completions in the fiber.

In detail the invariant quadratic perturbation penalizes a wrong bit context or non-Boolean difference. On a legal Boolean difference with support \(U\), its value equals a known offset plus \(2|E(U)|-|U|\), where \(E(U)\) are the induced edges. A represented YES witness lies below the specified half-integer boundary. On a NO graph every root word stays above it, including when some assignments lack completions. The construction bounds the perturbation in absolute value by a known polynomial times the base Gram on the full real space. A sufficiently small rational multiplier keeps every original grade at least \(h+1\) above the boundary and preserves the root-word comparison exactly. These steps are independent of \(P\). [Scoring, integer smoothing and global score bound](UNIFORM_PLANTED_BLOCK_FLOOR.md#integer-smoothing-with-a-binary-matrix)

At each scale also issue an unscored decision query with tag price \(a-\delta\), \(\delta=1/(4W)\), through \(h-2\delta\). Every nonzero even-tag competitor through \(h\) passes. Conversely a word passing calibration has tag squared norm at most \((h-2\delta)/(a-\delta)<W\) for large \(d\). Restoring the original price gives integral cost less than \(h+1\). A zero tag is excluded by the Lee bound, and an odd tag costs at least \(h-\delta\) after repricing. Thus a NO calibration answer certifies protection for that particular scale. The argument includes the scales outside (2). [Earlier calibration at a larger tag price](EXACT_TAG_CALIBRATION.md)

Accept exactly when one scale has calibration NO and scored decision YES. Every scale rejects a NO graph with exact oracles. On a YES graph the analytical scale succeeds with probability bounded below by a positive constant depending only on \(\epsilon\). A fixed number of independent repetitions makes failure probability less than \(1/6\). All queries can be prepared before receiving any answers. With a shortest-word solver, directly validate the normalized root tag, context and binary matrix difference. If the output has \(|U|-2|E(U)|\ge k_0\), removing endpoints of induced edges gives an independent set of size at least the requested \(k_0\). On the successful scale every minimizing word supplies such a set. This validation suffices for search without the separate calibration call. A bounded-error solver can be amplified within the target budget.

HNF on the displayed congruences gives the lattice in \(R^2\). Transporting the coefficient Gram, rational perturbation and simultaneous signed shift to that basis gives the requested rank-two marked input. Clear positive denominators in the Gram and threshold. Every written length is polynomial in \(n\), including the \(O_\epsilon(d\log n)\) bits of the large prime \(P\). The smaller prime can be found by scanning dyadic degrees and trial integers in the stated progression, with rational exponent slack if needed. A failed sampler rejects its trial. Finitely many small sizes can be decided directly. These bounds charge all tested scales, failed guesses and repetitions. A quasipolynomial upper window on \(n\) instead gives quasipolynomial preprocessing by the same dyadic progression estimate.

The unconditional ingredient is the second-prime separation for the specified arithmetic inputs. The hypothesis still concerns the first prime in every source-size window. The quadratic boundary is visible in this proof: its lower estimate for the number of plants is \(F_0/p^l\), with \(2l\ge d+a\). At \(p\ge n^2\) this estimate cannot certify a large fiber. Exceptional fibers selected by a different construction remain possible. [Prime-supply audit and earlier counting bounds](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)

A second construction extends the odd evaluations at the original prime. A constant set of public depths suffices, and this version keeps the numerical modulus of the final coefficient graph polynomial and equal to its dyadic degree. [Same-prime proof and canonical output](PLANTED_FLOOR_MOMENT_PREFIX.md)
