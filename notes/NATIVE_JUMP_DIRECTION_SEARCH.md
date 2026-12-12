# Finding an unknown direction for a native shell count

Let $c_s$ count the words of specified energy $e$ with syndrome $s\in\mathbb F_p$. Digit restrictions may be imposed. Let $A=\sum_s c_s$. Suppose an integer $C<p/4$ bounds every $c_s$. For the native prime interval there is such a bound at every step of an increasing energy search through the minimum, including every subsequent restriction to a subset of a minimizing shell: a single residue fiber has size at most $2^{(.247+o(1))n}$, and $p\ge2^{n/4}$. The packing argument uses minimum separation and is unchanged for $e<\mu$. [Fiber bound](NATIVE_TARGET_SELECTION.md)

An additive step $t\ne0$ acts on labels by $s\mapsto s+t$. A scale $u\ne0$ acts by $s\mapsto us$. Write $g_*c$ for the resulting permutation of the histogram. A jump is a label at which $c-g_*c$ is nonzero. The value at zero is the count we need.

**Unknown-direction theorem.** Give the algorithm a jump budget $K$. It recovers $c_0$, with error probability at most $\delta$, under either of the following conditions:

- Some nonzero additive step has at most $K$ jumps.
- Some scale of order $L>\max(C,2K)$ has at most $K$ jumps.

For multiplicative jumps one can count changes **per signed-root orbit** when the shell is invariant under those rotations. More generally let $H$ be a known multiplicative symmetry of size $h$ and use the keys $s^h$ for nonzero $s$. It is sufficient to have at most $K$ changed keys, scale order $L>2K$ on the key group, and $hL>C$. The physical count at zero remains unchanged. With $h=1$ the theorem also applies to ordinary prefixes.

The cost is polynomial in $n,e,h,K,\log p,\log(1/\delta)$, using quantum integer factorization and discrete logarithms for the multiplicative result. The additive result needs only randomized classical arithmetic. No direction, jump positions or values are supplied. The algorithm can return inconclusive when its budget is exhausted. It verifies each representation before using it to price the target. Small $p=O(hK+1)$ can be handled directly. Assume below that $p>6hK+2$.

## What measurements does the input provide?

Compute the moments $S_j=\sum_s c_s s^j\bmod p$ through degree $6K$, with $S_0=A\bmod p$. Inserting a coordinate digit $b$ replaces a previous syndrome $s$ by $s+b\omega^i$, so the binomial theorem updates all moments in an energy-indexed dynamic program. It does not use a table of residues. The same transfer at $1$ computes $A$, and at $\xi^a$, for $\xi$ a primitive complex $p$th root, it evaluates $F(\xi^a)=\sum_s c_s\xi^{as}$ to prescribed absolute accuracy. For orbit keys the positive moments of the per-key counts are $S_{hj}/h$. Their zeroth moment for a multiplicative **difference** is always zero.

An integer histogram discrepancy with augmentation zero is identically zero if it vanishes at a primitive $p$th root: the only possible multiple of $\Phi_p$ of degree below $p$ and augmentation zero is zero. For a nonzero discrepancy, its primitive value is an algebraic integer of absolute norm at least one. If $H_0\ge2$ bounds all conjugate magnitudes, at least half exceed $1/(2H_0)$ in magnitude. Random primitive embeddings and rigorous absolute precision $1/(8H_0)$ give a global bounded-error identity test. For the tests below one can take $H_0$ from $A$, the explicitly listed weights, and the number of group actions in the discrepancy. Its bit length is polynomial. For orbit keys a sparse term expands into $h$ ordinary residues; finite-field root finding recovers them. [Precision and trace tests](NATIVE_TENSOR_CONTRACTION.md#can-the-input-certify-just-the-trace)

## How can an unknown step be learned?

Introduce a formal step parameter $Y$. In the additive case use $\tau_Y(s)=s+Y$ and in the multiplicative case use $\tau_Y(s)=Ys$. The first $6K+1$ moments $M_j(Y)$ of $c-(\tau_Y)_*c$ are known polynomials of degree at most $j$:
$$
   M_j^{\rm add}(Y)=S_j-\sum_{b=0}^j\binom jb Y^{j-b} S_b,\qquad
   M_j^{\rm mult}(Y)=(1-Y^j)S_j.
$$
In the multiplicative formula at $j=0$ simply use zero. Over $\mathbb F_p(Y)$ test the full rectangular linear system
$$
   \sum_{i=0}^{K-1} q_i M_{j+i}(Y)=-M_{j+K}(Y),
   \qquad 0\le j\le 5K.
$$
A true difference with at most $K$ support points obeys a monic recurrence of degree $K$ at its step: take the product of $X-s$ over its support, multiplied by a monic factor to reach degree $K$.

**If the generic system is inconsistent**, let $r$ be the rank of its coefficient matrix. Extract one nonzero $(r+1)$-minor from the augmented matrix over the polynomial ring. It has degree $O(K^2)$. At every good specialization the coefficient rank is at most $r$ and the system is consistent, so this minor vanishes even if some generic pivots disappear. Factor it over $\mathbb F_p$ and test its field roots. Restrict to nonzero additive steps, or to scales in the specified group satisfying the order test.

For a candidate step, recover a proposed sparse signed difference from its moments by ordinary Prony reconstruction. Explicitly, for each proposed support size $d\le K$ solve for its degree-$d$ monic annihilator using the first $2d$ moments, factor it into distinct field roots and solve the Vandermonde system for the weights. At the true support size the Hankel matrix is a Vandermonde matrix times a nonsingular weight diagonal times its transpose, including for additive support at zero. Lift weights to centered integers, replay the remaining moments, check zero augmentation and apply the global identity test. The count bound ensures that no actual jump disappears modulo $p$ and every true signed weight has the indicated lift.

**If the generic system is consistent**, there may be no informative candidate minor. The following argument resolves this branch under the same existence condition. Over an algebraic closure of $\mathbb F_p(Y)$, let $Q(X)=X^K+\sum_{i<K}q_iX^i$ be one generic recurrence. The moments $M_0,\ldots,M_{K-1}$ define a linear functional on the quotient by $Q$. The recurrence extends it to agree with $M_j$ through $6K$. By factoring $Q$ in the proof and taking Taylor coefficients at its roots, write this functional as a sum $U$ of point evaluations and Hasse derivatives, of total multiplicity at most $K$. The algorithm never has to factor $Q$ over this function field.

Let $g$ be any actual good step of the relevant kind, and put $D=c-g_*c$. It has at most $K$ ordinary atoms over $\mathbb F_p$. The two actions $g$ and $\tau_Y$ commute. Therefore $(1-g_*)U$ and $(1-(\tau_Y)_*)D$ have the same moments through degree $6K$, since translation and scaling preserve polynomial degree. Their difference has total multiplicity at most $4K$. Polynomial interpolation to prescribed Taylor coefficients at distinct roots (the Chinese remainder theorem) proves equality as functionals.

The right side has only ordinary point values. Every positive-order derivative component on the left must be invariant under $g_*$. Translation by nonzero $t$ has orbits of length $p$, too large for $U$. For a scale of order $L$, every nonzero point has orbit length $L>K$ and a derivative of order $j$ at zero is multiplied by $u^j\ne1$ for $0<j<K$. Thus $U$ has only ordinary atoms.

In the additive case restrict $U$ to the coset $\mathbb F_p$, obtaining $V$. The set $Y+\mathbb F_p$ is disjoint from it. Restriction of the equality gives $(1-g_*)V=D$. On the translated coset the part of $U$ is $-(\tau_Y)_*V$, since their discrepancy would be invariant on a $p$-cycle with support at most $2K<p$. Outside these two cosets the same argument forces zero. Thus $V$ has support at most $\lfloor K/2\rfloor$ and $c-V$ is constant on $\mathbb F_p$. Each exceptional value of $V$ is a difference of physical counts from that constant and has a unique centered lift. The moments through degree $2K$ of $V$ equal those of $c$, since the uniform vector has zero moments modulo $p$ from degree zero through $p-2$. Recover $V$ by Prony, set the proposed background to $(A-\sum_sV_s)/p$, require an integer, and verify the complete model by the identity test. This recovers $c_0$. Generic consistency alone is insufficient for acceptance.

In the multiplicative case restrict $U$ to the nonzero key group $G=(\mathbb F_p^\times)^h$. Its multiplicative translate $YG$ is disjoint. Again $(1-g_*)V=D$ there. Every $g$-orbit in $G$ has an untouched point because $L>K$. The corrected histogram $c-V$ on keys is constant along each orbit. Its constant is the count at an untouched point, so centered lifting gives the exact integer deviations. For $1\le j\le2K$ the $j$th moment of the orbit-constant part vanishes, since $u^j\ne1$. Recover $V$ at nonzero keys from these positive moments; the Vandermonde system has an additional invertible diagonal of the keys. Put its correction at zero equal to zero.

Find the exact order of the stabilizer of the corrected physical histogram by factoring $p-1$. For each prime-power divisor test fixedness under a generator of the unique subgroup of that order, using a fresh global identity test. There are at most $\log_2 p$ such tests and the product of the largest passing powers for the distinct primes is the stabilizer order $L'$. On the existence condition $L'\ge hL>C$. All nonzero residual orbit masses are divisible by $L'$. Hence the unique physical count through the cap satisfies
$$
        c_0\equiv A-h\sum_{y\in G}V_y \pmod {L'} .
$$
Even without a good step, a proposed correction that passes these fixedness tests with $L'>C$ suffices. A failed model or insufficient order leaves the count unresolved.

## What does a verified finite-branch difference tell us?

For an additive jump at $t$, write $D_s=c_s-c_{s-t}$. A cyclic summation by parts gives
$$
       \sum_{j=0}^{p-1} jD_{jt}=p c_{-t}-A,\qquad
       c_0=D_0+\frac{A+\sum_{s\in\operatorname{supp}D}[s/t]_pD_s}{p},
$$
where $[\,]_p$ is the representative between zero and $p-1$. The sum uses only acquired jump locations.

For a scale $u$ on the orbit keys, $D_y=c_y-c_{y/u}$. Then
$$
      \prod_{y\in G}y^{D_y}=u^{-(A-c_0)/h}.
$$
A quantum discrete logarithm in the order-$L$ group recovers $(A-c_0)/h$ modulo $L$. This determines $c_0$ modulo $hL$, enough under the cap. One can also combine several verified congruences. Allocate the failure probability over all identity and fixedness tests, including repeated prices. Finding a word requires successful prices through its energy and along an actual witness self-reduction.

There is also an affine consequence for any sign-symmetric histogram. If an unknown affine permutation $g(s)=us+t$ with $t\ne0$ has $K$ jumps, its conjugate by $s\mapsto -s$ has the same jump count. Composing $g$ with the inverse of that conjugate yields translation by $2t$ with at most $2K$ jumps, by the triangle inequality for support size under permutations. The additive algorithm therefore prices the shell without acquiring the affine center.

## Can cheaper shells supply the background?

Take a computable library of $J$ histograms with known zero counts and the same moment and character access. In an increasing search, every lower unrestricted positive shell already ruled empty at zero supplies such a histogram. Any nonzero modular rescaling of its residues preserves its zero count. Try differences $w=c-\sum_i b_i c^{(i)}$ using at most $a$ references and integers $|b_i|\le T$. There are at most $(1+2TJ)^a$ trials for $T\ge1$. This is a quasipolynomial overhead when $a$ and $\log(2TJ)$ are polylogarithmic. The direction search then runs on $w$. It applies to signed data when the range of the signed counts has width below $p/2$, so centered lifting still gives every true difference. The augmentation of $w$ is known. For the multiplicative result, add back the known reference zero counts before decoding the answer modulo the acquired order. The original cap $C$ then suffices. To use orbit keys all references must preserve the chosen symmetry.

This gives a total cost under an **existence** condition on the library, coefficients and jump budget, with the references, coefficients and jump direction selected by the algorithm. For an exactly flat residual there is a separate way to acquire rational coefficients of unrestricted bit height controlled by the input. At $p=73$, subtracting a combination of two rescaled lower shells from the target leaves a constant histogram plus a known atom at zero. [Relation acquisition and exact example](NATIVE_TENSOR_CONTRACTION.md#can-we-learn-a-subtraction-from-cheaper-shells)

## Can the prime choose the rescalings of a cheaper shell?

Yes, even when the target and the cheaper shell both have dense histograms. Work on the nonzero orbit keys $G$ and let $a_j,b_j$ be the positive power sums modulo $p$ of the target and one reference respectively. The reference may be a signed combination of cheaper shells with a known zero count. Suppose that on nonzero keys the target equals a constant plus a linear combination of at most $K$ rescalings of the reference. Assume the nonzero aggregate coefficients at distinct scales are rational numbers with denominators prime to $p$ and have nonzero reductions. The scales and coefficients are unknown.

If $2K<|G|$ and $b_j\ne0$ for $1\le j\le2K$, compute the ratios
$$
       a_j/b_j=\sum_{i=1}^{d} w_i u_i^j\bmod p,\qquad d\le K.
$$
The constant on $G$ makes zero contribution at these degrees. Prony reconstruction using positive moments recovers the distinct scales $u_i\in G$ and their modular weights. Lift each scale to an ordinary multiplier by factoring $X^h-u_i\bmod p$. All $h$ roots give the same action on the invariant histogram. At primitive additive roots of unity, the original target therefore satisfies a rational linear relation with these scaled references and the constant polynomial $1$. To see this, fill in the missing zero bin arbitrarily: a constant on the nonzero residues differs from a constant on the full group only at zero. The full uniform vector vanishes at a primitive root, and an atom at zero evaluates to $1$. Apply the rational relation learner to get the **exact count** without lifting the modular weights or guessing any scale. Its verification guards against spurious short moment fits. A work budget $K$ costs polynomial time in $K,h,n,e,\log p$ and the confidence precision. On almost all primes in the native interval, an actual full reference shell of odd-square energy below $n/64$ has all these moments nonzero, by the odd-integer moment proof for $h=2n$. [Moment nonvanishing and rational-relation learner](NATIVE_TENSOR_CONTRACTION.md#can-shifts-of-the-target-always-supply-such-a-relation)

A common unknown multiplier of several references can also be acquired without dividing by any single reference moment. Suppose there are $d$ reference columns with arbitrary $p$-integral rational coefficients. Find $d+1$ distinct positive indices below $|G|$ at which the target moments are nonzero. On these rows choose a nonzero left relation $(\ell_j)$ of the reference moment matrix over $\mathbb F_p$. Every admissible common scale $u$ satisfies $\sum_j\ell_j a_j (u^{-1})^j=0$. This polynomial is nonzero because the indices are distinct and each $a_j\ne0$. Factor it and test its roots by the same exact-count procedure. The degree bound is the largest selected moment index. The odd-square target theorem supplies $d+1$ consecutive such indices on the stated prime family.

**Blind reference-and-scale replay.** At $n=4,p=73,\omega=10$, price the eight positive shells below energy nine by nine-conjugate traces. Use the nine lower shells $F_0,\ldots,F_8$ and all 36 pairwise differences as the library. For target $F_9$, the search reached entry 19, $F_3-F_1$, with 18 moment-ratio proposals and one LLL trial. Through physical degrees $8$ and $16$ the binomial energy transfer gives reference moments $(6,59)$ and target moments $(46,45)$. Their ratios are $(32,2)$ modulo $73$. They give scale $2/32=32$ on orbit keys and modular weight one. A third moment checks consistency. Factoring $X^8-32$ produces physical multiplier $6$. One primitive target evaluation at sufficient precision, the target moments and its augmentation suffice for the selection and norm certification on this small field. The relation gives zero-syndrome count **eight**. The replay checks all 72 target embeddings and compares with dense and independent half-word enumeration afterward. [Blind reference, scale and LLL replay](../code/experiments/native_orbit_trace.py)

## Does every empty shell admit such a step?

For additive and off-center affine steps there is a direct counterexample. On the native family with $\mu>n/64$, put $e=\lfloor n/2048\rfloor$ and consider all integer words of energy exactly $e$. Two such words with the same residue are equal since their squared distance is at most $4e<\mu$. Moreover if two ordered pairs yield the same residue difference, their physical differences coincide: subtracting the two differences has energy at most $16e<\mu$. Fix any nonzero additive step $t$. Any two occupied edges $s\to s+t$ have the same nonzero physical increment $v$. Three consecutive occupied labels would therefore lift to $x,x+v,x+2v$ on the same Euclidean sphere, which is impossible by the positive second difference $2\|v\|^2$. Thus each occupied run has length at most two. The histogram is zero or one, and its number of jumps is at least the number of occupied labels, which is at least $2^e\binom ne$. This holds simultaneously for every $t$ and the true count at zero is zero. The affine commutator above gives half this lower bound for every off-center affine choice. [Linear-minimum family](ROTATION_WINDOW_SELECTION.md#what-does-a-projected-energy-window-know)

The additive obstruction persists after subtracting **arbitrary signed data supported on physical words of lower energy**. Syndrome evaluation is injective on the whole ball of energy at most $e$, by $4e<\mu$. The residual therefore still equals one at all top-shell keys, and its support is contained in the image of that ball. Along a nonzero step each occupied edge in the ball again has the same physical increment $v$, by $16e<\mu$. Every run of nonzero residual values lies on a line inside the ball and has length at most $1+2\sqrt e$ since $v$ is a nonzero integer vector. Entry and exit from each run are jumps. There are at least $2^{e+1}\binom ne/(1+2\sqrt e)$ jumps at every step regardless of the signed lower-energy weights. Modular rescalings of lower shells can move their keys outside this ball and are available at the same zero count.

The additive replay derives the moments and primitive-character evaluations directly from coefficient factors. It recovers step $\pm73\bmod257$ in an unknown ordering, handles a specialization where the rank drops, and rejects incorrect integer lifts. On native degree-16 coefficient windows it prices an affine target and counts two nonzero energy-three completions on a supplied mask. The small-prime verification uses a deterministic norm bound. Inclusion of a winning mask in general remains a separate condition. [Additive direction replay](../code/experiments/native_jump_direction.py)

## Must a witness search price every empty shell?

It suffices to cover a fraction of the actual minimum words. Fix a cap on the cost of each price, a digit order, and a verified native energy bound $B\le n$. At energy $e$, let $N_e$ count all zero-syndrome words in that shell. For a digit prefix $w$ let $M_w$ count pairs consisting of a zero-syndrome word and a signed rotation whose prefix is $w$. **Count occurrences with multiplicity** for this argument:
$$
       M_{\varnothing}=2nN_e,\qquad M_w=\sum_a M_{wa}.
$$
Each count has a rotation-invariant syndrome histogram and can be evaluated as the sum of $2n$ ordinary prefix transfers for its moments or complex embeddings. At syndrome zero $M_w$ is $2n$ times the plain prefix count. The per-bin cap increases by at most $2n$, so it stays below $p/4$ asymptotically through the native minimum. At a complete physical word in that shell $M_w=2n$.

Try all positive energies through $B$. In a trial, start at the empty prefix. At a node, run the capped pricing rules on every possible digit extension. Keep the children for which they return a positive certified count, skip inconclusive children and stop the trial if none remain. Sample a retained child proportionally to its count. Check every completed word in the original lattice and energy, and keep the shortest verified word across all trials.

At the true minimum energy $\mu$, suppose a fraction $\alpha$ of minimum words have a priceable positive count at **each** nonempty prefix along their path. No price for the empty prefix is needed. First use ideal decisions for the pricing tests. For each such path, the chance of taking one of its edges $w\to wa$ is at least $M_{wa}/M_w$, because the denominator over the retained siblings is at most $M_w$. The probabilities telescope to at least $1/N_\mu$ for that word. Thus each trial at $\mu$ succeeds with probability at least $\alpha$. Taking $\lceil\log(1/\epsilon)/\alpha\rceil$ trials per energy suffices. Couple the actual tests at $\mu$ to their ideal decisions, allocating a further error budget over the capped number of calls, including recognition of the promised children. On other energies all budgets remain capped. Even a wrong price there cannot put an invalid word past the final verification.

In particular, one completely priceable orientation in **each** signed-root orbit gives $\alpha\ge1/(2n)$. Polynomially many energies, digits, prefix steps and repetitions then preserve the quasipolynomial per-price bound. This bypasses the large-jump empty shells in the preceding section. It also identifies the outstanding uniform statement: either show that enough minimum orientations have priceable prefixes on every input, or construct a different bounded-cost recovery of a minimum. The local moment and trace arguments above do not establish that statement.

A random score also permits nonadaptive measurements: at an isolated score the zero bin of any marked parity is a bit, so even an order-two jump can decode it. A lifted binary-field calculation compiles all masks simultaneously and gives affine cuts with no sparsity assumption. The degree-128 check charges a complete transfer for one energy-six score. [Isolated shell readout](ISOLATED_SHELL_READOUT.md) · [Total cost of successive cuts](PARITY_CUT_COMPLEXITY.md)
