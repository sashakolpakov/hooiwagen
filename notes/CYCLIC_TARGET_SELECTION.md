# Selecting a native target from changes in shell counts

Let the degree \(n\) be a power of two, \(p\) a split prime, and \(\omega\) an element of order \(h=2n\) in \(\mathbb F_p^*\). Put \(H=\langle\omega\rangle\). For energy \(e\), let \(c(s)\) count integer coefficient words with \(\sum_i f_i^2=e\) and \(f(\omega)=s\). We seek a word counted by \(c(0)\). Its Gaussian target follows from the original linear projection. [Target and fiber pricing](NATIVE_TARGET_SELECTION.md)

## Pricing with a multiplier

Choose \(g\in\mathbb F_p^*\), put \(m=\operatorname{ord}(g^h)\), and compute the total count \(A\) by energy convolution. Signed rotation makes \(c\) constant on \(H\)-orbits. The signed changes are \(D_y=c(s)-c(gs)\) for \(y=s^h\), \(s\ne0\). Suppose at most \(d\) orbit values of \(D\) are nonzero and \(\max_s c(s)<p/2\). From the input compute
\[
 a_j=\frac{1-g^{-hj}}{h}\sum_s c(s)s^{hj}
     =\sum_y D_y y^j\pmod p,\qquad 1\le j\le 2d .
\]
Binomial expansion after each digit computes these moments by dynamic programming in energy and moment degree. The degree is at most \(2hd\) regardless of the size of \(g\). At the true support size the shifted Hankel matrix factors as a Vandermonde matrix, the invertible diagonal with entries \(D_y y\), and the transposed Vandermonde matrix. Recover its monic recurrence, factor over the finite field, and solve for the weights. Centering modulo \(p\) recovers their integer signs and magnitudes. One can double a work cap and check the proposed answers.

For verification, expand each \(y\) into its \(h\) residues by factoring \(X^h-y\). Require zero total signed mass. Put \(\xi=\exp(2\pi i/p)\) and \(F(k)=\sum_s c(s)\xi^{ks}\). Compute \(F(k)-F(k/g)\) from physical digit factors and compare it with the proposed signed Fourier value. A false candidate gives a nonzero integer polynomial of degree below \(p\) with zero augmentation, so cannot vanish at a primitive \(p\)th root. Its coefficient one-norm is at most \(L=\max(2,2A+h\sum_y|D_y|)\). Its norm has absolute value at least one, hence at least half of the primitive conjugates have magnitude greater than \(1/(2L)\). Independent uniform conjugates and absolute error below \(1/(8L)\) give false acceptance probability at most \(2^{-b}\) in \(b\) trials, using threshold \(1/(4L)\). Budget this error over adaptive calls.

Compute \(W=\prod_y y^{D_y}\bmod p\). On a cycle \(y_j=y_0(g^h)^j\), write \(v_j=c(s_j)\). The jumps \(v_j-v_{j+1}\) sum to zero and \(\sum_j j(v_j-v_{j+1})\equiv\sum_j v_j\bmod m\). Thus
\[
 c(0)\equiv A-h\log_{g^h}W\pmod{hm}.
\]
If \(c(0)<hm\), this gives the exact count. The algorithm takes polynomial time in the input size, \(e,d\), and the confidence bits with quantum algorithms for factoring and discrete logarithms. The first-shell bound on individual bins supplies the size condition asymptotically in the native prime interval. Smaller inputs can use elementary bounds. [First-shell bin estimate](NATIVE_TARGET_SELECTION.md)

## Keeping the rotation symmetry during word recovery

For a prefix \(w\), mark a word if **any** signed rotation starts with \(w\). Count each marked word once. Its histogram remains \(H\)-invariant and stays bounded in each bin by the unmarked histogram. To price this mark subtract the count avoiding both \(w\) and \(-w\) from the unrestricted count.

Take as states the distinct proper prefixes of the two patterns, including the empty prefix. On a new digit keep the longest suffix that is a state, rejecting a transition completing either pattern. Negation acts on states. For each starting state, process the \(n\) physical digits with their original weights and include only paths ending in the negative of the starting state. To see why, first record emissions without rejecting. After \(n\) digits the terminal state depends only on the last \(|w|-1\) digits. Exactly one starting state meets the boundary condition. It represents the suffix of the preceding, negated block. Thus the tested transitions include patterns crossing the signed seam. Testing both signs also accounts for the opposite half of the doubled word. This automaton has at most \(2|w|\) states and supports integer counts, finite-field moments and interval-valued Fourier evaluations.

Scan positive energies until a positive zero count occurs. Starting with the empty prefix, append an affordable digit with a positive marked count. Every surviving prefix has such an extension until it is complete. If its energy is exhausted the remaining digits are zero. Verify the word against the original energy and congruence.

For a paid menu of multipliers the total is quasipolynomial if every required pricing call, including the empty answers, admits a passing multiplier with quasipolynomially many jumps and sufficient order. The number of thresholds through the native minimum and the number of digit tests per prefix are polynomial in \(n\). Unmarked sparsity alone does not bound the marked calls. A capped search that verifies physical words can instead charge only the reachable mass on the true minimum shell. [Positive-path selection](POSITIVE_PATH_SELECTION.md)

## Reproduction

Run the [selector and replay](../code/experiments/cyclic_target_jumps.py) from the repository root with Python, SymPy and python-flint. At \(n=16,p=257,\omega=136\), the replay starts with \(g=3\), doubles moment caps, and uses a deterministic cyclotomic-norm check with extra precision affordable at this small prime. It chooses digits without a reference histogram. At energies \(1,2,3\) the zero counts are \(0,0,32\), with \(2,7,4\) nonzero jump orbits respectively. All 256 nonzero residues occur at energy three (independently checked). The zero-bin upper bound for energy three is \(32\cdot30/6=160<256\), since two signed summands determine the third. The lower two energies cannot vanish by distinctness of the signed roots. Exact verification also checks the reconstructed signed weights on this finite input.

The 28 certified queries, with at most eight jump orbits each, select \(1+X-X^9\). Its label is \(21202736647+461863184370i\) at gauge 42. The replay checks the fiber price and uses independent signed-word enumeration after the search to check all adaptive counts. This finite test modulus is outside the asymptotic dense-prime interval.

## Where multiplier selection reaches a limit

Take \(2^{n/4}\le p<2^{1+n/4}\), \(p\equiv1\bmod 2n\), and the shell \(S\) at \(e=\lfloor n/256\rfloor\) for large \(n\). With \(V=|S|\), signed unit words give \(V\ge 2^e\binom ne\). At \(t=1/512\) the theta bound gives \(V\le t^{-e}(1+2t/(1-t))^n<2^{.042n}\).

Exclude primes dividing the norm of a word in \(S\), a nonzero difference of two words, or a nonzero difference of two products of two words. Each conjugate of a word has magnitude at most \(\sqrt{ne}\). Each nonzero norm therefore has \(O(\log n)\) prime divisors in this interval, giving \(O(V^4\log n)\) exceptions in total. The interval contains \(2^{n/4-o(n)}\) split primes, so a vanishing fraction is excluded. This holds simultaneously for every choice of \(\omega\) at a remaining prime. [Split-prime count](RAMIFIED_BLOCK_TRANSFER.md)

Reduction at such a prime sends \(S\) injectively into nonzero residues. Every ratio coincidence of two pairs lifts to the same identity in the cyclotomic field. This holds up to rotation as well, since \(S\) contains every rotation of each word.

Fix any \(g\notin H\), even after seeing the prime. Every occupied rotation orbit has count one per residue. If an edge joins two occupied orbits under multiplication by \(gH\), it determines a field ratio \(\alpha\) up to a \(2n\)th root of unity. Comparing cross products shows that all such edges use the same ratio up to a root. This ratio has infinite order modulo roots of unity, since the roots of unity in this dyadic cyclotomic field are exactly the \(2n\)th roots.

Its absolute logarithmic Weil height satisfies \(h_{\rm W}(\alpha)\ge\log(3/2)/4\). Indeed, at every place over 3 the field is unramified and the automorphism \(\sigma_3\) cubing roots induces residue Frobenius. For locally integral \(\alpha\), the difference \(\alpha^3-\sigma_3\alpha\) is divisible by 3. For negative valuation apply the congruence to the inverse and clear denominators. At the remaining finite places use the ultrametric triangle inequality, and at infinity use a factor 2. The product formula gives \(1\le(2/3)\exp(4h_{\rm W}(\alpha))\). A zero difference would imply \(\alpha^{3^j}=\alpha\) for the finite order \(j\) of \(\sigma_3\). [Amoroso and Dvornicich, on the unramified Frobenius argument](https://www.sciencedirect.com/science/article/pii/S0022314X99924514)

A chain of \(\ell\) occupied edges satisfies \(\ell h_{\rm W}(\alpha)\le\log(ne)\) by taking the ratio of its two endpoints. A closed occupied cycle would make a positive power of \(\alpha\) a root of unity. The occupied orbits thus form runs of \(O(\log n)\) vertices, including isolated vertices when there is no edge. Each run contributes two nonzero jumps, and the shell contains \(V/(2n)\) occupied orbits. **Every multiplier outside \(H\) has exponentially many jump orbits on this empty shell.** Multipliers in \(H\) return only the congruence modulo \(2n\) already implied by signed rotation at positive energy.

This rules out a uniform small-jump bound for scanning the raw shells. A separate emptiness certificate, a search that can go directly to a minimum, or a different physically compatible target construction remains possible.
