# A signed allocation state on the prime label alone

Let a physical parent \(f\) in the canonical balanced chart have \(D>0\) allocations. Write an allocation as \(a=(a_1,\ldots,a_m)\), one choice from each local set \(X_j(f)\), with \(D=\prod_j |X_j(f)|\). Its left prime label \(s_a\in\mathbb F_p\) is a fixed pivot contribution plus the sum of its block contributions. Its reflected right label is \(s_a-\delta\), where \(\delta=\sigma(f)\). The same allocation address names both labels. Assume \(p\) is odd and the \(s_a\) are distinct. At a cap at or below the first nonzero native energy, distinctness follows from the strictly shorter difference of any two allocations. The local option sets and their grades are computed from \(f\). The parent can be in coherent superposition. [Canonical allocation chart and injectivity](NORMALIZED_BLOCK_ALLOCATION_PHASES.md)

## The translated state and its response

For signs \(\epsilon_a\), define a normalized state on one prime register by
\[
       |\psi_f\rangle=D^{-1/2}\sum_a\epsilon_a|s_a\rangle .
\]
Write \(T_\delta|s\rangle=|s+\delta\rangle\), and \(S=\{s_a\}\). Its return amplitude \(c_\delta=\langle\psi_f|T_\delta|\psi_f\rangle\) equals one at \(\delta=0\). With independent symmetric signs and \(\delta\ne0\),
\[
       \mathbb E_\epsilon|c_\delta|^2
          = |S\cap(S+\delta)|/D^2.                                  \tag{1}
\]
Each oriented overlap edge contributes the product of its two endpoint signs divided by \(D\). In the square, distinct edges cancel because at least one sign occurs once. An edge and its reverse cannot both have displacement \(\delta\) at odd \(p\). When \(D<p\), the right side is at most \((D-1)/D^2\le1/4\), since a nonempty proper set cannot be invariant under a nonzero shift in \(\mathbb F_p\). For \(D=p\) it is \(1/p\le1/3\).

## Computing a signed Fourier amplitude without storing all allocations

Choose \(w\) a power of two. At each layer \(j\) independently choose a pairwise independent uniform hash \(h_j(q,a_j)\in[w]\) and a four-wise independent symmetric sign \(e_j(q,a_j)\), with independent seeds for the two functions. Start in bucket \(q_0=0\), set \(q_j=h_j(q_{j-1},a_j)\), and multiply the signs along the path. Multiply once more by an independent four-wise sign \(e_{\mathrm{out}}(q_m)\). Call the resulting sign \(\epsilon_a\). Use the actual local allocation encoding on both sides of the comparison. A common upper bound on its bit length suffices across all parents. For example, in a binary field containing injective encodings of the bucket and token pair, a random affine polynomial followed by projection gives the hash. A random cubic followed by one nonzero binary functional gives a four-wise sign. The seeds take \(O(m(\log w+\text{token bits}))\) bits. A basis and irreducible polynomial for the binary field can be computed once by polynomial-time randomized irreducibility search, or supplied as part of the input-independent circuit description.

For two different paths the sign-product mean is zero. Condition on the hashes and use the fresh signs at the first differing token. For four distinct paths, with probability at least \(1-6m/w\) no two different prefix histories among the four have ever entered the same bucket at the same depth. Until the first such collision, the corresponding updates have distinct hash inputs, and a union bound applies. On the collision-free event, the four full paths have distinct inputs to the last sign layer, so their sign-product mean is zero. Paths with repeated occurrences reduce by \(\epsilon_a^2=1\). These facts and the at most \(D^2\) ordered edge pairs in (1) give
\[
     \mathbb E_{\rm seed}|c_\delta|^2
     \le |S\cap(S+\delta)|/D^2+6m/w\qquad(\delta\ne0).              \tag{2}
\]

Let \(\chi_h(s)=\exp(2\pi i h s/p)\). Given \(f\) and a Fourier coordinate \(h\), compute
\[
        B_h=D^{-1/2}\sum_a\epsilon_a\chi_h(s_a)
\]
by a width-\(w\) forward calculation. Tensor the current bucket vector with the local vector \((\chi_h(s_{a_j})/\sqrt{|X_j|})_{a_j}\), multiply each resulting entry by its local sign and sum into its hash bucket. At the end take the signed sum across buckets and apply the fixed pivot phase. The scalar is the Fourier amplitude of \(\psi_f\) in the convention where the uniform measure on \(h\) has total mass one. Thus \(\mathbb E_h|B_h|^2=1\) for every seed, by injectivity.

For each fixed \(f,h\) one also has
\[
              \mathbb E_{\rm seed}|B_h|^4
                      \le C:=3(1+2/w)^m .                            \tag{3}
\]
For a complex input \(z\), the hashed squared norm is \(\|z\|^2\) plus a sum over unordered pairs of distinct indices \(i,j\) of
\(2\operatorname{Re}(\bar z_i z_j)e_i e_j1_{h_i=h_j}\).
The error has mean zero. Its second moment is at most
\(4\sum_{i<j}|z_i z_j|^2/w\le2\|z\|^4/w\). Each local vector has norm one. Applying this bound conditionally at successive layers and the four-wise scalar-sign fourth-moment bound \(3\|z\|^4\) at the output proves (3). A width at least \(m\) makes \(C\) an absolute constant. This use of repeated random hashing controls the amplitude cost independently of the allocation count. [Feature hashing](https://arxiv.org/abs/0902.2206)

## Coherent preparation and a one-sided physical verifier

Fix \(T\ge2\) and truncate \(B_h\) radially to the disk \(|B|\le T\), obtaining \(b_h\). From the uniform superposition on \(h\), compute \(b_h\), write \(b_h/T\) as a complex success amplitude by a controlled rotation and phase, and reverse the computation. An inverse Fourier transform of the success part gives the state with Fourier amplitudes \(b_h/T\). Put
\[
         d^2=\mathbb E_h|B_h-b_h|^2 .
\]
By (3), \(\mathbb E_{\rm seed}d^2\le C/T^2\) for each physical parent. On \(d\le1/2\), the success probability is at least \(1/(4T^2)\). Fixed-point amplitude amplification with \(O(T\log(2/\varepsilon))\) calls leaves failure amplitude at most \(\varepsilon\). Its good component points in the initial normalized good direction up to a phase. Thus the output differs in norm from \(\psi_f\) tensored with the clean good flag by at most \(2d+2\varepsilon\), up to a global phase at that parent and seed. The other seeds have probability at most \(4C/T^2\), and norm error at most two. For the resulting unitary \(V_f\), the root mean square of this phase-adjusted error is \(O(\sqrt C/T+\varepsilon)\), over seeds for every fixed \(f\). [Fixed-point amplitude amplification](https://arxiv.org/abs/1409.3305)

The calculation is reversible with explicit bit cost. Each layer has at most \(w\max_j|X_j|\) terms. Products of local operator norms are at most \(\sqrt{w_{\rm out}}\prod_j\sqrt{|X_j|w}\) for the remaining layers, by the Frobenius bound, where the final signed sum has operator norm \(\sqrt{w_{\rm out}}=\sqrt w\). Thus \(O(\log D+m\log(2w)+\log(m/\xi))\) extra precision bits suffice for error \(O(\xi)\) in a scalar evaluation, with further logarithmic guard bits for sums and elementary-function evaluation. To write an amplitude within operator error \(O(\xi)\), compute the disk coordinate to \(O(\xi^2)\). The unitary with columns \((z,\sqrt{1-|z|^2})\) and \((-\sqrt{1-|z|^2},\bar z)\) is Hölder continuous up to the boundary. Uniform-state preparation, character evaluation, elementary rotations and the transform over \(\mathbb Z/p\) use precision polynomial in \(\log p,\log(1/\xi)\). Choose individual gate errors so the entire preparation has operator-norm error \(O(\varepsilon)\), including amplification. Bucket sums, token options and local grades can all be uncomputed. Standard reversible arithmetic and scanned registers suffice. The resulting gate cost is polynomial in those bit lengths, \(m,w,\max_j|X_j|,T,\log(2/\varepsilon)\) and the cost of producing the local option sets. The chart hypothesis charges that last cost.

Apply \(V_f^\dagger T_\delta V_f\) and test the all-zero work state. Equivalently compare the prepared left and reflected-right states using inverse preparation. Implement the reflected state by translating the output label, so both circuits use the very same physical gates at \(\delta=0\). The translation is exact integer arithmetic, acting on the label even in the failure space, with the identity chosen outside the \(p\) basis states. Every native parent passes with probability one, including any exceptional seed or finite gate-synthesis error when the same implemented circuit and its literal inverse are used. For a foreign parent, let \(\alpha_f\) denote the seed-averaged pass probability. Cauchy–Schwarz, (2), and the norm error bound imply
\[
 \sqrt{\alpha_f}\le
 \sqrt{|S\cap(S+\delta)|/D^2+6m/w}
                 +O(\sqrt C/T+\varepsilon).                          \tag{4}
\]
Indeed an error \(e\) between two unit vectors changes their translation expectation by at most \(2e\). The global phases permitted in the preparation estimate have no effect. Width \(w\) a sufficiently large constant multiple of \(m\), sufficiently large constant \(T\), and sufficiently small constant \(\varepsilon\) give \(\alpha_f\le a<1\) simultaneously as a bound on the seed average at every foreign parent.

Use fresh independent seeds and \(t\) work registers on the *same* physical \(f\). A joint all-zero test accepts that foreign \(f\) with mean probability \(\alpha_f^t\). Sampling the seeds once per trial suffices. Keeping a uniform seed register and testing conditional work while retaining that register gives the same probabilities. If a single reusable sampled bank must work for every one of \(N\) physical parents, Markov's inequality and a union bound give \(\Pr[\max_{\rm foreign}p_{\rm pass}(f)>u]\le N a^t/u\). Hence \(t=O(\log(N/u)+\log(1/\zeta))\) gives a uniform bank with failure probability at most \(\zeta\).

For an initial law \(\pi\) of parents, write \(g=\sum_{\sigma(f)=0}\pi(f)\). The joint probability of accepting a genuine parent is exactly \(g\), while the accepted foreign probability averaged over the bank is at most \(a^t(1-g)\). The test can make the conditional output arbitrarily pure. It preserves the initial genuine mass. Preparing an accepted state with amplitude amplification costs order \(1/\sqrt{g+a_{\rm false}}\) uses when the total acceptance is known, and verifying a measured parent costs one original residue evaluation. At purity bounded below by a positive constant the amplification scale is \(1/\sqrt g\). Polynomial filtering of this parent-diagonal verifier has the same limitation: a bounded success amplitude on each genuine parent can contribute at most that parent's initial probability to a joint success. Readout at inverse-quasipolynomial \(g\) is affordable with a priced input state and its inverse. The uniform split sign gap gives no lower bound on \(g\).

## Contracting an averaged signed test before choosing a parent

For this separate transfer use ideal four-wise signs on complete addresses. They can be integrated algebraically without a seed table. Take \(J\) named harmonics and write \(K(t)=J^{-1}\sum_h\chi_h(t)\), with repeated frequencies counted. Take the empirical correlation \(Z=J^{-1}\sum_h\chi_h(\delta)|B_h|^2\). Its exact sign-averaged square is
\[
 \mathbb E_\epsilon|Z|^2
   =|K(\delta)|^2+
     D^{-2}\sum_{a<b}
       |K(\delta+s_a-s_b)+K(\delta+s_b-s_a)|^2 .                     \tag{5}
\]
Expansion isolates the diagonal and each unordered distinct pair. In the squared modulus all mixed terms integrate to zero. Equivalently use half the sum over ordered distinct pairs, checking address equality block by block with one bit. With two synchronized allocations of the same physical parent, use the weight \(\prod_j|X_j|^{-2}\). Each character on a named difference factors across blocks. Expanding the \(J^2\) named frequency pairs in (5) prices its nonnegative weight on the whole parent graph and on any physical prefix under the same graph assumptions as the canonical chart. Use independent copies to price products. Complex arithmetic can be evaluated to any specified absolute tolerance with a bit budget logarithmic in the number and maximum sizes of summands as well as the inverse tolerance. A required precision for detecting a small positive residual must be charged. For \(J\) independent uniform frequencies, conditioning on the signs gives \(\mathbb E|Z-c_\delta|^2\le J^{-1}\mathbb E_{\epsilon,h}|B_h|^4\le 3/J\) after averaging the signs. In particular the expected nonnative weight is at most \(|S\cap(S+\delta)|/D^2+3/J\).

The extra term in (5) measures incidences of the reflected difference with the actual allocation cloud. It is nonnegative, so a smaller average contamination than the bare \(|K(\delta)|^2\) does not follow from this empirical squared statistic. More generally a normalized state supported on \(J\) Fourier modes, with spectral probabilities \(p_h\), has mean squared return over all possible shifts \(\delta\) equal to \(\sum_h p_h^2\ge1/J\). For the tensor product of such returns the spectral probabilities convolve, on at most \(\prod_i J_i\) modes, and the mean is at least \(1/\prod_i J_i\). This holds for a fixed state across shifts. The actual allocation state varies with the physical parent and its residue. A saving from that correlation needs a separate bound on the attained parent law.

## Raising a measured selectivity gap to polynomial powers

The same named bank can be reused on polynomially many copies at a cost exponential only in the number of different frequency pairs times the logarithm of the number of copies. Put \(\Phi_h(f)=D^{-1}\sum_a\chi_h(s_a)\). For any displacement \(b\), the corresponding empirical sign-averaged weight is
\[
 A_b(f)=J^{-2}\sum_{h,k}\chi_{h-k}(b)\,C_{hk}(f),\qquad
 C_{hk}=1-2/D+|\Phi_{h-k}|^2+|\Phi_{h+k}|^2 .                      \tag{6}
\]
Indeed \(C_{hk}=\mathbb E_\epsilon |B_h|^2|B_k|^2\). The three even pairings contribute the constant and the two squared Fourier means; the all-equal address was counted three times and contributes \(1/D\) once. This proves (6) and \(0\le C_{hk}\le3\). In particular \(A_0\ge1\) by Jensen, while the difference from the same parent's unshifted reading obeys
\[
 \max(0,1-2/D)(1-|K(b)|^2)
 \ \le A_0(f)-A_b(f) \le 3(1-|K(b)|^2).                             \tag{7}
\]
To see this, symmetrize \(h,k\) and weight \(1-\operatorname{Re}\chi_{h-k}(b)\) by \(C_{hk}\). A displacement nearly invisible at every named gauge is consequently nearly invisible to the relative response at that same bank.

For \(b=\delta\), each of the at most \(4J^2\) terms of the fully expanded (6) is a constant times one product of block-local complex functions of the *physical* path. The native character is additive across blocks, \(D^{-1}\) factors, and \(|\Phi_h|^2=\prod_j|\Phi_{h,j}|^2\) by conditional independence. Therefore \(A_\delta^\ell\) is a sum over the multiplicities of those product terms in the \(\ell\) factors. There are at most \((\ell+1)^{4J^2}\) multiplicity patterns. On each pattern use a single physical transfer with the prescribed powers of its local multipliers and the corresponding multinomial coefficient. Independent sign replicas are already integrated in \(A_\delta^\ell\). Any priced additive physical guard and any physical prefix can be included. The sum of absolute coefficient bounds before collecting, with each local normalized character mean of magnitude at most one, is at most \(5^\ell\). Thus the extra precision cost for cancellation is \(O(\ell)\) bits on top of the base transfer, its population and weight bounds, local arithmetic, and the desired absolute accuracy. For \(J=\operatorname{polylog} n\) and \(\ell=\operatorname{poly}(n)\) the multiplicity expansion has quasipolynomial cost.

For example, let integer \(H(f)\) be zero on genuine parents and in \([1,H_{\max}]\) on foreign parents, with its weighted transfer priced. This can be the square of the product over the possible native raw carry errors when the resulting degree is affordable. Let \(W\) bound the total unnormalized weight. Suppose a genuine parent of weight \(w_*>0\) has \(A_\delta\ge v>0\), and every foreign parent has \(A_\delta\le v(1-\gamma)\) with \(0<\gamma<1\). The signed sum \(\sum_f w_f(1-H(f)) A_\delta(f)^\ell\) exceeds \(w_*v^\ell/2\) once \(W H_{\max}(1-\gamma)^\ell<w_*/2\). A positive prefix descent recovers a genuine physical parent. At depth \(n\), with at most \(b\) possible digits at each site and root margin \(a>0\), per-query absolute errors below \(a/(8n b^n)\) suffice. The largest estimated child has signed value at least the parent value divided by \(b\) less twice the error. The logarithm of the required precision has polynomial input cost for bounded coefficient words and a root margin of polynomial bit length. One can use any certified positive root lower bound to set the tolerances. A covered genuine word always has \(A_\delta=A_0\ge1\), so \(v=1\) is an available reference level. The norm and weight gap on foreign parents is a sufficient condition; there is no estimate here establishing it throughout all native inputs.
