# Preparing a signed child state on the native residues

A child with independent finite local choices admits a coherent state on its additive output registers alone. The registers can contain the prime residue, the intrinsic first-place hash and a physical bit. Evaluating an amplitude takes time polynomial in the number and sizes of the local alphabets and in the bit length of the output group. This construction applies before a parent names a successful residue.

A simpler operation suffices if phases may be learned during the preparation. Compute the syndrome from an ordinary uniform path state, Fourier-transform the path register and measure it. On an injective image this gives a uniformly random outcome and an image state with a known linear phase on each path. The transfer below permits the *same preselected phases* in two independently controlled children, which is necessary when their relative phase enters a subsequent coherent joint operation.

## Independent local records

Let the written local alphabets have sizes \(s_1\le\cdots\le s_h\), ordered by size before the calculation. For choice \(a_j\in\{0,\dots,s_j-1\}\) let \(y_j(a_j)\) be its reading in a finite abelian group \(G\). Put \(N=\prod_j s_j\) and
\[
 S(a)=\sum_jy_j(a_j),\qquad
 \sigma(a)=\prod_j g_j(a_j)\prod_{j=2}^h
              \exp(2\pi i a_{j-1}a_j/s_j),
\]
where the local \(g_j\) have unit modulus. At Fourier argument \(t\), compute
\[
 F(t)=\sum_a\sigma(a)\chi_t(S(a)).
\]
This takes \(O(\sum_{j=2}^h s_{j-1}s_j+\sum_js_j)\) arithmetic operations. The transfer is a product of diagonal phase matrices and rectangular matrices of entries \(\exp(2\pi i ab/s_j)\). Each rectangular matrix divided by \(\sqrt{s_j}\) consists of the first \(s_{j-1}\) rows of a unitary Fourier matrix. The initial and terminal all-ones vectors have lengths \(\sqrt{s_1}\) and \(\sqrt{s_h}\). Consequently
\[
                      |F(t)|^2\le s_h N
\]
for every \(t\), every additive map and all local phases. The bound also holds for a single alphabet.

Prepare a uniform Fourier argument, load \(F(t)/\sqrt{s_hN}\) into a heralded amplitude, erase the work registers and apply the inverse Fourier transform. The successful component at \(r\) is exactly
\[
         (s_hN)^{-1/2}\sum_{a:S(a)=r}\sigma(a).
\]
For injective \(S\) the herald probability is \(1/s_h\); the successful conditional state has modulus \(1/\sqrt N\) on every physical reading. With collisions, independent uniformly random signs \(g_j(a_j)\) kill every cross term in expectation. The unconditional, preherald probability of a set \(T\subseteq G\), averaged over these signs, is \(|S^{-1}(T)|/(s_hN)\). A common denominator \(s_*\ge s_h\) can be used across a mixture by an additional acceptance factor \(s_h/s_*\).

These are ideal arithmetic identities. To approximate the preparation to Euclidean error \(\epsilon\), use normalized contractions in the transfer. Operator errors add over the layers up to their product error bound. Polynomially many guard bits in \(\log N,\log|G|,\log(1/\epsilon)\) also suffice with unnormalized intermediate sums. Factorized finite-group Fourier transforms and reversible arithmetic give the stated bit dependence for products of written cyclic groups. Approximate loading can use polynomial extra precision for the square root of the rejection amplitude at the boundary. No memory indexed by a prime residue is needed.

## An input mixture for an entire physical grade

At an ordinary coefficient grade \(e>0\) in \(n\) positions, the suffix counts of the sums of squares give a uniformly random physical record in \(O(n(e+1)(1+\sqrt e))\) integer operations after or including table construction. Retain only its histogram of nonzero absolute magnitudes. If it has \(k\) entries with multiplicity, put the \(n\) positions into \(k\) nonempty balanced blocks by a fresh uniform permutation and assign the magnitudes to the blocks. Each block chooses one site and one sign for its assigned magnitude. The associated alphabets have size at most \(2\lceil n/k\rceil\).

For a fixed histogram this mixture is invariant under permutations of all sites and independent sign changes. Those actions are transitive on the histogram. Thus its averaged physical law is uniform on that histogram, and the initial histogram probability gives exactly the uniform grade law. The preceding transfer implements it on the desired arithmetic registers with known preherald weights. For example, the bit indicating that a particular coefficient is negative comes from its unique owning block. This construction supplies a mixture of signed pure states. Its density on the diagonal after averaging the local signs is explicit. For uses involving off-diagonal entries the phases and the sampled partition have to be retained.

For the native \(\delta^j\) branches in coefficient norm, group sites into quartets for \(\mathbb Z[\zeta_8]\). Ignoring the odd-prime check, each quartet independently belongs to \(\delta^j\mathbb Z[\zeta_8]\). Its grade table through \(B\) uses at most \((1+2\lfloor\sqrt B\rfloor)^4\) physical records and exact membership tests. Sample the nonzero rotation-orbit histogram of quartet types with the same grade DP. Permute quartets and choose one quartet position and one rotation for each type. Every nonzero quartic vector has eight distinct rotations. The same transitivity proof gives the uniform physical grade of the dyadic branch prior to the odd-prime test. Fixed local first symbols can also be imposed: group positions by their symbol, perform the histogram construction separately in each group and use only local rotations preserving that symbol (with the exact vectors themselves as types if needed). Account for the externally fixed nonzero residue at every site, which disallows a vacant quartet there. The local tables and transfer both include the true native prime as an additive output. [Geometry of the two branches](DYADIC_TERNARY_SINGLETONS.md)

At \((n,p,\omega)=(8,881,767)\), a fixed trial cap seven gives ordinary nonzero grade sizes \(16,112,448,1136,2016,3136,5504\). Independent original-prime testing of all 12,369 words including zero finds sixteen ground words at grade seven. All have seven unit digits. The two possible grade-seven magnitude histograms both have largest block alphabet four. On that grade the exact preherald native mass of the full shell mixture is \(16/(4\cdot5504)=1/1376\). The physical bit and a fixed intrinsic ternary row separate that mass into six bins whose true multiplicities are \(2,2,4,2,3,3\). At one seed fixed independently of the shell audit, direct inversion over all \(881\cdot3\cdot2\) frequencies agrees with the physical amplitudes for both product charts to below \(10^{-11}\). The group-wide numerical transform audits a circuit that needs only one frequency's matrix product per coherent query. [Native replay](../code/experiments/signed_child_syndrome.py)

## Random phases for a path domain

A polynomial-width deterministic layered physical transfer can have dependencies between sites. Suppose it accepts \(N>0\) distinct physical strings of length \(h\) and its output \(S\) is additive across transitions. Increment an auxiliary hash state modulo \(q\ge h\) by \(c_{j,a}\) at site \(j\) on letter \(a\). Choose each increment independently and uniformly. Give every edge of the resulting layered machine an independent uniform cube-root phase. The signed \(F(t)\) is evaluable by a transfer with \(q\) times the original width. The unmarked count \(N\) is supplied by its ordinary transfer.

At fixed \(t\) the second moment over the random coins is \(N\). For the fourth moment fix two input paths \(U,V\). Independent phases require the other ordered pair to use their same multiset of edges at each layer. At each differing letter the paths can continue as the previous pair or exchange roles if their vertices coincide. Identical stretches produce no new ordering until there is another differing letter. After every differing letter the cumulative hash difference is uniform independently of the earlier differences, because that site's two increments are fresh. If the paths differ at \(d>0\) sites the expected number of reassemblies is at most \(2(1+1/q)^{d-1}\). Extra restrictions from the original states or from acceptance can only reduce this number. Identical paths have just one reassembly. Thus
\[
            \mathbb E |F(t)|^4\le 2eN^2
\]
at every argument; here \(e\) in the bound is Euler's number. No pair of different physical records needs to have a particular frequency of mismatching digits.

For an injective output map the ideal signed image has unit norm for every seed. Zeroing Fourier entries with \(|F|>K\sqrt N\) loses expected squared norm at most \(2e/K^2\). Load the truncated amplitudes divided by \(K\sqrt N\), then invert as above. For \(K=O(1/\epsilon)\) with a sufficiently large absolute constant, a constant fraction of seeds have conditional state error at most \(\epsilon\) and herald probability \(\Omega(K^{-2})\). Alternatively keep retrying with fresh coins; the average conditional trace error is \(O(1/K)\), by Cauchy–Schwarz and the lost-mass estimate. This gives a signed coherent child with a table-free treatment of all additive readings, including a ternary mask with many rows. The rectangular construction gives a deterministic amplitude bound on product domains and only logarithmic precision cost.

The native prime is an output here. Selecting its zero value in the physical mixture costs its actual relative mass. At grade seven in the example the mass conditional on the herald is \(1/344\). A uniform lower bound on occupied native mass, or another way of reading an isolated native word, is still needed for the general tower.
