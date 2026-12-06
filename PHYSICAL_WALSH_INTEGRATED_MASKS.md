# Learning an integrated mask on the physical bits

After summing the auxiliary child, the remaining function can be queried at a named physical word. This gives access to a Walsh expansion on the physical bits, with no intermediate rank assumption. An exact correction at the original prime makes the resulting physical state verifiable even if the learned expansion is inaccurate. The construction can select an unknown linear combination of several integrated masks.

### Point queries and a correction that preserves all native words

Use the ordinary prime row \(\sigma\) on \(\mathbb Z^n\) and a cap \(1\le B\le\mu(\ker\sigma)\). Encode each bounded signed digit by two's complement with separate bit positions for the different coordinates. Extend the address to the whole binary cube, including out-of-grade addresses. Write its length as \(d\), its decoded integer vector as \(y(b)\), and the subset in the desired physical source as \(X\). The transfer for \(X\) must price the digit-local signs \((-1)^{v\cdot b}\), an additive prime character, and physical prefixes, all on the same word. The ordinary energy counter does so. A bound \(N\ge\max(1,|X|)\) suffices throughout.

Suppose \(H_1(b),\ldots,H_s(b)\) are input functions of modulus at most one, equal to one at all native addresses. Each must admit a point query with polynomial cost in the requested precision bits. In particular a fixed product of half-ball Fourier responses admits such a query by summing each auxiliary child at the known physical score. Define \(\chi(b)=e^{2\pi i\sigma(y(b))/p}\) and on foreign addresses query

\[
                         J_j(b)=\frac{1-H_j(b)}{1-\chi(b)} .
\]

The division costs \(O(\log p)\) guard bits because \(|1-\chi|\ge 4/p\) there. At native addresses any fill, for example zero, can be returned. Given a Walsh polynomial \(T(b)\), use the corrected amplitude

\[
                         R(b)=1-(1-\chi(b))T(b).
\]

It gives exactly one on native addresses independently of the fit. For any chosen coefficients of \(T\), its squared mass and every prefix mass are priced by a quadratic number of parity and additive-character twists in the size of its support. This remains true with one additional small raw-modulus counter.

### An input-only sufficient condition

Fix any unknown complex \(\alpha\) with \(\sum\alpha_j=1\) and \(\|\alpha\|_1\le A\), \(A\ge1\). On foreign addresses let \(F=\sum\alpha_j J_j\). Assume this function admits *some* extension to the full cube whose Walsh coefficients outside a set of size \(K\) have total absolute value at most \(\delta\). Use the convention \(F(b)=\sum_\lambda f_\lambda(-1)^{\lambda\cdot b}\). Also write

\[
             E=\sum_{b\in X,\ \sigma(y(b))\ne0}
                       \left|\sum_j\alpha_j H_j(b)\right|^2 .
\]

No term of the extension, support, or linear combination is supplied. In the dense regime \(d K^2 2^{-\min(n,B-1)}\) sufficiently small, a randomized algorithm constructs a physically priced \(R\) with foreign squared mass at most \((\sqrt E+1)^2+2\) with probability at least \(1/2\), provided \(\delta\le 1/(64 K\sqrt N)\). Its cost is polynomial in the point-query and physical-transfer costs, \(K\), the bit lengths of \(p,A,N\), and \((d+1)^{O(s^2)}\). The probability concerns any fixed informative combination chosen before hashing. When defining the combination or the integrated child randomizedly, their random coins are fixed first. Trials may be tested by their actual residual certificates without knowing which combination is informative.

### Acquiring the physical Fourier support

Sparse Walsh–Hadamard algorithms use binary restrictions to combine coefficients into buckets and translated queries to identify isolated frequencies. Here a quadratic bucket budget isolates a fixed support by a union bound and accommodates an unknown combination of the observed masks. [Scheibler, Haghighatshoar and Vetterli](https://arxiv.org/abs/1310.1803) · [Li, Bradley, Pawar and Ramchandran](https://arxiv.org/abs/1508.06336)

If necessary use the full address cube when its cardinality is already \(O(K^2)\), directly performing the transfer. Otherwise choose a random binary matrix \(M\) with \(d\) columns and \(r\) rows, where \(2^r\) is the first power of two at least \(8K^2\). Also choose a uniform binary shift \(a\). Query the vector of \(J_j\)'s at

\[
               b=a+M^T z+v,
           \qquad z\in\mathbb F_2^r,\quad v=0,e_1,\ldots,e_d .
\]

The top \(K\) frequencies of the fixed extension have distinct bucket labels \(M\lambda\) with probability at least \(15/16\), by the pairwise union bound. Every individual queried address is uniform because of \(a\). With all but \(u=\min(n,B-1)\) distinct low-order physical bits fixed, the \(2^u\) prime labels are distinct. A collision would give a nonzero native difference of squared energy at most \(u<B\). This bound works even in the presence of arbitrary high digits fixed outside the source. Therefore the probability of querying a native address is at most \((d+1)2^r2^{-u}\) over the whole experiment. When this is at most \(1/4\), both collision-free hashing and avoidance of all unobserved completion values hold with probability exceeding \(1/2\). A signed encoding having only a single bit at each site also has unit changes with a possible reversed sign. For other source encodings a proved bound on the full-cube hole density can be substituted. If \(dK^2 2^{-u}\) is too large, this argument cannot assume avoidance.

For each shift \(v\), take the normalized \(r\)-bit Walsh transform in \(z\) to get vectors \(c_b(v)\in\mathbb C^s\) at buckets \(b\in\mathbb F_2^r\). For the unknown combination, on the good event this yields the exact alias formula, up to the point-query rounding error,

\[
       \alpha\cdot c_b(v)
        =\sum_{M\lambda=b} f_\lambda
                                (-1)^{\lambda\cdot(a+v)} .
\]

Take rational complex approximations making the absolute error in the combined query at most \(\gamma\le1/(64K\sqrt N)\). Absolute point precision \(\gamma/A\) on each quotient suffices, with rounding in the Walsh transform accounted for. For a bucket with one of the selected frequencies \(\lambda\) satisfying \(|f_\lambda|>4(\delta+\gamma)\), the sign of

\[
 \operatorname{Re}\!\left[
        (\alpha\cdot c_b(e_i))\overline{(\alpha\cdot c_b(0))}
                     \right]
\]

gives \((-1)^{\lambda_i}\) for every \(i\). Indeed the two aliases differ from the signed coefficient by at most \(\delta+\gamma\), which makes all these signs strict. Each sign is a real linear test on a Hermitian matrix of the form \(\alpha\alpha^\dagger\), up to the convention for complex inner products. Enumerate all full-dimensional regions of the rational hyperplane arrangement in the entire \(s^2\)-dimensional real space of Hermitian matrices. Strict sign patterns at such a matrix also occur in a full-dimensional region. A bucket with an identically zero test has no material isolated coefficient and may be discarded. Ordinary incremental subdivision and rational linear feasibility enumerate the possible sign strings in \((d+1)^{O(s^2)}\) operations per bucket. For \(s=1\) simply read the signs at the scalar coefficient one. Add every resulting binary frequency to one candidate set.

There is a polynomial \(T_*\) on this set consisting only of material coefficients of the actual extension, with

\[
        \|T_*-F\|_\infty\le \delta+4K(\delta+\gamma)
                        <1/(2\sqrt N).
\]

All its coefficients have absolute value at most \(2pA+1\). The exact bucket coefficient at shift zero differs from each such isolated coefficient, up to sign, by at most \(\delta\), and on the good event the measured bucket is an average of bounded foreign queries. This bound does not require any upper bound on the extension values at native addresses. On foreign records \(1-(1-\chi)F=\sum_j\alpha_jH_j\), so \(R_*\) has foreign squared mass at most \((\sqrt E+1)^2\).

### Fitting on the actual path source

Fit the coefficients on the candidate support by minimizing the total physical squared mass of \(R\), with a positive ridge penalty \(\lambda\|T\|_2^2\) on its coefficient vector. Choose \(\lambda=(1+K(2pA+1)^2)^{-1}\). The comparison polynomial costs at most one in that penalty. Every possible fit contributes the same amount to the unpenalized mass on native words. Thus an additive-one approximate optimum gives the claimed foreign mass. The normal-equation entries are physical transfers of at most two known Walsh signs times powers \(\chi^{-1},1,\chi\). The smallest eigenvalue of the regularized system is at least \(\lambda\), and its operator norm is at most \(4N\) times the number of candidates plus \(\lambda\). Solving the system to the stated objective accuracy uses polynomially many precision bits, including \(\log(1/\lambda)\). A rational final coefficient vector still preserves exact native amplitude one.

The leakage can be tested on every trial including a failed hash or a wrong sparsity bound. Use a small-prime discrepancy average that vanishes on native words and lies between \(1/2\) and one elsewhere. Its weighted sum against \(|R|^2\) bounds the actual foreign mass within a factor two. The transfer pays one extra small counter per term. On a bounded leakage trial one may price a sufficiently accurate prime filter and round all native prefix counts, or prepare and verify the normalized physical state. The argument is conditional on an informative integrated response with a sparse foreign continuation. Dense intermediate auxiliary or physical histograms are allowed. [Certified residuals and counts](CYCLIC_CHARACTER_FILTER_STATE.md) · [Universal half-ball overlap](QUADRATIC_PHASE_ALLOCATION_TEST.md)

### Working entirely on legal exact-grade words

Here the source consists of every signed word for each allowed magnitude vector \(a\ge0\) at an exact positive grade \(B\le\mu\). The allowed magnitudes can lie on a written subgraph. A sign address \(u\in\mathbb F_2^d\) assigns distinct bits to all positive sites of \(a\), padding with unused signs. The ordinary site order is allowed. Another choice numbers just the occupied sites from left to right. The latter assignment is priced with one prefix counter of the number of previous occupied sites, at most \(B\). A parity on the ordered occupied sites can give different physical parity masks on exponentially many supports. More generally the assignment may be realized by a written finite-state magnitude transfer. Padded signs are used only for point queries. The final physical squared-mass transfer takes every nonzero sign once and fixes unused signs to zero.

Take a rational feature row \(v(a)\) on the magnitude graph. Its update along each digit edge is linear, with a literal constant coordinate available if needed. Price the span of the terminal rows by propagating attained spanning rows at each state, together with their paths. Linearity of every outgoing update preserves that span. Choose \(r\ge1\) actual legal magnitude anchors whose rows are a basis, and compute the rational coordinate functions \(l_h(a)\) given by \(v(a)=\sum_{h=1}^r l_h(a)v(a_h)\). These functions are themselves linear in \(v(a)\). An upper bound \(C\ge1\) on \(\max_a\sum_h|l_h(a)|\) is available using the bit bound on all feature entries and the inverse of an independent \(r\)-column pivot minor of the anchors. Product norms of the input edge matrices supply an entry bound. A large \(C\) tightens the required tail bound and numerical precision. Its logarithm is included in the bit cost.

Assume only on these legal magnitude fibers that the hidden foreign quotient \(\sum\alpha_j J_j(a,u)\) has a completion of the form

\[
     F(a,u)=\sum_{\lambda\in S} c_\lambda(a)(-1)^{\lambda\cdot u}
                              +e(a,u),\quad |S|\le K,
     \qquad c_\lambda(a)=\sum_h l_h(a)c_\lambda(a_h),
     \qquad \sum_\nu|\widehat{e(a,\cdot)}(\nu)|\le\delta .
\]

This condition imposes no requirement at any other grade. Define the foreign squared mass \(E\) of the hidden combination on the actual signed words as above. With \(\delta,\gamma\le1/(128K C\sqrt N)\), the algorithm finds an original word at the stated grade, or constructs a certified-testable corrected physical amplitude with foreign mass at most \((\sqrt E+1)^2+2\), with probability at least \(15/16\). Its added costs are the magnitude transfers, the \(r\) legal anchor sign cubes and the factor \(r\) in the final feature inventory.

To prove this, hash the common set \(S\) once and use address shifts on the legal magnitude anchors. Check the written native predicate at each physical query before dividing by \(1-\chi\). Every such word has the required exact grade. If any query is native, the procedure returns that verified word. If none is native, every queried value on every hash plane agrees with the unknown completion and the alias formulas hold. The hash collision bound for \(S\) is shared across all anchors, giving success probability at least \(15/16\) for this alternative even at a small-support or fully occupied anchor. There is no limit on the fraction of missing values in an exact-grade sign cube.

On the good event, take all sign strings recovered by the hyperplane construction at each anchor. If a member of \(S\) is missing from the union, then all its anchor coefficients satisfy \(|c_\lambda(a_h)|\le4(\delta+\gamma)\), since all Fourier tail terms in each bucket have aggregate modulus at most \(\delta\). The magnitude coordinate bound gives \(|c_\lambda(a)|\le4C(\delta+\gamma)\) on every legal magnitude. Retaining the captured terms in \(S\) therefore gives error \(\delta+4KC(\delta+\gamma)<1/(2\sqrt N)\) on the whole physical grade. Each captured coefficient at each anchor is bounded by \(2p A+1\) from its isolated bucket, whether or not it was material at that particular anchor. Use the features \(l_h(a)(-1)^{\lambda\cdot u}\) for every candidate frequency and every anchor. Their Gram, with the prime twists and any physical pins, is priced by paired magnitude features and sign factors on the original digit graph. A ridge of \((1+rK(2p A+1)^2)^{-1}\) pays the full comparison coefficients, and the same optimization and independent leakage test apply. In the alternative returning a native sign assignment, the algorithm has solved the decision or witness problem on that grade. Preparing all its native words is a separate output.

### Choosing well-conditioned magnitude anchors from the input

One can guarantee \(C\le4r\) when the maximum feature dimension \(R_0\) along the magnitude transfer is affordable. Let \(M_0\ge1\) bound the number of paths in the unsigned grade. For any real linear feature functional \(l\), choose an even \(j\ge\max(2,\log_2 M_0)\). The ordinary count and the total \(\sum_a l(a)^j\) on each physical prefix are supplied by the symmetric-power feature update of dimension at most \(\binom{R_0+j-1}{R_0-1}\). These values are rational and nonnegative. Descend through a child with greatest conditional mean of \(l^j\), ignoring empty children. The resulting attained magnitude has

\[
            |l(a)|\ge\left(\frac{\sum_a |l(a)|^j}
                                  {\#\text{paths}}\right)^{1/j}
                         \ge \tfrac12\max_a |l(a)|.
\]

Start from any attained terminal basis. Apply this procedure to each current barycentric coordinate \(l_h\). Whenever its returned value has absolute value greater than two, replace the \(h\)-th anchor by the returned magnitude and restart. The chosen pivot determinant grows in absolute value by that factor. Its endpoint upper and lower bit bounds therefore limit the number of swaps polynomially. When a full scan has no replacement, every coordinate has maximum at most four, giving \(C\le4r\) on the entire grade. The symmetric-power transfer is quasipolynomial when \(R_0\) is polylogarithmic and \(\log M_0\) polynomial. The integer exponents, rational input heights and exact-arithmetic bit growth are included in this cost. This removes the row-conditioning parameter from the tail hypothesis in this regime, with no supplied legal magnitude anchors.

### Selecting a surviving parity window

The same support acquisition can be used before asking for a small root leakage. Suppose there exists a native word in a cylinder defined by at most \(h\) Walsh parities. Assume each of its defining frequencies is material, with coefficient greater in absolute value than \(4(\delta+\gamma)\) on at least one acquired magnitude anchor. Keep the grade-local spectral hypotheses above, but require the bound \(E\) on the hidden response's foreign mass only inside this unknown cylinder. Enumerate all cylinders of at most \(h\) tests from the hash's candidate frequencies, including their outcomes. There are at most \((1+2|S_{\rm cand}|)^h\). Each physical transfer uses at most \(2^h\) additional parity states. Refit and independently test the corrected amplitude on each cylinder. On the good hash the unknown cylinder occurs in this input list. Its comparison fit is uniformly accurate there, so the restricted least-squares calculation has foreign mass at most \((\sqrt E+1)^2+2\), regardless of the mass outside. Thus a single occupied window with this property supplies a verified positive decision in quasipolynomial work for quasipolynomial local prices, polylogarithmic \(h\), and quasipolynomial \(E\). Window emptiness can be certified on each affordable arm. A negative decision for the full grade needs a covering set of such certificates or a separate lower bound.

On the legal cubes with an absolute Walsh tail bound the support acquisition can be deterministic. Choose a binary field of size \(q_0>1+\binom K2 d\) within twice this target, padding bit vectors with zeros to form blocks over that field. Represent each frequency by the polynomial whose coefficients are these blocks, of degree less than \(d\) for \(d\ge1\). For every \(z\in\mathbb F_{q_0}\) try the binary linear hash given by polynomial evaluation at \(z\). At most \(\binom K2(d-1)\) evaluation points fail to isolate a fixed set of up to \(K\) frequencies. All hashes have a total of \(q_0^2\) buckets, and the small field can be constructed by enumerating and testing binary irreducible polynomials. Use physical query shift zero and unite every decoded candidate. An absolute tail bounds every alias on every shift deterministically. If a queried sign is native the witness branch succeeds immediately, so no random avoidance is required. This derandomization applies to the legal-grade magnitude construction, its well-conditioned anchor selection, and the list of parity cylinders. The square-summable-error oracle uses random sampling to control tails in mean. [Actual squared-error theorem](GRADE_WALSH_ORACLE_INEQUALITY.md)

The legal cubes also occur in a two-child tower join. For a pair of physical child words \(u,v\), take the local template at site \(i\) to be a representative of \((u_i,v_i)\) up to their simultaneous sign. Use the sign with first nonzero entry positive to name the representative and retain only one sign for \((0,0)\) in the actual transfer. Independent simultaneous signs preserve all three grades \(q(u),q(v),q(u-v)\). A local native discrepancy can therefore use \(1-e_p(\sigma(u-v))\), including physical probes of the integrated child at every sign assignment. This is a source of legal Walsh queries even when individual prime residues on both children are dense. Additional chart restrictions must preserve these local sign choices, or one must use a smaller written family of free signs that does. The weight bounds count the records used by the physical transfer. A uniform state on distinct physical differences requires a unique allocation or the corresponding multiplicity correction.
