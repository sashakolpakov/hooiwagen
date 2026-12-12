# Initial states from signed shell counts

Let an injective, reversible binary encoding identify the physical words of a chosen grade or window with a set \(S\subseteq\mathbb F_2^b\). Write \(M=|S|>0\). A scalar counting operation suffices to prepare an initial state with at least \(1/3\) probability of a physical word in \(S\). The operation must price a signed sum over the window for each input to its reversible circuit. The circuit does not need a word of \(S\), its size, or conditional counts for all prefixes. Section 2 gives an implementation for a class of Boolean presentations.

## Quadratic phases and the sign of a count

Choose a random binary quadratic \(Q(x)=\sum_{i<j}q_{ij}x_ix_j\) with independent coefficients. A shorter seed works by taking \(Q_\beta(x)=\langle\beta,x^3\rangle\) in a fixed representation of \(\mathbb F_{2^b}\), with \(\beta\) uniform and the bracket the binary coordinate dot product. Squaring is binary linear, so this phase is quadratic. Define

\[
 F_Q(u)=\sum_{x\in S}(-1)^{Q(x)+u\cdot x}.
\]

Prepare uniform \(u\), compute the sign of \(F_Q(u)\) into a phase, uncompute, and apply binary Hadamards. Either sign at a zero is valid. For fixed \(Q\) the overlap with \(M^{-1/2}\sum_{x\in S}(-1)^{Q(x)}|x\rangle\) equals \(A_Q=\mathbb E_u|F_Q(u)|/\sqrt M\). Hence the probability of measuring a word of \(S\) is at least \(A_Q^2\).

Over uniform \(Q,u\) the second moment is \(M\), and the fourth moment is \(3M^2-2M\). The linear character kills quadruples with nonzero binary sum. Four distinct points with zero sum are \(x,x+d,x+e,x+d+e\) for independent \(d,e\). Some coordinate minor \(d_i e_j+d_j e_i\) is nonzero, so the joint sign averages to zero. For the short seed the second difference of the cube is \(de(d+e)\ne0\), with the same consequence. The three pairings of a repeated-point quadruple contribute \(3M^2-2M\) in total. Hölder interpolation gives \(\mathbb E|F|\ge(\mathbb E|F|^2)^{3/2}/(\mathbb E|F|^4)^{1/2}\), and therefore

\[
 \Pr[\text{physical output in }S]
 \ \ge\ \mathbb E_Q A_Q^2
 \ \ge\ \frac{M^2}{3M^2-2M}\ \ge\ \frac13 .
\]

Only one random quadratic is needed per preparation. Individual physical words can receive unequal probabilities. An exact membership check on the measured record verifies every reported word. A finite Monte Carlo trial with no verified output cannot certify an empty window.

**Errors.** If computed signs disagree on a fraction \(\eta\) of uniform \((Q,u)\), the mean overlap drops by at most \(2\mathbb E[|F|1_{\rm bad}]/\sqrt M\le2\sqrt\eta\). A lower bound on the success probability is
\[
 \left(\frac{M}{\sqrt{3M^2-2M}}-2\sqrt\eta\right)_+^2.
\]
For a numerical estimate \(\widetilde F\), the loss is at most \(2\mathbb E|F-\widetilde F|/\sqrt M\). Indeed choosing the phase of \(\widetilde F\) makes its real inner product with \(F\) at least \(|F|-2|F-\widetilde F|\). This works for complex characters too. If an input-priced relaxation uses weights \(w(x)\) independent of \(u\), Parseval gives squared error \(\mathbb E_u|\widetilde F-F|^2=\sum_x|w(x)-1_S(x)|^2\) when it uses the same unit quadratic phase. Thus an independently certified bound on this sum transfers directly to preparation. For a reversible randomized sign routine, retaining its random coins coherently and reversing the computation gives the mean signed amplitude upon projection onto clean workspace. The same lower bound applies with the error averaged over the coins. A further state preparation error of trace distance \(\delta\) reduces the measured success bound by at most \(\delta\).

## Exact prices from affine and quadratic constraints

Consider an input chart defined by arbitrary affine constraints and \(r\) quadratic equations over \(\mathbb F_2\). All coordinates, including any auxiliary transcript, must jointly encode a physical word uniquely or have a verified decoding and multiplicity convention. For the physical overlap above, use one record per word. Solve the affine constraints by elimination and substitute an affine parametrization in every quadratic. Affine relations created by row reduction of the quadratic parts can be imposed and eliminated again. The cost below uses the number of surviving independent equations, or simply the originally supplied count. An inconsistent affine system has price zero.

With remaining equations \(g_j(z)=0\), expand their joint indicator as
\[
 2^{-r}\sum_{c\in\mathbb F_2^r}(-1)^{\sum_j c_jg_j(z)}.
\]
Each summand of the signed price is a quadratic Gauss sum over unrestricted Boolean variables after substitution. If its exponent contains \(xy\), write it as \(xy+xA+yB+C\) with the two linear forms affine in the other variables. Summing over \(x,y\) gives \(2(-1)^{C+AB}\). Eliminate pairs until only an affine exponent remains. Its sum is zero or a signed power of two. All \(2^r\) summands cost \(2^r\operatorname{poly}(b,r,\text{presentation size})\) bit operations and the signed intermediates have \(O(b+r)\) bits. This computes the requested phase from the equations even when arbitrarily many independent affine restrictions make the window exponentially rare in the full cube.

For instance, one additive condition \(\sum_i(a_i+2b_i)x_i=c\pmod4\) with binary coefficients \(a_i,b_i\) contributes one affine low-bit equation and one quadratic high-bit equation. The high bit is \(\sum_i b_i x_i+\sum_{i<j}a_i a_jx_ix_j\) in \(\mathbb F_2\). Boolean AND gates with unique transcript give another quadratic presentation. The energy and native prime condition must be included whenever the window claims to encode the native shell. A bound on the number of imposed modulo-four rows alone does not price those additional conditions.

**Compressed quadratic seed.** Let \(H:\mathbb F_2^b\to\mathbb F_2^r\) be an independent uniformly random binary linear map, \(r\ge1\), and use \(Q(x)=\langle\beta,(Hx)^3\rangle\). Let \(E_0\) count the ordinary zero-sum quadruples of \(S\) and \(P=3M^2-2M\). The fourth moment now equals \(P+\alpha_r(E_0-P)\), where \(\alpha_r=1-(1-2^{-r})(1-2^{1-r})\). The images of a pair of independent directions are independent uniform vectors, and their cubic second difference vanishes precisely when these images are linearly dependent. The same preparation succeeds with probability at least \(M^2/[P+\alpha_r(E_0-P)]\).

If only ordinary signed parity counts \(F_0(u)\) are available, put \(k(z)=(-1)^{\langle\beta,z^3\rangle}\) and use the unnormalized binary Walsh transform \(\widehat k\). Then
\[
 F_Q(u)=2^{-r}\sum_{t\in\mathbb F_2^r}\widehat k(t) F_0(u+H^\top t).
\]
This prices a randomized source in \(2^r\) ordinary calls and elementary Walsh work. A local additive dynamic program can instead carry the extra value \(Hx\) in a register of \(2^r\) states. In particular additive local hashes are compatible with an ordinary bounded-width transfer. A numerical bound for any extra residue or grade state in that transfer is part of its cost.

## Prices modulo a power of two from unsigned pins

Set \(q=2^a\), with \(a\ge1\), and write the Boolean phase \(Q(x)+u\cdot x\) as the XOR of distinct squarefree monomials in a set \(T\), each of degree one or two. A constant term may be handled by an overall sign. Then
\[
 F_Q(u)\equiv
 \sum_{\substack{J\subseteq T\\ |J|<a}}
 (-2)^{|J|}\, \#\{x\in S:\ x_i=1\text{ for all }i\in\bigcup_{m\in J}\operatorname{supp}(m)\}
 \pmod{2^a}.
\]
This follows by multiplying the signs \(1-2m(x)\) and using \(x_i^2=x_i\). Only unsigned counts with at most \(2(a-1)\) literal pins are needed. For a term indexed by \(J\), it suffices to know the count modulo \(2^{a-|J|}\). At most \(\sum_{j<a}\binom{|T|}{j}\) calls occur, with \(|T|\le b(b+1)/2\). All pin counts must include the original grade and glue. Splitting a known basis representation into two halves leaves this expansion valid for independent marks on the halves.

Even wraparound is affordable to a point. Use the sign of the centered residue in \([-q/2,q/2)\). A wrong sign can only occur at \(|F|\ge q/2\), so the mean normalized overlap loss is at most
\[
 \frac{2\mathbb E\,|F|1_{|F|\ge q/2}}{\sqrt M}
 \le \frac{16\mathbb E F^4}{q^3\sqrt M}
 \le 48\left(\frac{\sqrt M}{q}\right)^3
\]
for the full quadratic phase. For any certified \(M\le U\), the first power of two \(q\ge8\sqrt U\) leaves true-state probability at least \((1/\sqrt3-3/32)^2\). This only uses the bound \(U\) and the unsigned modular prices. A covered window with polynomially bounded mass therefore costs at most quasipolynomially many pins of logarithmic size even when its accepting words are exponentially rare in the ambient record space. Alternatively take \(q>2U\) to get the exact sign. Enumerating a family of candidate windows also requires paying for empty and unoccupied choices.

## Independent marks on the two children

Suppose the physical key consists of \(k\) disjoint blocks, and write a root record as \(x=(x_1,\ldots,x_k)\). Internal constraints and shared labels may arbitrarily couple these blocks. On each block choose its own quadratic seed and Walsh frequency and put \(\sigma_j(x_j)=(-1)^{Q_j(x_j)+u_j\cdot x_j}\). The reversible price is now the single contraction
\[
 F(u)=\sum_{x\in S}\prod_{j=1}^k \sigma_j(x_j).
\]
For example at an additive two-child junction it is the sum of products of the two signed child counts over compatible energies and labels. Each quadratic is local to one child. Apply the same sign preparation and the inverse Walsh transform on all frequency blocks.

For any real array \(a_x\) on the product, \(\mathbb E F^2=\sum_x a_x^2\) and \(\mathbb E F^4\le 3^k(\sum_x a_x^2)^2\) with \(F=\sum_x a_x\prod_j\sigma_j(x_j)\). For the last block the one-block pairing calculation gives \(\mathbb E(\sum_i c_i\sigma_k(i))^4=3(\sum_i c_i^2)^2-2\sum_i c_i^4\). The random coefficients \(c_i\) depend only on the earlier blocks. Taking the remaining expectation and applying Cauchy to \(\mathbb E c_i^2 c_j^2\) bounds the result by \(3(\sum_i\sqrt{\mathbb E c_i^4})^2\). Induction gives the stated bound. With \(a_x=1_S(x)\), the verified output probability is at least \(3^{-k}\) for every joint window. Two independent signed children therefore give at least \(1/9\), regardless of the number of occupied labels or the number of accepting physical words. Approximate prices obey the preceding loss estimate with ideal mean overlap at least \(3^{-k/2}\). This is a bound for one preparation after paying for the joint signed contraction. Computing both signed counts at any *supplied* label does not by itself sum them over all labels.

## Independent unsigned hashes on both children

Let \(S\subseteq\mathbb F_2^{b_L}\times\mathbb F_2^{b_R}\) be any nonempty physical relation with one record per physical word and a reversible decoder. Pick the two widths \(j_i\) independently and uniformly in \(\{0,\ldots,b_i+1\}\). Independently on each side draw a uniformly random binary matrix \(A_i\) with \(j_i\) rows and uniform \(c_i\in\mathbb F_2^{j_i}\). Accept precisely the pairs of \(S\) satisfying both child-local tests \(A_i x_i+c_i=0\).

For any nonempty set of \(m\) distinct values on one side, a width with \(2m\le 2^j<4m\) belongs to the menu. Its \(m\) hash-acceptance flags are pairwise independent with mean \(2^{-j}\), since the constant and the matrix are both randomized. For their sum \(Z\),
\[
 \Pr(Z=1)\ge\mathbb E[Z-Z(Z-1)]
 =\frac{m}{2^j}\left(1-\frac{m-1}{2^j}\right)\ge\frac18.
\]
First apply this to the distinct left values having at least one completion. Conditional on isolating such a left value, apply it to its set of right neighbors. The right seed is independent, so a single classical-randomized or coherent trial produces exactly one accepting physical record with probability at least
\[
 p_0=\frac{1}{64(b_L+2)(b_R+2)}.
\]
Neither neighbor count nor set is used to choose either width. If many left values have vastly different numbers of neighbors, the second bound still applies separately to the value actually isolated.

For each trial and frequency \(u=(u_L,u_R)\), price only the parity of the number of accepted records with \(u_L\cdot x_L+u_R\cdot x_R=1\). This parity is \(u\cdot z\) for \(z\) equal to the bitwise XOR of all accepted records, with empty XOR zero. Kick \((-1)^{u\cdot z}\) onto a uniform frequency state, uncompute and apply Hadamards. The output is exactly \(z\). At a tower join, write \(L,R\) for unsigned child count parities at compatible keys and \(L_u,R_u\) for the corresponding parities with the additional child condition \(u_i\cdot x_i=1\). Include the sampled affine hash in *all four* child prices. Sum
\[
                 L_u R+L R_u\pmod2
\]
over compatible key pairs. Each physical record must occur once in this sum. On a classical circuit, all bitwise XORs can instead be computed by a batch of literal observations. Verify the decoded physical word and its two hashes. A crowded trial can yield another valid word and only increases the verified success. The seed registers can remain in the prepared state. An averaged fraction \(\eta\) of erroneous phase bits on seeds and uniform frequencies reduces the success lower bound to at least \(p_0-4\eta\), since at each seed with error fraction \(e\) the exact XOR still has probability \((1-2e)^2\ge1-4e\).

The gate requires summing over the original compatible keys after imposing arbitrary child affine hashes, potentially with as many rows as there are bits. Explicitly retaining all of a hash's possible values can cost \(2^{j_i}\). A tower that prices a count at a *specified* shared label must separately pay for the contraction over all compatible labels. For rational metrics with large numerical energies one can use the canonical binary verifier at a threshold, encoding every nonzero physical word with its unique gate transcript. Include all original equality and energy checks in the child interface. After clearing the metric denominator, bisection between a certified lower bound and a physical incumbent uses a number of thresholds logarithmic in that integer range. Independent repetitions of order \(p_0^{-1}\log(k/\epsilon)\) at each of \(k\) thresholds give overall failure probability at most \(\epsilon\) for exact per-trial prices. Verification prevents a false positive, while repeated misses on a nonempty threshold are the possible error. This gives an initial state favoring an actual word at the identified minimum. [Threshold encoding and isolation](CARRY_ISOLATED_PREPARATION.md)

## Physical quartic tag on the native tower

There is a native-field analogue using the existing rotation-invariant quartic. For dyadic \(n\ge4\), choose a prime \(\ell>\max(4B,3)\), \(\ell\ne p\), \(\ell\equiv-3\pmod{2n}\). At a Gaussian prime over \(\ell\), every physical word of energy through \(B\) embeds injectively as \(y\in E=\mathbb F_{\ell^{n/2}}\). Gaussian coefficient rounding gives its physical inverse. The quartic \(W(f)=f^3\tau(f)\), \(\tau(X)=X^{-3}\), reduces to \(y^D\) for \(D=\ell+3\). [Prime selection, field construction and Gaussian decoding](GAUSSIAN_RESIDUE_SELECTOR.md)

Let \(S\subset E\) be the true encoded set, \(\chi(z)=\exp(2\pi i\operatorname{Tr}(z)/\ell)\), and take uniform \(a,\beta\in E\). Use
\[
 F_\beta(a)=\sum_{y\in S}\chi(ay+\beta y^D).
\]
A fixed nonzero difference \(d\) admits at most \(D-1\) ordered representations per graph-difference value \((d,t)\), since \((Y+d)^D-Y^D-t\) has degree \(D-1\) and leading coefficient \(Dd\ne0\). For \(d=0\) only \(t=0\) occurs, with \(M\) representations. Consequently \(\mathbb E|F|^4\le M^2+(D-1)M(M-1)\), the additive energy of the graph bounded by difference multiplicities. The second moment is \(M\). Load \(F/|F|\) as a phase of a uniform \(a\) and apply the inverse additive Fourier transform of \(E\) in trace-dual coordinates. The overlap with the state of amplitudes \(\chi(\beta y^D)/\sqrt M\) on \(S\) is \(\mathbb E_a|F|/\sqrt M\). The physical output probability is at least \(1/D\) on average. The numerical error bounds above apply with the ideal mean overlap lower bound \(1/\sqrt D\).

The needed scalar price can be obtained from \(\ell\) integer bins for the single prime-field trace \(\operatorname{Tr}(ay+\beta W(f))\). Computing those bins for the original physical window remains an input-dependent operation. Knowing how to decode a supplied value of \(W\) gives no histogram by itself. At native polynomial cap the selected \(\ell\) has polynomial numerical size. The transform of the additive group uses \(n/2\) prime-field transforms. Given exact bins of total at most \(M_{\max}\), approximate roots of unity with \(O(\log M_{\max}+\log(1/\epsilon))\) bits to achieve scalar additive error \(O(\epsilon)\). One can choose any phase near a numerically unresolved zero with the additive-error bound above.

## Native replay

At \(n=4,p=17,\omega=2\) the input word \(X-2\) gives an initial cap of five. An additive transfer prices 64 ordinary signed parities, retaining the grade through five and the actual residue modulo 17. The first four positive grades are empty. A grade-five word has one digit of magnitude two and one of magnitude one. Their sites and signs give a six-bit injective key with local XOR updates. The program constructs every quadratic sign from those 64 scalar prices before independently enumerating the physical cube. The numerical price of storing the 17 residues is included. [Executable replay](../code/experiments/short_signed_window_state.py)

The transfer took 13,056 transitions. There were eight minima. Of the 4,096 uniform direction-frequency choices, 1,120 gave signed sum zero and used phase \(+1\). The exact second and fourth moments were 8 and 176. The mean squared overlap with the signed uniform state was \(157/256\), and the measured probability of any genuine minimum was \(169/256\). The independent check enumerated all 625 digit tuples. The uncontrolled step for arbitrary dense native inputs is pricing the signed aggregate over the true grade, or establishing a sufficiently accurate surrogate. The small transfer and the quadratic presentation above give explicit cases in which the initial state can be prepared directly from input.

A second computation uses the genuine even and odd children with independent three-bit quadratic marks. A child-only grade-five check excludes pure words. In a mixed grade-five word each child has one nonzero digit, encoded by its site, magnitude and sign. The 64 signed child tables are obtained from these local catalogs by energy and actual residue. Joining at opposite native syndromes took 32,768 residue probes. Across all 4,096 choices of quadratic and linear masks the fourth moment was 176, and both signed-uniform overlap squared and actual physical mass were \(57/128\). The global source and this factorized source use different reversible encodings of the same physical shell.

The replay independently recomputes all 4,096 signed counts modulo 32 using unsigned physical pin transfers. All 64 distinct pin masks together took 2,710 transitions. Centering those residues modulo 8, 16 and 32 gave respectively 720, 16 and zero nontrivial sign errors. All zeros use the prescribed phase.

For the unsigned two-child procedure the replay averages exactly over every affine hash at every width zero through four, chosen uniformly in width independently for the two three-bit children. Equal buckets are grouped with their exact probability. The 52 child tables gave 2,704 bucket pairs and 6,656 compatible-bin probes, including empty trials. All outputs were computed from unsigned counts modulo two and three literal bit marks per child. The independent physical audit gave sequential-isolation probability \(20181/409600\). The exact probability of a verified minimum was \(579120703/3355443200\) (about 17.26%), equal on this fixture to the probability that the joint bucket is a singleton.
