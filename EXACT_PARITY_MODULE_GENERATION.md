An orbit-closed exact parity pool needs only logarithmically many
Gaussian seeds at fixed ring rank. This is a mathematical generation
lemma, not a low-energy search algorithm or a Lean formalization.

Let \(R=\mathbb Z[\zeta_{2n}]\), \(F=\mathbb Q(\zeta_{2n})\),
\(D=rn\), \(K=(1-J)L\), and \(C=\delta+K\ne K\). Put
\(M=K+\mathbb Z\delta\), \(\Lambda=2M^*\), and
\(\mathcal D_C=\ell_0+\Lambda\). The dual scalar action is
\(T=J^{\mathsf T}\). Since \(J\delta-\delta\in K\), both
\(M\) and \(\Lambda\) are \(R\)-modules. They are finite
torsion-free modules over the Dedekind ring \(R\), hence projective
of rank \(r\). No freeness assumption is made.

Assume the independent seed sampler has valid output in
\(\mathcal D_C\), a uniform polynomial coefficient-bit bound, and
the following escape property, conditional on a fixed anchor
\(u\in\mathcal D_C\): for every proper additive subgroup
\(A<\Lambda\),

\[
\Pr[\ell-u\notin A]>0.48.
\tag{1}
\]

The wide shifted Gaussian, with the filtering error allowed in the
exact-parity generation argument, supplies this property uniformly
over the anchor and subgroup. Its proof translates by a short lattice
vector outside the subgroup and uses Pinsker's inequality. The
sampler and geometric prerequisites are detailed in
[DUAL_GAUSSIAN_POOL.md](DUAL_GAUSSIAN_POOL.md) and
[GAUSSIAN_POOL_SAMPLER.md](GAUSSIAN_POOL_SAMPLER.md).
Fresh subsequent samples are independent conditional on the anchor.

**Full rational rank.** Sample differences \(d_i=\ell_i-u\).
Whenever their current \(F\)-span has rank less than \(r\), its
intersection with \(\Lambda\) is a proper additive subgroup.
Equation (1) therefore increases the \(F\)-rank with conditional
probability greater than \(0.48\). Keep one difference for each rank
increase, discarding other phase-one differences if desired. At full
rank there are \(r\) independent differences and a submodule

\[
H_0=Rd_1+\cdots+Rd_r\subseteq\Lambda,
\qquad I=[\Lambda:H_0]<\infty.
\tag{2}
\]

The \(nr=D\) columns \(T^bd_i\), \(0\le b<n\), are
rationally independent. Their integer coordinates in a known basis of
\(\Lambda\) determine \(I\), using HNF. Field-rank tests can be
performed as rational rank tests on these orbit columns; an explicit
principal basis of the module is unnecessary.

The logarithm of \(I\) is polynomial in the input length. More
explicitly, in a basis matrix \(A\) of \(\Lambda\),
\(A^{-1}TA\) is integral and has polynomial coefficient bit length.
The bounded seed differences and their first \(n\) orbits therefore
have coordinates of absolute value at most \(2^W\), for a computable
polynomial bound \(W\). The determinant expansion yields

\[
I\le D!2^{DW},\qquad
\log_2 I\le D(W+\log_2D).
\tag{3}
\]

**All finite-index obstructions simultaneously.** Let \(\mathcal P\)
be the maximal ideals supporting the finite module \(\Lambda/H_0\).
Its composition factors are finite fields \(R/\mathfrak p\), each
of cardinality at least two. Thus

\[
|\mathcal P|\le\log_2 I.
\tag{4}
\]

For every \(\mathfrak p\in\mathcal P\), projectivity gives
\(\dim_{R/\mathfrak p}\Lambda/\mathfrak p\Lambda=r\).
Let \(H_j\) be \(H_0\) plus the \(R\)-span of the first \(j\)
new differences. While its image in this fiber is proper,
\(H_j+\mathfrak p\Lambda\) is a proper additive subgroup of
\(\Lambda\). By (1), the next image increases in dimension with
conditional probability greater than \(0.48\).

For a fixed prime, the probability that its fiber remains deficient
after \(k\) samples is consequently bounded by
\(\Pr[\operatorname{Bin}(k,0.4)<r]\). This stochastic domination
uses the uniform conditional progress bound, not independence of the
progress indicators. If \(k\ge5r\), the binomial mean is at least
\(2r\), so the multiplicative Chernoff inequality gives

\[
\Pr[\text{fiber deficient}]\le e^{-k/20}.
\tag{5}
\]

For any \(0<\eta<1\), taking

\[
k\ge 5r+20\log\frac{1+\log_2 I}{\eta}
\tag{6}
\]

and rounding upwards makes the union of all fiber-failure events have
probability at most \(\eta\). This holds conditional on the entire
phase-one history, even though \(I\) and its prime support are then
random. Neither their factorization nor the prime ideals need to be
computed by the algorithm.

If all these fiber images span, \(H_k=\Lambda\). Otherwise the
nonzero finite quotient \(\Lambda/H_k\) has a simple quotient
\(R/\mathfrak p\) for some \(\mathfrak p\in\mathcal P\).
Its quotient map would vanish on \(H_k+\mathfrak p\Lambda\),
contradicting full fiber span. This is also the usual Nakayama
argument. HNF on the orbit generators certifies equality exactly.

**Caps and seed count.** Give each phase failure budget
\(\eta=\delta/2\). Phase one can use
\(\lceil5r+20\log(2/\delta)\rceil\) draws by the same binomial
bound. If full rational rank is not reached, return explicit failure.
Compute \(I\), take the capped number of phase-two draws in (6),
then test generation by HNF. A failed test is explicit; no false
generation claim is accepted. Total failure probability is at most
\(\delta\).
If constructing the valid anchor or executing a sampler call has its
own explicit abort probability, allocate that a separate share of the
budget; the bound above is conditional on the stated valid-output
sampler and anchor hypotheses.

The accepted phase-one seeds, the phase-two seeds, and the anchor
number at most

\[
1+r+k=O\!\left(r+\log(1+\log I)+\log(1/\delta)\right)
=O_r\!\left(\log(s+2)+\log(1/\delta)\right),
\tag{7}
\]

where \(s\) is the original input bit length, including any stated
sampler precision parameters. The capped total draw count has the
same order. All HNF, orbit and rank arithmetic has polynomial cost
in these descriptions. Sampler calls retain their separately proved
quasipolynomial fixed-rank cost.

**Exact parity requires orbit closure.** Let the selected seed
differences generate \(\Lambda\) over \(R\), and output or
implicitly specify

\[
\mathcal E=\{T^bu,T^b\ell_i:0\le b<n\}.
\tag{8}
\]

Every member is in \(\mathcal D_C\), and the differences of these
covectors generate \(\Lambda\) over \(\mathbb Z\). For every
real vector \(x\),

\[
\boxed{\ell(x)\in2\mathbb Z+1\ \forall\ell\in\mathcal E
       \quad\Longleftrightarrow\quad x\in C.}
\tag{9}
\]

For the forward implication, all \(\Lambda=2M^*\) evaluations
are even integers, so all \(M^*\) evaluations are integers and
\(x\in M\). The odd anchor character then selects \(C\).
The reverse implication follows from validity of every odd covector.
Thus logarithmically many **seeds** suffice; the explicit covector
pool still contains up to \(n(1+r+k)\) orbit elements.

The dual action \(T\) is an isometry. A physical norm bound on the
seeds therefore holds unchanged on the whole orbit pool, and its
coefficient bit lengths remain polynomial. This gives an exactly
certifiable, bounded, rank-dependent parity representation on both
YES and NO promised inputs. It does not bound the cost of choosing
consistent odd levels of low energy, prove a low-degree SOS theorem,
or construct the missing exact-SVP optimizer.

**Odd-prime symmetry sharpens the seed count.** For the particular
Gaussian sampler above, the separate architect audit gives the stronger
bound

\[
\boxed{O\!\left(r+\frac{\log(s+2)}{\log n}
                       +\log(1/\delta)\right)}
\tag{10}
\]

on generation seeds and capped draws, for \(n\ge2\). Here the
implemented law, conditional on the valid physical-cutoff anchor, is
within \(3\varepsilon\) of the ideal law \(\mu\), with
\(\varepsilon=2^{-60}(D+1)^{-10}/100\) as in
[GAUSSIAN_ORBIT_FRAME.md](GAUSSIAN_ORBIT_FRAME.md).

To prove this, let \(\mathfrak p\) be an odd prime ideal and
\(U\subsetneq\Lambda/\mathfrak p\Lambda\) a residual subspace.
Inclusion \(2M^*\hookrightarrow M^*\) induces an isomorphism
modulo \(\mathfrak p\), since two is invertible in the residue
field. Map \(\mathcal D_C\subset M^*\) to
\(M^*/\mathfrak pM^*\), then quotient by the image of \(U\).
The resulting space \(V\) is a nonzero vector space over
\(R/\mathfrak p\); the odd coset maps onto it. This construction
also identifies every affine fiber for \(\ell-u\bmod\mathfrak p\)
with a fiber of this map, so it does not assume that the anchor is
zero modulo \(\mathfrak p\).

The ideal Gaussian law is invariant under \(T=J^{\mathsf T}\):
the action preserves both the odd coset and the physical norm.
The residue of \(\zeta_{2n}\) has order exactly \(2n\) in
odd characteristic, since its \(n\)-th power is minus one and
\(n\) is a power of two. Thus every nonzero vector of \(V\)
has an orbit of length \(2n\), and every nonzero fiber has
\(\mu\)-mass at most \(1/(2n)\).

For the zero fiber, choose a vector \(v\in\Lambda\) outside
its translation subgroup with \(\|v\|\le2\rho(\Lambda)\).
Such a vector exists by the short Voronoi generators used in the
exact parity proof. Translation moves the zero fiber to a nonzero
one. The same entropy/Pinsker estimate gives

\[
\operatorname{TV}(\mu,\mu_v)
 \le\sqrt{\pi/2}\,\|v\|/s
 <4D/a.
\]

Here \(\rho(\Lambda)<\sqrt2D/\sqrt B\), which holds on
every promised input. Consequently every affine residual fiber has
implemented-law mass at most

\[
\frac1{2n}+\frac{4D}{a}+3\varepsilon<\frac1n.
\tag{11}
\]

The explicit choices of \(a\) and \(\varepsilon\), and
\(n\le D\), give the last inequality. This bound is uniform
over the anchor, prime ideal and adaptively chosen residual span.

Condition on phase one and put
\(N_0=1+\lceil\log_2 I\rceil\). Before an odd-prime fiber is
full, its probability of failing to increase dimension is at most
\(1/n\). After \(k\) new draws the probability of deficiency
is therefore at most

\[
\sum_{j<r}\binom{k}{j}n^{-(k-j)}
 \le2^k n^{-k+r-1}
 \le n^{-k/2+r-1}\qquad(n\ge4).
\tag{12}
\]

The estimate counts histories with fewer than \(r\) increases;
it uses conditional failure probabilities, not independence of the
rank-increment indicators. Taking

\[
k\ge2r+2\log_n(3N_0/\delta)
\tag{13}
\]

controls all odd support primes with failure at most \(\delta/3\).
There is only one dyadic prime, \((1-\zeta_{2n})\). The earlier
constant-escape argument controls its fiber with
\(k\ge5r+20\log(3/\delta)\). Use the larger of these two
caps, rounding upwards, and give phase one a failure budget
\(\delta/3\). The same HNF equality test certifies generation;
no prime factorization is needed. Since \(\log I\) is
polynomial in \(s\), this proves (10). For \(n=2\), the
previous bound already has the order in (10).

For fixed \(r\), constant confidence, and \(s\le n^{O(1)}\),
only constantly many generating seeds are needed. Their explicit
scalar orbits still have \(n\) times as many covectors. This
improves generation, not the separate frame theorem's
\(O(r+\log D)\) seed count, and does not optimize the odd levels.
