# Routing a prime check through a parity register

A physical move can change a parity bit and add a parity-dependent amount to a native prime check. Following a short closed parity path can change the prime check while restoring the entire parity register. The theorems below identify when such paths exist, give a spectral bound, and use them to prepare a native state if the moves lift to physical words. A walk on labels alone gives no circuit for moving a physical word.

Let $n$ be dyadic, let $\omega\in\mathbb F_p$ have order $2n$, and put $h=(1,\omega,\ldots,\omega^{n-1})$. The parent check is $r=\sigma(x)=h\cdot x\bmod p$, with target zero. The sign convention also covers a difference of two child syndromes. Write $P=\ker(\sigma:\mathbb Z^n\to\mathbb F_p)$.

## The native rotation walk

For *every* $s\in\mathbb F_p^\times$, on $\mathbb F_p$ stay put with probability $1/2$ and otherwise add $s\omega^j$ for uniform $0\le j<2n$. Its spectral gap is at least
$$
                  g_0=\frac{4p^{-2/n}}{n}.
$$
Indeed for each nontrivial additive character $t$, set $z_i=\operatorname{center}_p(ts\omega^i)/p$. The nonzero vector $z$ and its signed coefficient rotations belong to the lattice $\mathbb Z^n+\mathbb Z h/p$ of covolume $1/p$, using any integral lift of $h$. The first $n$ rotations are rationally independent by irreducibility of $X^n+1$. Their volume is at least $1/p$ and at most $\|z\|^n$ by Hadamard. The Fourier eigenvalue loss is the rotation average of $\sin^2(\pi z_i)$, at least $4\|z\|^2/n$. Thus in the hard interval $p\le2^{n/4+1}$ the gap is inverse polynomial. A rotation-invariant mixture of jumps inherits this lower bound times its nonzero jump probability.

## An exponentially large binary payload

Let $y\in\mathbb F_2^d$. The written reversible moves include
$$
 T_i(r,y)=(r+c_i(y),y\mathbin\oplus e_i),\qquad 1\le i\le d ,
$$
and their inverses. Their prime increments are written multilinear polynomials of degree at most $D$ over $\mathbb F_p$ on Boolean inputs. Suppose the symmetric lazy move law is invariant under conjugation by a supplied rotation
$$
                  (r,y)\longmapsto(\omega r+b(y),\pi y)
$$
with $\pi$ a permutation of the payloads. Each required move and its inverse has probability at least $\theta>0$; conjugated moves have the same probabilities. The base law is uniform-stationary, since every move is a bijection. One may include the conjugates explicitly when these are actual available moves. Their number, evaluation costs and $\theta^{-1}$ are charged.

Check the following multilinear functions on Boolean inputs:
$$
 c_i(y)+c_i(y\oplus e_i),\qquad
 c_i(y)+c_j(y\oplus e_i)-c_i(y\oplus e_j)-c_j(y).
$$
They are the prime changes along a two-step repeated flip and a commutator square, respectively. If all vanish, following bit flips from $0$ to $y$ defines a potential $\phi(y)$ independent of the order or backtracks. Indeed the square relations permit interchanging adjacent distinct flips and the two-step relations permit cancellation. Then $c_i(y)=\phi(y\oplus e_i)-\phi(y)$. Any written record made from these flips or inverses, starting in a known $(r_0,y_0)$, has prime value $r_0+\phi(y)-\phi(y_0)$ determined by its endpoint. Additional generators must satisfy the same potential equation to inherit this cut. A canonical bit path evaluates $\phi$ in at most $d$ steps. Pricing the set of endpoints satisfying this scalar equation can still require work. For example a linear potential gives a subset-sum equation.

Otherwise choose a nonzero checked function, and call it $s(y)$. Its closed template has length $L\le4$. It is nonzero on at least $\rho=2^{-D}$ of the Boolean points. To see this, take a monomial of maximal degree with nonzero coefficient. Fix the variables outside that monomial arbitrarily. Its coefficient survives, so the resulting multilinear function is nonzero at some assignment to the remaining variables. This also finds a witness $y_*$ by trying at most $2^D$ assignments after fixing the other variables to zero. For explicit multilinear coefficient lists, the checks themselves require only flips $y_i\mapsto1-y_i$, additions and comparisons. If the input representation instead requires polynomial identity testing or multilinear expansion, include that cost.

**Gap.** The coupled label walk has spectral gap at least
$$
 \min\left(g_B,\ 
  \frac{16\rho\,p^{-2/n}/n}{2(L/\sqrt{\theta}+2/\sqrt{g_B})^2}\right),
 \qquad g_B\ge2\theta ,
$$
where $g_B$ is the ordinary payload-walk gap. The last inequality is the Boolean cube Poincaré bound, since every coordinate flip has probability at least $\theta$. This estimate has no factor $2^d$.

For the proof, translations in $r$ commute with every move in the law; this is required of any additional generators as well. Separate the additive characters of $r$. At nonzero $t$, take a test function $e_p(tr)z(y)$ with $\mathbb E_y|z|^2=1$. Write $\mathcal E$ for its nonnegative Dirichlet energy, half the mean squared one-step change. The triangle inequality for absolute values gives $\operatorname{Var}_y|z|\le\mathcal E/g_B$. Apply all $2n$ rotated templates to a uniform payload. If $a(y)$ denotes the rotation-averaged squared phase loss $|1-e_p(t s_{\rm template}(y))|^2$, then $0\le a\le4$. Its mean $H$ is at least $16\rho p^{-2/n}/n$ by the rotation-walk lemma, since the rotated base payload is uniform and the voltage of a closed path is multiplied by $\omega^j$. Telescoping the phase differences around each path gives
$$
                 \mathbb E_y a(y)|z(y)|^2\le 2L^2\mathcal E/\theta .
$$
Every intermediate payload is uniform, and every specified edge costs at most the full one-step squared change divided by $\theta$. Finally $\|1-|z|\|_2^2=2(1-\mathbb E|z|)\le2\operatorname{Var}|z|$. Apply the triangle inequality to $\sqrt a$ and $\sqrt a\,|z|$ to get $\sqrt H\le L\sqrt{2\mathcal E/\theta}+2\sqrt{2\mathcal E/g_B}$. The zero prime-character sector has the base gap. This proves the estimate. A trivial potential and additional drift-generating moves are compatible; in that case the potential describes only the subwalk on which it was certified.

## Exact coherent physical repair

Suppose a finite physical grade $\Omega$ has a clean uniform preparation, $r,y$ are computable on its words, and each move needed by the following paths is an input-priced reversible **physical permutation** lifting the indicated label transition and preserving the grade. The rotation or its conjugated templates must also be executable on physical records. No count at $r=0$ is assumed. In the nonzero branch above one can prepare the uniform state on the native words with no prime-residue postselection.

At the witness $y_*$ the closed template changes the prime residue by $s=s(y_*)\ne0$. Each rotated template realizes $s\omega^j$ at $\pi^j y_*$. Conjugate it by a bit path from $y_*$ to $\pi^j y_*$ and its inverse to get a closed path at $y_*$ with the same voltage. Translation in $r$ commutes with these paths. This costs at most $2d+4$ moves per signed prime increment, counting any extra implementation cost for conjugated moves separately. For an arbitrary payload, similarly travel to $y_*$ and return with the inverse path.

To correct any residue $r$, compute integers $a_i$ with $\sum_i a_i\omega^i=-r/s\bmod p$ and bounded one-norm. One full-rank **sublattice** of $P$ generated by vectors of length at most $L_0$ suffices. Apply nearest-plane rounding to the vector $([{-r/s}]_p,0,\ldots,0)$ in that sublattice and take the residual. Its squared length is at most $nL_0^2/4$ by Gram–Schmidt, hence $\sum|a_i|\le nL_0/2$. On this ordinary native ideal, irreducibility of the signed rotation makes the canonical filtration a single block. The released adapted-vector routine B(b) gives $n$ independent vectors with $L_0\le16n p^{1/n}$ at its charged quasipolynomial preprocessing cost. An independently obtained sufficiently short vector also supplies all its independent rotations. Verify membership, lengths and rank before use. The raw residue bound is polynomial throughout the hard interval. [Filtration justification](HN_LINE_EXPOSURE.md) · [Adapted-vector bound and basis cost](TOTAL_COOLING_BOUND.md)

Execute the signed cycles according to $a$. The trip to $y_*$ cancels on the return, so the result has the original payload and zero prime residue. For each pair $(r,y)$ the circuit depends only on these labels and implements a bijection of its whole physical fiber onto the fiber $(0,y)$. Compute $r$ into a retained register before repair, uncompute the payload from the output and clear the route using those stored labels. Starting from the uniform physical grade gives exactly the product of a uniform residue register and a uniform native physical word. Inverse Fourier transformation clears the residue register. The cost is polynomial in the input bit lengths, $d,2^D,n,p^{1/n}$ and the supplied move costs, in addition to adapted-vector preprocessing and the original grade preparation. A scan of priced positive grades may include the first occupied one. The algebraic construction does not assert that an arbitrary grade admits the required physical moves.

There is a quantitative partial-permutation version. Suppose every oriented edge in a route and its inverse are implemented by a tested partial bijection, missing at most an $\epsilon$ fraction of the records in their respective endpoint fibers. For a nonempty component assume both endpoint coverage inequalities for all required label edges; with $\epsilon<1$ this also propagates nonemptiness. Along a path of length at most $H_0$, neighboring sizes are within a factor $(1-\epsilon)^{-1}$ and the fraction lost on either full path is at most $\alpha=H_0\epsilon(1-\epsilon)^{-H_0}$. This follows by charging the number of failed intermediate records to the source using injectivity. Retain the flags and postselect success. For each native $x'$ let $m(x')$ count the starting residues whose inverse route exists. Then $\mathbb E_{\rm native}m/p\ge1-\alpha$. If $N$ is the native count, $pN/|\Omega|\ge(1-\epsilon)^{H_0}$. After a uniform-residue projection the joint success and squared physical fidelity obey
$$
 \frac{pN}{|\Omega|}\mathbb E_{\rm native}(m/p)^2
 \ \ge\ (1-\epsilon)^{H_0}(1-\alpha)^2,\qquad
 \frac{(\mathbb E_{\rm native}m/p)^2}{\mathbb E_{\rm native}(m/p)^2}
 \ \ge\ 1-\alpha
$$
when $\alpha\le1$. No amplitude is claimed for a missing route. Failed checks on actual records and arbitrary local Gibbs weights are separate from the unweighted label gap. For Boltzmann reweighting with conditional operations, physical capacities must be compared at the specified temperatures. [Physical fiber projections](NAMED_FIBER_ANNEALING.md)

## Sparse defects in parity profiles

A different consequence can be used with scalar Fourier transfers, without rerouting any physical word. Let each prime residue have a profile $G(r)=(g(r,y))_y$, with arbitrary integer entries. Assume that for some unknown $s\ne0$ the average over $j$ of the number of prime rows differing between $G(r)$ and $G(r+s\omega^j)$ is at most $K$. Treat each complete profile as one color. Applying the lazy-walk Poincaré inequality to each color indicator and summing gives
$$
 1-\sum_C (|C|/p)^2\le K/(2p g_0).
$$
The left side is at least one minus the largest color density. Thus one background profile occurs except on at most $k=\lfloor K/(2g_0)\rfloor$ prime rows. Any conservative integer upper bound on $k$ may be used. The entries on the exceptional rows and the background as a function of $y$ can be arbitrary.

The premise may compare $G(r+s\omega^j)$ with an unknown column permutation of $G(r)$, of order dividing $e$ coprime to $p$. Repeating the same shift $e$ times yields the original premise for step $es$ with budget $eK$. The permutation can depend on $j$, but must be fixed for that shift; a parity translation has $e=2$. Equivariance under signed rotation of the original histogram lets a single unknown translation bound imply the same bound over its rotated copies. These fixed-shift assertions do not apply to a prime increment whose sign changes when the payload changes; the preceding cycle test addresses such increments.

For each queried parity prefix or other physical mark with a priced linear profile reading, write $g_S(r)$ for its aggregated integer histogram. At most $k$ exceptions remain after this linear aggregation. A scalar Fourier query at prescribed nonzero $t$ gives $\widehat g_S(t)=\sum_{r\in E}d_r\zeta^{tr}$, where $\zeta=e^{2\pi i/p}$ and the nonzero integer $d_r$ are the deviations from its background. One can find these exceptions by complex Prony even when their weights exceed $p$. If $p\le2k+1$ charge a direct summation. Otherwise take queries $t=1,\ldots,2k$, avoiding frequency zero, and bound $|d_r|\le H$ with charged $\log H$. Such a bound follows, for instance, from a total absolute path weight. At true support size $a$, the $a$-square leading Hankel matrix has factorization $V\operatorname{diag}(d_r\zeta^r)V^\top$, where $V_{ir}=(\zeta^r)^i$ for $0\le i<a$. The nodes have chord separation at least $4/p$. Lagrange interpolation bounds $\|V^{-1}\|\le a(2p)^{a}$, and the smallest singular value of this Hankel matrix is at least $\|V^{-1}\|^{-2}$. The larger top-level $k$-square Hankel has the same lower bound on its positive singular values using the two tall Vandermonde factors, or one can try all sizes $a\le k$, globally validating proposals as below. The all-zero spectrum gives an empty correction.

At the true size solve for the monic annihilating polynomial using this Hankel matrix. Its coefficients have absolute value at most $2^a$. To see that precision is affordable, on the circle of radius $1/(4p)$ about any true node the monic polynomial has magnitude at least $(1/(4p))^a$. A sufficiently finer coefficient error changes no root count in those disks by Rouché's theorem. Certified polynomial root approximation to a further $1/(8p)$ locates the node by its nearest angle among the $p$ equally spaced roots. The new integer residues can be used to recompute the Vandermonde factors accurately, then solve and round the integer weights. All input evaluations, solves and root approximations can use $\operatorname{poly}(k,\log p,\log(H+1))$ bits by the preceding conditioning bounds. For tested incorrect sizes, truncate ill-conditioned solves and impose the same precision, node-separation and integer-height budgets. Under the model the true size passes.

With the known augmentation $A_S$ set $b_S=(A_S-\sum d_r)/p$, require it to be an integer, and return $g_S(0)=b_S+d_0$ with an absent correction interpreted as zero. A candidate model can be checked with fresh uniform nonzero primitive conjugates. Matching augmentation and primitive spectrum uniquely identify the integer histogram. A nonzero residual has nonzero integral cyclotomic norm and is detected at least half the time at absolute precision inverse polynomial in a written *numerical* bound on its conjugate magnitudes. Only the log of that bound enters the bit cost. Budget probes across all possible prefixes (their logarithmic number is at most the written register length plus one) and all candidates when using this check in a coherent circuit with fixed randomness. [Earlier conjugate test](NATIVE_JUMP_DIRECTION_SEARCH.md) · [Aggregate native marks](AGGREGATE_NATIVE_MARK_READOUT.md)

Nonnegative native prefix counts supply the normalized pure state by reversible binary conditional rotations. This prices the physical word itself when the register is an injective physical encoding and its prefix transfers are supplied. For an auxiliary parity register alone it prepares its native marginal; filling the corresponding word requires a further physical operation. The common sparse-profile hypothesis makes the price uniform over all prefixes without enumerating the parity alphabet. It can fail on general physical windows. A failed histogram model is not a certificate that a shell is empty.
