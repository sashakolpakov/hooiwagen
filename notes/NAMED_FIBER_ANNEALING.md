# Annealing by projections onto physical fibers

An energy-weighted physical tower can be cooled by testing named fibers of the original word. The sufficient condition below concerns the response to a single change of temperature. An operator can fix many other states, even states supported on disjoint sets of words, and still have the required response. This gives an alternative to the global overlap condition in [physical child preparation](PHYSICAL_CHILD_TOWER_PREPARATION.md).

## A uniform finite start and the temperature grid

Let $\Omega$ be a finite set of genuine nonzero words, $|\Omega|\le M$, with an integer energy $0\le E\le R$ and $R\ge1$. Write $\pi_\beta(f)=e^{-\beta E(f)}/Z_\beta$ and $\psi_\beta(f)=\sqrt{\pi_\beta(f)}$. For the original integral lattice with Gram matrix $G$ in a known integer basis, take an incumbent $U$ from any nonzero basis vector. Every word through $U$ has
$$
 |x_i|\le\sqrt{U(G^{-1})_{ii}}.
$$
Choose an integer $H\ge1$ above these bounds. The full basis-coordinate cube $[-H,H]^D$, minus zero, has a uniform reversible rank/unrank preparation and contains all global minima. One can take $M=(2H+1)^D-1$ and $R=\max(1,D^2H^2\max_{ij}|G_{ij}|)$. Only their bit lengths enter the grid. A rational Gram can first be scaled integrally. Other finite tower models may use their own uniform starting circuit and certified box.

Use natural logs in entropy calculations. Start at $\beta=0$, then at $\beta_1=1/(2R)$. From there multiply by $1+\nu$, where $\nu=1/[4(1+\lceil\log_2 M\rceil)]$, clipping the last step at an integer $\beta_*\ge\log(16M/\epsilon)$, $0<\epsilon\le1$. An integer binary-log upper bound suffices. The number of steps is
$$
 J=O\big((1+\log M)(1+\log R+\log(1+\log(M/\epsilon)))\big)
$$
when using the smallest such upper bound. All temperatures have polynomial bit length, including the denominators obtained by this rational recurrence.

Set $b_i=\langle\psi_{\beta_i},\psi_{\beta_{i+1}}\rangle$. Differentiating amplitudes gives $\|\partial_\beta\psi_\beta\|=\sqrt{\operatorname{Var}_\beta E}/2$. The infidelity of two real unit vectors with nonnegative overlap is at most the square of their intervening path length. The initial infidelity is at most $(\beta_1R/2)^2=1/16$. For subsequent intervals $[t,t']$, Cauchy–Schwarz gives
$$
 1-b_i^2\le\frac14\log(t'/t)\int_t^{t'} \beta\operatorname{Var}_\beta(E)\,d\beta .
$$
The integrand equals minus the derivative of the entropy $\log Z_\beta+\beta\mathbb E_\beta E$. Thus the sum over all subsequent steps is at most $\log(1+\nu)\log M/4\le1/16$. In particular $\prod_i b_i^2\ge7/8$. This uses no energy, size, or description of a winning shell. The final Gibbs law has mass at least $1-\epsilon/16$ on its minimum, by integral energy spacing. Both bounds hold with the same grid separately on every nonempty subset when using its own normalized Gibbs laws.

## What a named fiber does to the temperature change

A partition assigns a computable label $a(f)$ to each physical word. Suppose that given the label one can coherently prepare its normalized positive Gibbs amplitudes at the new temperature $\beta'$, with reversible encoding and no unrecorded multiplicity. On the full word space let $P_A$ be orthogonal projection onto the span of all those fiber vectors, whose supports are disjoint. Express the word in fiber coordinates, apply the inverse conditional preparation, test for its zero state, and undo the change of representation after restoring the conditional preparation. This realizes $P_A$ on a heralded branch. A phase flip instead implements $2P_A-I$ with the appropriate global sign. Each operation preserves the label, so a temporary label register can be uncomputed. Different partitions in a single step may correspond to crossed tower splits.

For any real function $g$, amplitudes of the form $\psi_{\beta'}g$ obey the exact identity
$$
 P_A(\psi_{\beta'}g)=\psi_{\beta'}T_Ag,\qquad
 T_Ag=\mathbb E_{\pi_{\beta'}}[g\mid a(f)].
$$
In particular the preceding normalized thermal state equals $\psi_{\beta'}d/\|d\|_{L^2(\pi_{\beta'})}$ for $d(f)=\exp((\beta'-\beta)E(f)/2)$. Its mean divided by this norm is the adjacent overlap $b_i$. The **first response** to a named projection is an ordinary partition ratio at that label,
$$
 (T_A d)(a)=Z_a((\beta+\beta')/2)/Z_a(\beta').
$$
Later responses are conditional expectations of this function. A reflection replaces $g$ by $2T_Ag-g$.

At step $i$ take a finite menu of products of the available projections and reflections. Write $u_j(f)$ for the resulting response applied to $d$. Every product is a contraction fixing $\psi_{\beta'}$ on the left and right, so $\mathbb E_{\pi_{\beta'}}u_j=\mathbb E_{\pi_{\beta'}} d$. Allow nonnegative weights $\alpha_j$ summing to one. Suppose there are $k_i>0$ and $0\le e_i<1$ with
$$
 |\,\textstyle\sum_j\alpha_j u_j(f)-k_i\,|\le e_i k_i
 \quad\text{on }\Omega .
$$
The target mean lies in the same interval. The physical operator $A_i$ averaging these products satisfies
$$
 \|A_i\psi_{\beta}-b_i\psi_{\beta'}\|
 \le b_i\,2e_i/(1-e_i).
$$
More generally a proved $L^2(\pi_{\beta'})$ error bound of $e_i\mathbb E_{\pi_{\beta'}}d$ about that mean gives the bound $b_i e_i$. This last condition needs its own price when used as a certificate.

Implement the average by preparing the index amplitudes $\sqrt{\alpha_j}$, applying the selected product using fresh heralding bits, and reversing the index preparation. The branch with zero index and all successful heralding bits implements exactly the convex average at scale one. Thus a single bounded run through the grid, with all its flags, has accepted output differing from $(\prod_i b_i)\psi_{\beta_*}$ by at most
$$
 E_{\rm err}=\sum_i 2e_i/(1-e_i).
$$
This follows by telescoping contractions on the ideal states. The same proof adds the sum of per-step operator implementation errors. The **unconditional** probability of all flags and a real minimum is at least
$$
 \big(\sqrt{7/8}\sqrt{1-\epsilon/16}-E_{\rm err}\big)_+^2 .
$$
On success the normalized state is within $2E_{\rm err}/\sqrt{7/8}$ in vector norm of the ideal cold state, provided the success branch is nonzero. Each step costs its compiled menu and conditional preparations to the prescribed precision. Explicit multiplexing by executing all written branches conditionally costs at most the sum of their lengths and circuit costs. No partition-function ratio of the full root is required.

A sufficient input test uses a finite inventory of attainable or safely overapproximated response types. Supply computed bounds on each first conditional ratio for each type and on subsequent conditional transfers of the library functions. For example, if $g$ depends only on a type $t(f)$, an augmented named-fiber partition split by $t$ gives the probabilities needed to average $g$. The representation must certify these transfers for **all** labels represented by a type. Computing a single favorable label is insufficient. Propagate intervals through each menu word, including the signed differences for reflections. For fixed $e_i$, the inequalities for the convex weights and $k_i$ are a linear feasibility problem using the lower and upper endpoints. One can impose $k_i>0$ by maximizing it subject to the inequalities and checking for a positive optimum. With rational interval endpoints the feasible weights have bounded LP bit complexity. The bit length of the enclosing bounds, or a common rescaling giving bounded mantissas and chargeable exponents, is part of this certificate. In particular an exponentially large *log* response cannot silently be converted to an explicit rational of the same bit length. Exact structural proportionality is another sufficient test, illustrated below. There is no general theorem that all native inputs admit small response inventories or useful products.

There is a bit-stable form of this LP when the menu uses projections and the represented profile rows have positive entries $u_{tj}$. Suppose their logs have chargeable bit lengths and can be evaluated to prescribed additive error. This includes a finite transfer by positive type probabilities with chargeable log evaluations, using log-sum-exp and exact zero flags. Put $M_j=\max_t u_{tj}$ and $v_{tj}=u_{tj}/M_j$. Any feasible original mixture gives $x_j=\alpha_jM_j/k_i\le1+e_i$, by evaluating at a maximizing row and using positivity. Conversely, solve
$$
 0\le x_j\le2,\qquad
  \left|\sum_j x_j v_{tj}-1\right|\le e_i .
$$
From a solution set $\alpha_j$ proportional to $x_j/M_j$. The common proportionality factor is the required $k_i$. For $K$ menu words, additive $\tau/(2K)$ interval precision on the $v_{tj}\in[0,1]$ costs at most $\tau$ in any row. An interval LP with a relaxed tolerance $e_i+2\tau$ both finds a mixture given feasibility at $e_i$ and certifies its actual error with that slack. Compute each $v_{tj}$ from a difference of logs, truncating small positive values to the given interval accuracy. Recover the $\alpha_j$ by normalized log-sum-exp of $\log x_j-\log M_j$, omitting zero coefficients. A coefficient below a prescribed operator tolerance can be truncated with total contraction error bounded by the total discarded and renormalized weight. This prices even exponentially large log responses by their bit lengths. Signed reflection menus can use the earlier bit-certified LP or a separate conditioning argument.

### Clipping the response at a measured physical energy

The response itself can be bounded on every word for the purposes of the test, including for signed reflections. The physical circuit is unchanged. Put $u=\beta'-\beta$ and let $\mu=\min_\Omega E$ for the proof only. At a positive grid step let $\bar d=\exp(u(E-\mu)/2)$. For $\widetilde Z(t)=\sum_f e^{-t(E(f)-\mu)}$, Hölder's inequality gives $\widetilde Z((1-a)t)\le M^a\widetilde Z(t)^{1-a}$ for $0\le a\le1$. As $\widetilde Z(t)\ge1$ and $2u/\beta'\le2\nu$, it follows that
$$
 \mathbb E_{\pi_{\beta'}}\bar d^4
 =\widetilde Z(\beta'-2u)/\widetilde Z(\beta')
 \le M^{2u/\beta'}\le e^{1/2}.
$$
The first step instead has $uR\le1/2$ and $\bar d\le e^{1/4}$. These bounds control the upper tail even when a hot word has an enormous raw response.

For $\beta>0$, a sample from $\pi_\beta$ has $\beta(E-\mu)\le\log(16M)$ except with probability $1/16$. A previous accepted state within $1/16$ in total variation therefore supplies this bound with probability at least $7/8$. Take the median $\widehat E$ of $O(\log(2J/\eta))$ fresh physical energy readings from that state. On the resulting good event,
$$
 1\le c=\exp(u(\widehat E-\mu)/2)\le2 .
$$
At the first step use any physical energy, since $uR\le1/2$. Previous preparations can be replayed with their saved classical choices. If preceding bounds keep the joint success bounded below and the normalized state within $1/16$, the expected cost of each needed copy is at most a constant times one complete prefix run. Bounded repetition with the usual logarithmic failure budget gives total calibration work at most a quadratic factor in schedule length, times the compiled per-stage costs and logarithms. Inductively one can ensure this condition by budgeting the total response and circuit errors as a sufficiently small constant. The calibration applies to the full Gibbs path being approximated. For separate component certificates with different unknown minima, use a common certified energy center valid on those components or perform their calibration separately when they are accessible.

Define
$$
 r=\exp(u(E-\widehat E)/2),\qquad r_K=\min(K,r).
$$
On the good event $\|r\|_2\ge\mathbb E_{\pi_{\beta'}}r\ge1/2$ and $\mathbb E_{\pi_{\beta'}}r^4\le e$, so $\|r-r_K\|_2\le2/K$. Here and below the norm is at $\pi_{\beta'}$. Suppose that the responses of the menu to $r_K$ admit a convex combination within absolute error $\tau$ of some constant on all represented physical types. Writing $\mathcal T$ for the resulting contraction on relative amplitudes, $\|\mathcal T r_K-\mathbb E r_K\|_2\le2\tau$. Since $\mathcal T$ preserves the mean and has norm at most one, $\|\mathcal T r-\mathbb E r\|_2\le2\tau+4/K$. On dividing by $\|r\|_2$, this gives the actual step error
$$
 \|A_i\psi_\beta-b_i\psi_{\beta'}\|\le4\tau+8/K .
$$
Choose $K=O(J/E_{\rm err})$ with a sufficiently large constant and $\tau=O(E_{\rm err}/J)$ with a sufficiently small one. The sampled centers and any fitted coefficients are fixed for subsequent circuit uses. The sufficient requirement is that the acquired clipped-response test succeeds at these centers. A certificate in mean square instead of sup norm can be used if its evaluation is separately priced.

Every intermediate clipped response has magnitude at most $K3^\ell$ after a word with $\ell$ conditional reflections, by the triangle inequality for the sup norm. It takes only $O(\ell+\log K)$ integer bits. Types and transfers must still be priced, but the LP can use an absolute slack in ordinary fixed precision. At the first projection each named clipped response needs just the midpoint partition below $E=\widehat E+2\log K/u$ and the new-temperature partition above it, divided by the full new-temperature named partition. The integer-energy cutoff can use an approximate log and a slack in $r_K$ near the boundary, or be chosen as an integer first and the corresponding clipping level computed. For integer-line fibers the truncated sums have the same interval algorithm as the full sums below. Huge factors such as $e^{-u\widehat E/2}$ are combined in log arithmetic before conversion to bounded values. Truncation applies to this *test*, so none of the cheap physical projections implements an exponentially severe diagonal rejection.

## A spectral certificate from partial pair switches

Here is an alternative for two physical partitions $A,B$. At fixed $\beta'$ write $W_{ab}$ for the raw Boltzmann mass on the intersection, $r_a,c_b$ for its row and column sums, and omit empty labels. With genuine conditional preparations, the inner-product matrix of their fiber vectors is
$$
 \Xi_{ab}=W_{ab}/\sqrt{r_a c_b}.
$$
On row labels the reversible two-update chain has transition matrix with entries $\sum_b (W_{ab}/r_a)(W_{a'b}/c_b)$. It is similar to $\Xi\Xi^\top$.

Take any two active row labels $a,a'$. On a set of probability at least $\gamma$ under their independent normalized Boltzmann completions, assume a written pair switch preserves the ordered row labels, exchanges the two $B$ labels, raises total energy by at most $D_0$, and has at most $\kappa$ preimages. Let $P_a(b)=W_{ab}/r_a$. The good source mass having first $B$ label $b$ is bounded by $P_a(b)$. Its weighted image bound is $\kappa e^{\beta'D_0}P_{a'}(b)$, since the second image label is $b$ and the two row normalizers are unchanged. Summing gives
$$
 \sum_b\min(P_a(b),P_{a'}(b))\ \ge\ \gamma/(\kappa e^{\beta'D_0})
 =g
$$
for $\kappa e^{\beta'D_0}\ge1$. The same conclusion holds using $1$ in the denominator when the proved factor is smaller. The good domain can be a proper fraction of the row pair. Certifying its measure, the congestion, and the energy bound is part of the switch hypothesis.

The row-to-column kernel contracts total variation on zero-sum differences by at least the factor $1-g$, by the common-mass coupling. Composing with the return kernel preserves this upper bound. Thus all nonconstant eigenvalues of the two-update chain are at most $1-g$, and the only singular value one of $\Xi$ is the stationary one. These arguments can be applied within each invariant component.

For completeness, implement the stationary projector to operator error $\xi$ by first projecting into the $A$ space. On the span of the two fiber spaces, $W=(2P_B-I)(2P_A-I)$ has eigenphases $\pm2\arccos\sigma$ for principal cosines $\sigma$; unmatched directions have phase $\pi$. The common stationary line has phase zero. Preprojection excludes the other zero-phase space orthogonal to both fiber spaces. For every remaining nonstationary phase, $|\sin(\phi/2)|\ge\sqrt g$. A uniform-index controlled-power test, followed by unpreparation and heralding on zero, implements $L^{-1}\sum_{j=0}^{L-1}W^j$. With $L=\lceil2/\sqrt g\rceil$ it has modulus at most $1/2$ on these phases and acts identically on the stationary space. Repeating $\lceil\log_2(1/\xi)\rceil$ tests prices a stationary projection in $O(g^{-1/2}\log(1/\xi))$ primitive reflections. Applying these projectors on the explicit grid above gives the stated overlap and first-shell success, with $\sum_i\xi_i$ added to the error. Reusing the two child partitions that only distinguish the same conserved native key generally leaves many stationary components. A marginal discrepancy at that key does not provide this gap. [Szegedy, bipartite walk spectrum](https://arxiv.org/abs/quant-ph/0401053) · [Wocjan and Abeyesinghe, quantum samples along a chain of stationary laws](https://arxiv.org/abs/0804.4259)

## All-height conditional operations in integer directions

On the original basis-coordinate cube, choose any written nonzero integer direction $v$. Label affine $\mathbb Z v$ cosets by Smith coordinates, including torsion if $v$ is nonprimitive. Within a named fiber the word is $x_0+jv$ for integers in one interval, with at most one index removed to exclude the zero word. From a representative the interval and its coordinate-wise cap are computed by integer arithmetic. The squared energy $Q(j)$ is a convex quadratic. Its minimum $m$ on the allowed indices follows from the nearest integers to its vertex, the two endpoints and the neighbors of the removed index, after clipping to the interval.

Here is a polynomial bit-cost partition and preparation algorithm independent of the numerical cube width. Use uniform indexing at $\beta=0$. For positive rational $\beta$, normalize weights by $e^{\beta m}$ and discard $\beta(Q(j)-m)\ge L$, with $L$ an integer above $\log(\text{length}/\xi)+1$. The lost weight relative to the minimum weight is at most $\xi$. Each bucket $b\le\beta(Q(j)-m)<b+1$, $0\le b<L$, is a union of at most two integer intervals before the exclusion, with endpoints obtained by exact comparisons and binary search on monotone pieces. Approximate $e^{-b}$ by a positive rational to relative error $\xi$ and approximate $e^{-z}$ on $0\le z\le1$ pointwise to relative error $\xi$ by a Taylor polynomial of degree $O(1+\log(1/\xi))$. Choose the errors below $1/4$ to retain positivity. The resulting rational weights have exact prefix sums via sums of powers of $j$, up to twice the polynomial degree. Bit lengths are polynomial in the input, $\log H$, the rational temperature precision and $\log(1/\xi)$. In particular large coefficients that cancel inside a bucket require that many guard bits, still polynomial since all rational polynomial degrees and input coefficient bit lengths have been charged. Conditional bit rotations and their inverses prepare a clean state with vector error $O(\sqrt{\xi})$ uniformly over nonempty names. Finite gate errors can be budgeted over the $O(\log(1+H))$ bit rotations. This supplies a genuine always-accessible menu for any written polynomial number of directions. Bounding their combined cooling response remains an additional problem.

## Invariant components and a growing lattice class

Suppose the menus preserve $\Omega=\bigsqcup_j \Omega_j$. A uniform warm start assigns squared norm $w_j=|\Omega_j|/|\Omega|$ to each component. On every component whose minimum is global, apply the response criterion with its own scalar $k_{i,j}$ or the switch criterion internally, uniformly bounding the error sum on those components. No component need be identified during the projections. Orthogonality gives the preceding unconditional probability bound multiplied by the total $w_j$ of the good components. Other components can fail all tests. If energy-preserving symmetries act transitively on the components all have the same minimum. A componentwise conclusion for finding a minimum need not yield a uniform state across all components.

There is an original rank-one cyclotomic class where one pass of the conditional operations per temperature gives *exactly* constant response in every component while the whole walk has spectral gap zero. Take a scalar extension of a lower ideal $M_0$ from a dyadic cyclotomic field $F$ to $K$ of relative degree $d$, in the ordinary coefficient norm and its power-basis slots. The ideal is the orthogonal sum of $d$ independent copies of $M_0$ as integer lattices. Use a symmetric finite slot box containing every true slot minimum and include every nonzero tuple in the product box. For each word, keep fixed its first occupied slot $c$ and the sign of the first nonzero coefficient there. At a slot update, condition on the other slots and these two labels. Each component is a product of fixed zero slots, one signed nonzero slot, and unrestricted later slots. The energy adds. Consequently $e^{(\beta'-\beta)E/2}$ factors, and projecting once in each slot replaces each factor by its conditional mean. The final response is constant throughout the component. All $2d$ components contain global minima, since a minimum or its negative may be placed in the designated slot with the others zero. Their relative partition functions can vary with $c$. The full product of reflections or projections preserves $2d$ distinct stationary directions, even though the componentwise preparation has constant joint first-shell probability.

For heterogeneous orthogonal slots, the minimum may belong to an unknown slot. Choose the first slot of the order uniformly, or try all cyclic orders. With probability at least $1/d$ the first slot is one attaining the global minimum. Its symmetric box has at least three admissible words, including zero and both signs of a minimum. Under the full product warm start conditioned only on the tuple being nonzero, that slot is therefore occupied with probability at least $2/3$. On this event the observed first-occupied-slot and sign component contains a true minimum, and the response is constant there by the same factorization. The resulting lower bound on good initial mass is $2/(3d)$ regardless of other slot cardinalities, metric heights or the location of a winning slot. It uses no comparison of their separate minima.

For instance, fix $F=\mathbb Q(\zeta_8)$, $M_0=(17,\zeta_8-2)$ and allow arbitrarily large dyadic $d$. Evaluation uses weights $1,2,4,8$ modulo $17$ and $X-2$ gives an input incumbent of energy five. Nonzero signed unit digits of energy at most four cannot meet the check, since the largest nonzero power of two exceeds the sum of all smaller distinct powers and their sum in magnitude is at most fifteen. A single coefficient of magnitude two at energy four also misses. Thus the true minimum is five and every minimum lies in $[-2,2]^4$ per slot. Enumerating at most $5^4=625$ slot words gives all needed named Boltzmann lists. The uniform initial product minus zero uses ordinary rank/unrank. The class has mixed lower-field minimizers at every degree, and the high-degree lattice is a scalar extension of the base ideal. General native prime ideals at high degree do not have this slot factorization.
