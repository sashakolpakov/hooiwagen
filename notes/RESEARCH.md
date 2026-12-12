## A free graph suffices for the unrestricted problem

At fixed ring rank \(r\), a deterministic polynomial-time reduction sends an arbitrary integral invariant metric and nonfree module to the coefficient-norm problem on \(\{(x,e): e=Hx\bmod Q\}\), of free ring rank \(2r\), over the same field. Here \(Q\) is dyadic, \(H\equiv I\bmod 2\), and every minimizing graph vector decodes to an original minimum. The graph may be required to have \(\lambda_1<Q^\varepsilon\) for any fixed positive \(\varepsilon\). The rank-one odd prime of exponential numerical size becomes a rank-two graph with \(Q=O(n^5)\). One exact integral Hadamard fold reduces \(Q\) to \(Q/2\). Its child has an odd-norm word, and on the rank-one odd-index test even a minimizing word fails the integrality test for a second scalar-aligned fold. The remaining global task is exact optimization inside this dyadic graph. [Reduction, fold and recovery proof](DYADIC_GRAPH_LIFT.md)

## Exact block search and the remaining congruence

Let $L\subseteq E$ have index $M$, and let $N$ count ambient points through half the unknown squared minimum of $L$. At most $2d$ points share any original residue in dimension $d$. For a supplied obtuse superbase, a binary-code counting argument gives $N_E(4T)\le[(d+2)N_E(T)]^{O(1)}$ at every energy $T$. Exact homogeneous SVP therefore costs $\operatorname{poly}(d,M,S)$, including the cuts and all integer lifts. The same polynomial index bound holds for supplied totally unimodular kernels in positive diagonal metrics. On the dense native split-prime family, exponentially many original words below twice the minimum force exponential index in every such polynomial-size isometric chart. One-sided charts can instead cover a single minimizing ray. A graph majorant through a known incumbent is constructible. Coverage of an unknown minimum remains open. [Midpoint search and graph bounds](MIDPOINT_FACET_SEARCH.md) · [Integral flow and regular-matroid extension](REGULAR_LATTICE_SEARCH.md)

For a graph Gram matrix \(Q\ge G\) on the same lattice, put \(D=I-Q^{-1}G\). One query at a representative of \(Df\bmod L\) recovers a shortest word when \(f\) is a global minimum, with a separate nonzero closest-point test if the ordinary response translates to zero. A four-dimensional replay reduces 5,681 possible classes to 75 active ones and finds squared minimum one after the graph ball stopped at two. On the dense native prime family, enumerating every active class still costs exponentially many queries for a low-rank correction. A separate algorithm eliminates a primitive sublattice of short directions and solves the full integral fiber of each projected point. It gives a quasipolynomial total bound when one projected minimum is covered and the rank, index and chart distortion satisfy the stated bounds. [Price classes and native count](METRIC_PRICE_CLASSES.md) · [Short-direction quotient](SHORT_DIRECTION_QUOTIENT.md)

Repeated minimum-only replacement has a permanent plateau even from a regular generating pair of squared energies six and seven on a degree-16 prime ideal. An uphill intermediate reaches the original squared minimum five. A symbolic search covers arbitrary intermediate energies and joins in \(n^{O_s((k+1)^3)}\operatorname{poly}(S)\), after quasipolynomial preprocessing for general metrics, if all the words used by one derivation span \(k\) dimensions over \(\mathbb Q(\zeta_8)\). Length is unrestricted in this count. HNF-only derivations on almost all native primes require span dimension \(\Omega((n/\log n)^{1/3})\). The critical coverage question therefore concerns starting vectors with dense input-dependent coordinates. For every fixed-rank input, a prepared starting pool guarantees a successful derivation using polynomially many pair queries. Searching all those pair choices exceeds quasipolynomial time. Even the globally relevant vectors below \(1.99\) times the squared minimum can be exponentially numerous on these rank-one primes. [Search and exact replay](AGREEMENT_DERIVATIONS.md) · [Closure and native count](RELEVANT_AGREEMENT_CLOSURE.md)

Two known feasible vectors determine at most twenty rank-twelve child lattices on the rank-one prime input. Solve each child exactly and use every tied minimum as a possible next starting vector. The branching factor is independent of the field degree, so \(O(\log n\,\log^\ast n)\) adaptive rounds cost \(n^{O(\log^\ast n)}\operatorname{poly}(S)\), including deterministic acquisition of the initial vectors. Fixed original ring rank admits the same bound with rank-dependent constants. At degree 16 the first round gives squared length six and the second reaches the true minimum five. The total bound needed for unrestricted SVP still requires a guarantee that a shortest vector occurs within the allowed rounds. [Adaptive search, initialization and replay](ADAPTIVE_AGREEMENT_SEARCH.md)

For comparison trees with a root and at most one other parent, all leaf assignments at \(k=O(\log^\ast n)\) updates can now be covered jointly in \(n^{O(k+1)}\operatorname{poly}(S)\) time on the native prime. Agreement on a short sequence of Galois conjugates forces an explicitly computable lattice of small dimension. On almost all native primes, paths using only the standard HNF starting words and companions represent no nonzero word of squared length at most \(n\) at this depth. Input-dependent digit or fractional dual features have polynomial preparation cost and escape that counting argument. The unresolved step is minimum coverage by such features. An auxiliary composite modulus also implements this conditional cut directly in the original fixed-rank lattice and metric. [Agreement theorem, scope and exact checks](AGREEMENT_WINDOW_SEARCH.md)

On the single split-prime input, one can impose artificial comparisons between root evaluations while keeping the original congruence. Every bounded vector admits a multiplier whose discrepancy uses only the first \(O(\log n)\) coefficient positions on the native family. Searching all multipliers in a supplied \(a\)-parameter affine family and all \(s\) error amplitudes costs \(n^{O(1+a+s)}\operatorname{poly}(S)\) at polynomial energy. A second operation builds comparisons from known lattice words and switches trees. It searches \(k\le\log_2 n\) depth-two updates in \(n^{O(k+1)}\operatorname{poly}(S)\), even through intermediates without short integer representatives. On the degree-four prime \(41\), all six one-step paths from two standard generators give minimum ten. Two steps reach the original minimum seven; the least energy of any successful regular intermediate for the specified two trees is 65. The open step is to choose polynomial menus reaching a shortest word within sufficiently few updates on every input. [Multiplier search](MODULAR_SYMMETRY_SEARCH.md) · [Repeated cuts and exact replay](REPEATED_MODULAR_CUTS.md)

Every fixed-rank input also reduces to the exact intersection of two lattices that individually have full conductor towers. At rank \(r\) both are similar copies of a single rectangular coefficient lattice of rank \(2r\). A rational orthogonal reflection and a scaling impose the input congruences on the intersection, whose auxiliary coordinates vanish at every minimum. Each lattice gives the exact nonzero cost of a specified dyadic residue in polynomial time. The remaining cost is locating a *common* short vector. On single-prime inputs independent residue costs, even with matching moments, can leave exponentially many branches. At degree 128 a joint cut combines the prime equation with the autocorrelation forced by each branch. From a table of 341,503 records, seven refinements test 3,894 parity masks and recover every minimum of squared length four. [General intersection reduction](SYMMETRIC_GRAPH_INTERSECTION.md) · [Native search and joint cuts](SYMMETRIC_INTERSECTION_SEARCH.md)

A larger symmetric cube gives computable one-sided cuts that retain the original congruences. A polynomial-size matrix embeds the input in a subspace with an inverse-polynomial distance to every off-subspace integer word. At polynomial coefficient energy one can optimize any specified linear direction over an explicit convex relaxation in polynomial time, retain the resulting inequality and repeat. An adaptive Gaussian-ideal search certifies every smaller shell empty and recovers a minimum after thirteen directional prices. On dense split primes, any sequence of such halfspaces rounded only in the original coefficient grid takes exponentially many cuts to exclude every trial word on the negative shell. Small-modulus strips that use the original prime give exact positive and negative searches in small examples. On the dense negative examples their complete residue table has exponential width for both a ball and an individual shell. The global question is how to impose the original integrality conditions jointly while controlling the total search. For comparison, in scalar symmetric overideals exponentially many infeasible prefixes survive even with the original branch's integral profile span, exact local norms at $2$ and $p$, and common second moments. [Separated embedding and directional cuts](SEPARATED_SYMMETRIC_CUTS.md) · [Scope of scalar profile tests](JOINT_PROFILE_BRANCHES.md)

An original rank-one ideal $I$ can benefit from a symmetry possessed only by an overideal $E$. If $[E:I]=M$ and $E$ splits over a field of degree $m$, some shortest original vector occupies only $O(1+\log M)$ field blocks. A subset-sum collision constructs an original vector whenever a candidate occupies too many blocks. Alternatively, carry the original residue through each halving of the block table. Including the search for $E$, exact SVP takes $2^{O(m)}\operatorname{poly}(M,S)$ on these inputs. At $n=128,p=257$ the one-block minimum is 257, the original minimum is three, and a collision reduces an actual 64-block point to four blocks. Cuts from different such charts can be combined while preserving every minimum. On the dense split-prime family the index must be divisible by the exponential prime $p$, and the support-count cuts alone require exponentially many leaves to reach sublinear dimension. [Artificial symmetry, support cuts and the exact recurrence](ISOMETRY_TOWER_RECOGNITION.md#imposing-a-symmetry-while-retaining-the-original-congruences)

With a metric given by a positive sum of squared integral rows, compare against a nonzero lattice vector annihilated by the rows examined so far. Any strictly shorter vector improves an independent row. After at most $r$ choices the row values determine the vector, and the original congruences are checked exactly. Total work depends on the number of shorter row outputs. In rank one a separate algorithm can recover a hidden presentation of this kind from the Gram matrix and the root action. It gives quasipolynomial exact search when the squared coefficient lengths of its rows and the logarithm of its overmodule index are polylogarithmic. The dense split-prime family requires larger budgets. [Independent row comparisons](KERNEL_ROW_SEARCH.md) · [Hidden sparse-row recognition and its limits](HIDDEN_DIAGONAL_DOMINANCE.md)

An algebraic family of proposed coordinate changes can be searched at the original lattice energy. For $k$ shared parameters and total indicator degree $D$, a polynomial basis retains at most $\binom{k+D}{k}$ candidate words, including every represented word. This gives $n^{O(\log^*n)}\operatorname{poly}(S)$ search when $k=O(\log^*n)$, $D=n^{O(1)}$ and constructing the families fits the same budget. A degree-64 split prime illustrates a strict gain: varying one parameter recovers all 128 shortest vectors missed by the unmodified rank-one split. A certificate in characteristic zero bounds the coverage of prime-independent formulas, including repeated searches driven only by negative replies. Constructing families from the prime and root that always retain a minimum remains open. [Candidate selection and coverage bound](ALGEBRAIC_CHART_SEARCH.md) · [Half-degree children and exact replay](MODULAR_TENSOR_DIRECTIONS.md)

For a full coefficient module, repeatedly project to the even coefficients and take the Euclidean dual. Let $\tau_i$ be the least squared radius of a field-spanning frame at level $i>0$ and put $\tau_0=\mu(L)$. Starting at degree one, the algorithm computes every optimal frame and a shortest vector of the input in total $n^{O_r(1+\max_i\tau_i\tau_{i+1})}\operatorname{poly}(S)$ time. Each incorrect rounded dual pairing allows a signed correction that decreases squared error by a certified amount. On the single-prime family the first product already grows linearly. Independently, for every fixed $1<c<\sqrt e$, binary-form search on the input and its dual gives a quasipolynomial exact rank-one solver whenever $\mu(L)\mu(L^*)\le c^2$. [Proof and exact replay](PAIRING_SEARCH.md)

For a rank-one primal and dual pair with product $w=x\bar v$, one binary form can select their field line when $q(x)q^*(v)-(\operatorname{mean}|\sigma w|)^2<e/4$ with fixed slack. After the line is known, only prime factors common to $(w)$ and $(\bar w)$ can require allocation. An input-only bound pays for enumerating the product as well. Separately, low-dimensional intersections list certain divisors of every minimum's ideal without knowing the minimum. A degree-64 prime ideal has a single shortest orbit, all of whose members have norm $2\cdot67073\cdot48779777$; the last prime lies at one root and is invisible to every proper coefficient window in that selector. [Joint recovery and native example](CROSS_PAIR_RECOVERY.md) · [Partial cofactor selection](MINIMUM_COFACTOR_ROWS.md)

There is now a direct exact search for the primitive affine coset on graphs whose multiplier reduces to a degree-\(m\) subfield modulo \(Q/t\). Each active coefficient block pays at least the coarse graph minimum \(g\); a one-block witness has energy \(t^2g\). Ordinary SVP searches strict improvements on fewer than \(t^2\) blocks. The primitive kernel gap bounds the affine search by fewer than \(2t^2\) blocks. Dependence on the remaining modulus is polynomial in its bit length. [Support solver and Lean lemmas](BLOCK_SUPPORT_SEARCH.md)

For $H=I+MP$ and $4\mid M\mid Q$, the exact search can instead use the difference $(e-x)/M$. At $Q=M^2$ its squared-length cap is three for strict improvements and seven for a promised primitive coset. This gives polynomial total bit cost for scalar $P$ or matrix $P$ invertible modulo $1-X$. Both physical coordinates can be dense. On the compiled single-prime ideals the canonical difference itself has squared length $\Omega(n^3)$ for typical primes. [Directional search, affine recovery and compiler bound](WEIGHTED_GRAPH_STRIP.md)

There is a separate worst-case limit on choosing the direction itself. For most ideal classes, every nonzero integral scalar image of every nonzero point has squared coefficient length greater than \(n^{3/2-\epsilon}\), for each fixed \(0<\epsilon<1/2\). An image word can occur only if its principal ideal has a divisor in the input class. The count also covers polynomial-height promised primitive instances. [Scalar images and ideal classes](SCALAR_RESIDUAL_CLASSES.md)

On the native rank-one prime family, typical primes require \(\Omega(n/\log n)\) real coefficients for a shortest vector in every scalar-equivariant isometric signed-cycle chart. Packing integral autocorrelations proves this uniformly in the number of replicas and the coefficient extension degree. Diagonal pure tensor powers retain a weaker support lower bound at every order. A bounded-error quantum search represents a shortest vector as a sum of four integer vectors and tests their joint residue modulo the prime. It returns an exact witness in \(2^{(.140412+o(1))n}\) gates and \(2^{(.102803+o(1))n}\) bits and qubits, up to polynomial input and confidence factors. [Orbit-profile proof](ORBIT_PROFILE_RIGIDITY.md) · [Signed Johnson cap and gate accounting](SIGNED_JOHNSON_JOIN.md)

There is also a classical sampler for a new coefficient-ideal vector of squared length at most \(.067310n\) for every sufficiently large native dimension. Pairing consecutive words within their actual residue buckets takes \(2^{(.129922+o(1))n}\) time and space, up to polynomial factors, and allows a supplied forbidden set. Equal-weight differences have even energy. For exact recovery a modular recurrence that covers a minimum can instead be combined with an explicit affine digit decoder. [Syndrome sampling](BIRTHDAY_SYNDROME_SEARCH.md) · [Residue recovery and its coverage condition](SIGNED_JOHNSON_JOIN.md#recovering-a-minimum-from-its-coefficient-residues)

For \(n\ge4\), explicit \(\gamma_k\in\mathbb Z[\zeta_8]\) satisfy \(1+\gamma_k\bar\gamma_k=M=2^k\) for \(k=2,4,8,\ldots\). If \(H\equiv\gamma_k I\bmod M\) then a single integral transformation removes \(k\) bits and divides every squared length by \(M\). A quantum norm-one basis test recognizes arbitrary prefixes admitting a coefficient-lattice similarity. The resulting exact solver is quasipolynomial for \(Q/M=\operatorname{polylog}(S)\); an explicit prefix with \((Q/M)^2=O(\log^* n)\) gives \(n^{O(\log^* n)}\operatorname{poly}(S)\) time. Such a prefix can also be built into the unrestricted reduction, at a charged increase in the starting modulus. A uniform bound on the remaining search is open. [Multi-bit scalar fold](CYCLOTOMIC_SIMILITUDE.md)

For any modulus \(M\), set \(H=|L\bmod M|\) and take a certified upper bound \(U\ge\mu(L:M)\) in the coefficient metric. If \(H^{4U}\le2^n\), then \(\mu(L)=M^2\mu(L:M)\) and scaling a minimizer recovers the vector. Smith arithmetic checks the criterion even for composite moduli. The split-prime ideal with a single forbidden evaluation survives every such test. [Scalar division](ORBIT_PROJECTION_BOUND.md)

On that ideal, tensor phase states prepare the uniform ordered-word state with any prescribed residue in quasipolynomial time at length \(O(n^2)\). Its centered energy is \(\Theta(n^2)\). A linear-length signed walk, conditioned on zero residue, contains every minimum in its support and has constant probability of a nonzero vector of squared length at most \(n/4+1\). Efficient preparation at this length and a useful probability at the actual minimum are open. Polynomial-space quantum search takes \(2^{0.215n+o(n)}\operatorname{poly}(S)\). A classical four-list algorithm splits the odd coefficients of a shortest vector between two representatives and applies the same affine residue filter to their complementary syndromes. It gives bounded-error exact recovery in \(2^{0.1814n+o(n)}\operatorname{poly}(S)\) time with explicit exponential lists. [Phase states and polynomial-space search](AFFINE_PHASE_BRIDGE.md) · [Representation search](REPRESENTATION_JOIN.md)

For a full coefficient submodule of ring rank \(r\), choose \(m\mid n\) and compute the residual index \(\Delta_m\) after imposing the common block projection and the dyadic divisibility of each row. The algorithm tabulates each block's minimum energy for a specified vector of parity bits, additive syndrome and nonzero flag. Below the midpoint of the divisibility hierarchy, a pair of blocks contributes its binary sum. Above the midpoint, the blocks must agree. The syndromes add in both cases. This leaves one problem of half the length per step. Backtracking recovers a shortest vector.

Exact coefficient SVP and rational-target CVP take
\[
 (n/m)4^{O(r)}\Delta_m^4 2^{O(rm)}\operatorname{poly}(S).
\]
At rank one \(\Delta_m\) is odd and its power in the bound drops to two. With \(t\) consecutive spectral zeros modulo a polynomial-size split prime, the family in (5) satisfies \(\mu/g=\Omega(t)\) and \(\Delta_2\le p^t\). Consequently \(t=\lceil\log^*n\rceil\) gives unbounded ratio and total time \(n^{O(\log^*n)}\operatorname{poly}(S)\). [Ramified block transfer](RAMIFIED_BLOCK_TRANSFER.md)

If \(\Delta_m=1\) and \(m\ge2\), a shortest vector already lies in one block. An odd ideal from degree \(m\), extended to degree \(n\) with any additional dyadic ideal power, gives such inputs. Taking \(m\asymp\log n\,\log^*n\) yields rank-one families of ratio \(\Omega(\log n\,\log^*n)\) in total \(n^{O(\log^*n)}\) time. [Exact restriction to one block](RAMIFIED_BLOCK_TRANSFER.md)

At odd primes one can impose a zero syndrome or enumerate allowed block tuples. With odd index \(a\) and \(b\) tuples modulo block shortenings, the combined work factor is \(\gcd(a^2,b)\), computable without factoring. Even when both choices are expensive, a small Fourier support can force a shortest vector to lie in \(p(L:p)\). This gives an exact reduction for an exponentially large split prime superimposed on the consecutive-zero family. [Split-prime descent](SPLIT_PRIME_DESCENT.md)

One remaining rank-one instance already has ordinary coefficient energy and a single equation \(f(\omega)=0\bmod p\). For almost all split primes \(2^{n/4}\le p<2^{n/4+1}\), its minimum is between \(n/64\) and \(n/4+1\), and every proper block size gives \(\Delta_m=p\). A uniform solver must recover a minimum-length relation on these inputs. [One-prime proof](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

On that one-equation instance, take the largest dyadic \(m\) with \((9B)^m\le p^2\), for \(B=n/4+1\). The child prime ideal admits unique decoding up to \(B\) using the released determinant-scale decoder. A residue query thus returns its short block and energy in quasipolynomial time. The remaining search has \(O(\log n)\) residue variables, one linear equation over \(\mathbb F_p\), and exact local costs. Simple postselection on the uniform coefficient ball has exponentially small mass for almost all such primes. [Reduction and quantum state preparation](SPLIT_PRIME_DESCENT.md#the-single-forbidden-root-as-a-sum-of-logarithmically-many-residues)

Lean checks the dyadic polynomial splitting, both divisibility cases, and coefficient and Hamming-weight identities. The Python implementation checks the finite-table recurrence with witness recovery against 120 exhaustive instances. It independently verifies a rank-two minimum of \(6\) over all 6,865 points in the winning integer ball. [Lean lemmas](../formalization/RamifiedBlockTransfer.lean) · [Exact replay](../code/experiments/ramified_block_transfer.py)

## Form descent

At ring rank one, put \(g=(\det G)^{1/n}\). For each fixed rational
\(c<\sqrt e\), exact SVP has a quasipolynomial quantum algorithm
when the squared minimum \(\mu\le c g\). At a conductor edge an integral
binary form of logarithmic degree vanishes on every point up to this
threshold. Its field-rational zeros give at most that many saturated
child lines. Semistability propagates the determinant inequality to
every child. This also solves the rank-two projection example below.
The general rank-one case includes \(\mu/g=\Omega(n)\).
[Binary-form descent](BINARY_FORM_DESCENT.md)

At rank one, coupling the form to its complex conjugate extends the
guarantee to every fixed rational \(c<\sqrt e\,\exp(2^{-40})\).
Hasse coefficients cut the low-multiplicity zero curves to finitely
many points. The other curves miss a computable spherical cap at
every embedding, allowing an ordinary binary form to finish the cut.
The larger mixed determinant base \((4e)^{1/3}\) governs the first
form construction. The stated smaller threshold includes recovery
and all recursive costs. [Mixed-form descent](MIXED_FORM_DESCENT.md)

A larger conductor drop gives depth \(O(\log^* n)\). It searches with
exact line exclusions and uses interpolation to avoid a Cartesian
product of projected lists. Its \(n^{O_r(\log^* n)}\operatorname{poly}(S)\)
bound requires a nonzero interpolant at every queried node, including
unsuccessful subqueries. Bounding the cost of overflowing lists
on the unrestricted input remains open.
[Wide conductor search](WIDE_CONDUCTOR_SEARCH.md)

Every integral fixed-rank instance reduces in deterministic polynomial
time to a single full submodule of the same \(R^r\), with ordinary coefficient
length. Integer energy spacing makes every returned minimizer exact in the
original metric. A classical dynamic program then solves the resulting
instance in \(f(r)\operatorname{poly}(S)(1+W(\mu))^2\) time. Here
\(W(\mu)\) counts attainable boundary cosets in the largest table at the
unknown minimum. The proof pays for neither the full quotient nor the product
of table sizes along the tower. A polynomial-height rank-one family has
\(W(\mu)\ge2^{n/2}\), so the unrestricted goal requires a way to handle
large tables, a better choice of coefficient model, or an independent solver.
[Coefficient reduction](COEFFICIENT_REDUCTION.md) · [Exact table algorithm](COEFFICIENT_TREE.md)

One way through a large table uses the scalar action on its boundary
quotient. At any fixed rank, lift the action to a child endomorphism $U$.
Two residuals in the child kernel either identify an actual graph containing
the candidate, or give a certified lower bound on its energy. At rank one
the determinant of two vectors gives a version for arbitrary rational
directions. The test proves exact descent on the family where both table
width and content slack grow superpolylogarithmically. A single-child
fallback keeps all short residuals in a canonical submodule. Its rank
necessarily doubles at each level on unchanged semistable inputs with
$B\ge2\operatorname{covol}(L)^{2/\dim L}$. The remaining problem there
is to use actual residual lengths or coset structure beyond determinant bounds.
[Graph descent theorem](CONDUCTOR_GRAPH.md)

A second fallback branches on saturated lower-field lines containing a short
residual. It bounds the rank on every path by the initial rank plus
$\log_2 n$. A classical direction search charges bounded residual lines across
the entire tree at the unknown coefficient minimum. A dyadic parity
test makes this count independent of point multiplicities. A second
selector uses determinant bounds. A pair-coordinate version keeps every
recursive call at rank one or two and charges the number of short pair
directions, including auxiliary calls. Prescribing a boundary label at an arbitrary energy
can encode NP-complete principal-ideal CVP even when the parent generator
is already shortest. Searching near the original minimum remains the
open operation. [Direction recursion](CONDUCTOR_DIRECTIONS.md) · [Prescribed response](PRESCRIBED_RESPONSE.md)

At rank one an integral isometry inducing \(\zeta\mapsto-\zeta\) is
detectable in polynomial time. The fixed child always contains a shortest
vector at degrees \(n\ge4\), including the nonsplit dyadic case. Each
successful edge halves the field degree and at least halves the raw
polarization slack. The Lean proofs cover integer-gap lifting and both
split and glued extraction. [Conductor descent](CONDUCTOR_FOLD.md)

A complementary arithmetic algorithm uses
[polarization decoding with bounded Hermitian content slack](POLARIZATION_DECODING.md).
For every fixed ring rank, including nonfree modules, it solves exact
bounded SVP in quasipolynomial time when
\(h=\lceil\log_2(B^n/N(\langle H(L,L)\rangle))\rceil\)
is polylogarithmic in input length. The parameterized total bound is
\(\operatorname{QP}(S)\exp(O_r(h))\), with an ordinary exact-SVP
version whose expected cost uses the intrinsic minimum slack. A decoded correlation is recovered by
explicit finite-quotient enumeration and integral norm-one detection.
This has a proved total bound and no unknown state source. The slack
condition is not established on arbitrary inputs; even a constant
ratio \(B/N(P)^{1/n}>1\) can be outside the guarantee.

The current adaptive quantum proposal for the unrestricted problem is the
[finite two-reflection walk](ANCHOR_GREEN_PROPOSAL.md). It starts from a
stored lattice point, applies a sampled number of explicit reflections,
then measures the actual lattice label. Every work-register outcome is
retained for exact energy verification. The length law
\(4/[k(k+1)(k+2)]\) has mean two and a finite worst-case cap.
Its verified hit probability dominates every parameter of the previous
weak-inverse proposal, and loses only a polynomial factor against any
bounded polynomial filter of the same finite chart operator.

The [new exact/Arb replay](../code/experiments/profile19_green_coupling.py)
certifies a finite nonfree \(23\to19\) transition on the example where
all 64 recorded kernel-LLL nearest-plane supports miss the minimum.
The dual basis is cached and exactly rechecked; no LLL rerun or grid
enumeration is needed. This is one positive transition, not a uniform
complexity theorem.

For the walk, the missing theorem is a uniform probability of verified
original-energy contraction for its actual chart rule.
Anchors may range over \(M\setminus\{0\}\), including the original
kernel above the target; every nonzero final result below \(B\) lies in
the required primitive coset. Retries preserve the best verified anchor
and add their costs. No uniform exact-SVP runtime follows yet.

The architect's current restriction is to residual inputs after checking
all known basis points and performing ordinary size reduction. The
sampled skew-Hadamard basis repair is valid but deterministic size
reduction already solves that family, so it does not establish progress
on this residual case. At ring rank one the scalar-stable slope
filtration is only \(0<I\): every nonzero root orbit spans the whole
field line. Thus a rank induction must solve exact ideal-SVP at its
base; fixed rank is not a bound on Fourier/Krylov dimension.

A separate concrete quantum candidate is the
[two-Babai character oscillator](CHARACTER_OSCILLATOR.md). It works on the
original point labels, including nonfree modules. A primitive scalar
character excludes zero without affine-support postselection. Taking the
minimum of at most \(4n\) Babai charts gives a bounded, exactly invariant
kinetic operator with explicit radial contraction and convex sublevel
geometry. The [odd-sector coercivity theorem](OSCILLATOR_CELL_COERCIVITY.md)
uses that geometry without paying for tiny chart intersections.

The [warm-band](OSCILLATOR_WARM_BAND.md),
[finite-grid](OSCILLATOR_FINITE_GRID.md), and
[conditional transport](OSCILLATOR_TRANSPORT.md) proofs now account for
initialization, aliases, numerical height, and Hamiltonian simulation.
The remaining theorem must bound actual short-vector mass after transport
for this particular chart potential. Positivity and local quadratic
behavior alone do not prove it, and a fixed band cut can encounter harmless
warm or final degeneracies. No uniform exact-SVP runtime follows yet.

The [total cooling and descent bound](TOTAL_COOLING_BOUND.md) is an
alternative critical-path formulation.
An exact determinant cutoff preserves every possible short vector and the
primitive promise. A computed short integer basis supplies a coherent warm
Gaussian with constant preparation success. Only \(O(\log D)\) width stages
are needed to reach a temperature where an occupied quarter-turn coset gives
an exact minimum with probability at least \(1/(2D+1)\). Occupation and total
stage success remain unproved. The specified gcd/Hamming restoration filter
fails a uniform bound, including on a growing promised nonfree family.

The weaker active target is a verified contraction
\[
q(v)-B\le(1-1/\operatorname{poly}(D))(q(a)-B),\qquad v\in M\setminus\{0\}.
\]
Independent retries at each stored point make costs add; a quasipolynomial
constructor would give a full primitive solver. The note proves the capped
total-runtime reduction. It does not supply the constructor. The full
worst-case exact-SVP algorithm remains unproved.

[Random displacement now preserves actual energy descent](RELATIVE_TILT_DESCENT.md):
with probability greater than \(3/4\), its unique tilted closest point
has \(q(v)<(q(a)+B)/2\) and a quantified quadratic isolation margin.
An explicit normalized-Gaussian law concentrates on that point. Producing
the point or that law within the target total cost remains unproved.

The uniform moment route now has a [robust finite-temperature recovery
interface](ROBUST_MOMENT_RECOVERY.md). The existing integer orbit frame
turns uniform occupied-shell moments into bounded-denominator rational
data, recoverable from inverse-polynomial errors independently of input
coordinate height. A fixed temperature \(\beta=O(D+\log D)\), bounded
clipped degree-two/four observables, and inverse-polynomial normalized
expectation accuracy suffice. No exact shell projection or noisy eigengap
is needed for this interface. The implementation recovers actual vectors
from supplied noisy data and replays their energy/coset identities; Lean
verifies the rational-reconstruction threshold. The occupied-coset,
normalized-expectation factory is still unconstructed.

There is now an exact primitive-coset solver for a certified class that
includes strong couplings and nonfree modules:
[ramified image-shell search](RAMIFIED_SHELL.md). In the supplied arbitrary
integral basis, put \(P=I+J\) and \(Q=P^{-T}GP^{-1}\). Its affine image
has a binary parity check with only \(2r\) rows. If
\(aI\preceq Q\preceq bI\), a constructive sparse witness reduces exact
optimization to squared radius \(2r\,b/a\), in
\(D^{O(r b/a)}\operatorname{poly}(S)\) time. No kernel promise or
Gaussian overlap is used. The implementation and focused Lean proof
cover exact transport and the closed-ball search interface.

The [strong family](STRONG_RAMIFIED_FAMILY.md) gives explicit growing-degree
examples missed by weak descent, including their exact minimum and kernel
gap. Induced extensions of the order-seventeen ideal give genuinely nonfree
families with degree-independent conditioning. This condition cannot be
universal, even after basis changes: intrinsic primal/dual minima imply
\(\kappa\geq\Omega(D^2)\) on the existing dense family.

A new full-scope structural target avoids that flatness requirement:
[Gaussian scalar-coset moments](GAUSSIAN_COSET_MOMENTS.md). Global shortest
vectors in any occupied coset modulo \((1+J^{n/2})L\) form an orthogonal
frame. Exact second and fourth moments recover every vector in that frame
in polynomial bit time; a common unknown normalization cancels. The missing
uniform operation is locating an occupied global-minimum coset and obtaining
its moments. The number of possible cosets is exponential. Approximate
recovery requirements are now quantified above; producing those normalized
moments or a suitable state within the target bound remains unproved.

There is now an exact scalar descent on a certified growing-degree class:
[weak scalar collapse](WEAK_SCALAR_COLLAPSE.md). At an actual integral
split with equal child form, the rational PSD certificate
\(G\succeq\frac12\operatorname{diag}(A,A)\) makes a nonzero child no
longer than its parent. Consequently exact SVP collapses to the child,
without a primitive promise, response enumeration or Gaussian overlap.
The [Lean proof](../formalization/WeakScalarCollapse.lean) gives global bounded-SVP
equivalence at every threshold. A dense recursive family has this
property despite exponentially many Schur classes. This is a restricted
solver; arbitrary strongly coupled inputs remain outside its certificate.

The [all-outcome Gaussian contraction](ALL_OUTCOME_GAUSSIAN_CONTRACTION.md)
also gives a verified quantum state-conversion primitive: subtraction
of two supplied coherent Gaussian registers and measurement of their
difference produces a narrower Gaussian on the same affine support.
Every outcome is accepted and its normalization is automatic. The
center changes with the outcome, and repeated contraction consumes
copies; centered short-vector preparation remains unproved.

The first explicit phase-only quantum candidate has now been tested and
its missing information identified. [RESPONSE_QUANTUM_CHANNEL.md](RESPONSE_QUANTUM_CHANNEL.md)
derives the phase/Fourier channel and its actual nonuniform label law.
In the exact Pell example it has a known shift of minimum lift energy
\(A_t>1\), while the true minimum is one; short-shift alignment and
near-uniform labels cannot both hold there. The
[exact replay](../code/experiments/response_phase_channel.json) uses
\(\mathbb Q(\zeta_{12})\) arithmetic and checks 648 Bell/QFT joint
probabilities. Its shift marginal is exactly the classical convolution,
while joint character statistics retain phase information. This is a
specific channel audit, not a quantum-algorithm lower bound.

The [complete local Gauss boundary](QUANTUM_LOCAL_GAUSS_BOUNDARY.md)
gives two promised rank-one inputs, \(R_{32}\) and the certified
nonfree ideal, with identical intrinsic complete finite quadratic-module
invariants but minima one and three. Coordinate-labeled circuits and
global windows are explicitly outside that conclusion. Exact binary
phase/energy computation is polynomial in bit length even at large
numerical energies; it supplies no favorable window overlap. The
critical missing operation must preserve global energy/window or
equivalent gluing, select a short representative, and prove its
normalization or exact-search cost.

The next tower operation is now executable on explicit child classes:
[symbolic periodic responses](SYMBOLIC_RESPONSES.md). Diagonal children
with any binary syndrome use \(O(d2^r)\) exact floor/min-plus operations.
Free quartic children use a constant 625-point window after unit
preprocessing, and orthogonal sums use a two-state parity DP. These
oracles evaluate the exact conditional minimum and recover a child
vector at a supplied boundary; they do not yet minimize over that boundary.
The [replay](../code/experiments/quartic_response.json) covers 390 quartic
queries, 45 sum queries, and actual dense degree-eight/degree-sixteen
parent checks with large coefficient heights.

[QuarticResponse.lean](../formalization/QuarticResponse.lean) proves GLOBAL
parity-CVP equivalence to the finite window for every target and
threshold, including spectral/covering bounds, closest-point existence,
and containment of every minimizer. Its
[focused audit](../formalization/quartic_response_audit.json) is separate from the
earlier global audit; quantum circuit synthesis and general tower
closure are not claimed formalized.

The arithmetic state size cannot be handled by a generic short list.
The independently audited [Schur-period bound](SCHUR_PERIODS.md) proves
that every genuinely coupled free rank-one edge has at least
\(2^{n'/2}\) fractional classes, where \(n'\) is the child field degree.
This rules out enumerating all those classes within the general target
bound. The implemented floor circuits bypass large periods on their
stated child classes. The critical task is now an exact implicit
minimization/closure operation for general coupled responses, preserving
the primitive promise and all arithmetic compatibility.

A constructive exact subclass solver is now proved and implemented:
[block energy pruning](BLOCK_ENERGY_PRUNING.md). For a certified block
comparison in an actual integral basis, the primitive quotient and
strict gap bound the number of active blocks by
\(t=r+(r+1)(\lceil\kappa\rceil-1)\). Exact LLL and guarded sphere
enumeration give runtime
\((M+1)^t2^{O((ht)^2)}\operatorname{poly}(S,D)\), independent of
numerical coefficient height outside polynomial bit costs. The
[replay](../code/experiments/block_energy_pruning.json) includes eight YES/NO
cases and a 100-bit within-block shear. This is an actual promised
solver on a certified class, not the general algorithm. The same note
proves that a universal polylogarithmic block comparison is unavailable;
the general route still needs a different energy-response compression.

The [canonical scalar restoration](CANONICAL_CONDITIONED_MODULE.md)
now gives an exact primitive interface for the conditioned code:
\(u=(\pi/2)y\), \(I=W_F\cap R^b=(\pi/2)A(L)\), and
\(u\in u_0+\pi I\). Its algebraic core has a separate
[Lean formalization](../formalization/CanonicalCode.lean) and
[focused audit](../formalization/canonical_code_audit.json). The rational-subspace
instantiation, spectral bounds and optimizer are not formalized there.

The frame can now use only \(2r+2\) seeds at polynomial condition;
odd-prime orbit symmetry reduces generation to
\(O(r+\log(S+2)/\log n)\) seeds at fixed confidence. Thus the
[smaller-rank variant](CONDITIONED_ODD_CODE.md) keeps bounded ambient
ring rank on polynomial-height inputs. The original constant-condition
variant remains available below.

Latest positive result: the audited [conditioned odd-code normal form](CONDITIONED_ODD_CODE.md)
reduces primitive decision to

\[
\exists y\in W\cap(2\mathbb Z+1)^N:\quad y^{\mathsf T}Qy\le H,
\qquad \tfrac1{101}I\preceq Q\preceq I.
\]

The invariant rational subspace retains field rank \(r\), while
\(N=O_r(D\log(S+2))\) and the numerical radius \(H\) is bounded
by a fixed polynomial in \(D\) times \(\log(S+2)\), for full input
length \(S\). The construction combines a
[Gaussian orbit frame](GAUSSIAN_ORBIT_FRAME.md) and
[exact module generation](EXACT_PARITY_MODULE_GENERATION.md), both
certifiable by rational arithmetic. The latter needs only
\(O(r+\log S)\) seeds; their full scalar orbits, including the
anchor, enforce exact odd-integer levels. This is not a shortest-vector
sampler. The remaining target is an efficient quantum decision/search
method for this exact odd-code problem, with the subspace and integer
compatibility retained.

The [finite exact encoding](EXACT_PARITY_GENERATION.md) also supplies
polynomial-size arithmetic-circuit equations using bounded odd levels.
It applies to YES and NO instances. The [Gaussian strip theorem](DUAL_GAUSSIAN_POOL.md)
and [released-sampler bridge](GAUSSIAN_POOL_SAMPLER.md) independently
supply a polynomial real-inequality pool. These are distinct encodings:
exact parity generation does not imply that the smaller seed pool hits
every violating central strip.

There is now a stronger boundary for the inequality-only route. The
[odd-dual transference family](ODD_DUAL_TRANSFERENCE_BOUNDARY.md),
using Gargava--Viazovska's mean-value theorem and an audited polynomial
input-height argument, gives rank-one inputs where EVERY odd covector
has squared dual norm at least \(D^2/(200000B)\).
The resulting real spherical witness excludes polylogarithmic-in-input
SOS degree even with every such inequality available: degree is
\(\Omega(D)\) for the quadratic module and \(\Omega(\sqrt D)\)
for the full preordering. Thus simply selecting shorter valid
covectors cannot repair that hierarchy uniformly. The new exact
odd-level normal form retains arithmetic equalities absent from this
obstruction. Neither boundary refutes the desired quantum algorithm.

The active user-directed path is
[tensor/Galois splitting](TENSOR_QUANTUM_SPLIT.md), with the full
[trace-preserving tensor algebra](TENSOR_ETALE_TRACE.md).
The coefficient splitting is an explicit QFT-based unitary; its integral
image is characterized by a linear congruence modulo the power of two
\(n\). This is a genuine quantum operation, but it does not prepare an
unknown shortest-vector state or evaluate a low-energy tensor distribution.
The mathematical [decision-to-search reduction](PRIMITIVE_VALUE_RECOVERY.md)
now supplies polynomial-query recovery from any future exact primitive
decision method without increasing ring rank or violating the kernel
promise. The exact decision algorithm remains unconstructed.
The [tensor certificate route](TENSOR_CERTIFICATE_ROUTE.md) specifies
an exact integral symmetric lift preserving \(q(v)^k\), and an
unquantified finite sum-of-squares hierarchy for the primitive value.
Any continuing certificate approach must explicitly retain additional
arithmetic constraints or use a different representation, then bound
its degree, coefficient sizes and numerical conditioning. The original
odd-square hierarchy cannot have the proposed uniform polylogarithmic
degree bound even with all valid odd covectors. Existence of
some finite certificate does not supply those bounds. The constraint
pool itself is now constructed by the Gaussian theorem above.

The independent [architect review](ARCHITECT_REVIEW.md) confirms that
the critical step remains a new theorem using fixed ring rank. It
separates finite proposal checks from uniform coverage, fixes the
deterministic basis-selection rule, and excludes the naive use of
canonical filtration for lower-field recursion on every original
rank-one module. The [line-exposure boundary](HN_LINE_EXPOSURE.md)
also excludes single polynomial-index residue modifications as a
general constructor, using an explicit indecomposable promised family.
Generic isolation formalization and routine passing
benchmarks are no longer the next proof tasks.

The [finite kernel proposal](BINARY_KERNEL_PROPOSAL.md) is now rejected
as a uniform solver. An exact minimum-19 rank-one instance with kernel
minimum at least 20 has success probability zero across all 64 prescribed
bases. The [full-support replay](experiments/profile_cover_counterexample.md)
checks every output and does not rely on completeness of the old minimum
list. The separate [all-unit line boundary](ALL_UNIT_LINE_BOUNDARY.md)
excludes every ring-unit coordinate line on that same instance.
Rational [semilinear descent](SEMILINEAR_DESCENT.md) can preserve rank
and capture its minimum, but selecting such commensurators uniformly
remains open.
The earlier kernel-reduction variant passed eleven exact support audits,
including unit distortions and the nonfree metric deformation. Reducing
the ambient lattice first fails on an explicit nonfree unit distortion,
with zero good mass across all 64 tested bases. This separates the two
preprocessing choices; it does not prove the required worst-case bound.

The [geometric isolation reduction](GEOMETRIC_ISOLATION.md) gives a
uniform alternative to constructing a common-residue phase batch.
The [uniform-ball version](UNIFORM_BALL_ISOLATION.md) now has a complete
Lean proof of its Haar-volume isolation bound, checked with the pinned
4.34.1 setup in thirteen named statements. Its normalized-moment evaluator
remains unconstructed.
A computable small random displacement isolates an original primitive
minimum with constant probability and energy gap at least
\(1/(4096D)\). At inverse temperature \(2^{16}D^2\), the normalized
Gaussian first moment is within \(\sqrt B/(256\sqrt D)\) of that point.
The released unique decoder then recovers it without algebraic-norm
reconstruction. The proof applies to arbitrary bases and nonfree modules.
The remaining step is efficient evaluation of that normalized moment;
an additive estimate of an unnormalized theta sum is insufficient.
The [direct normalization bound](MOMENT_NORMALIZATION.md) now shows
that the centered-envelope rejection implementation is exponential even
on a standard rank-one promised input. A different normalized evaluator
is required; the isolation reduction alone does not supply it.
The same note now proves a stronger fixed-proposal obstruction:
every exact rejection envelope for the cyclic-basis Klein proposal has
acceptance at most \(3D e^{-5\beta/12}\), for every displacement
\(\|t\|\le1/16\), already on the standard rank-one lattice.
An explicit shortest-vector witness forces the loss, including when the
minimum is known. The rational LDL identities pass at degrees 2 through 64.
This does not exclude an approximate sampler, a different proposal, or the
full existence target. The new normalization proof is mathematical prose,
with exact arithmetic diagnostics, and is not part of the Lean audit.
Fourteen deterministic translation, gap and error lemmas pass Lean.
The Gaussian measure and infinite-tail arguments remain mathematical
prose. Exact diagnostic margins and recovery pass on ten inputs,
including rank two, the nonfree module, its metric deformation, and
160-bit metric scaling and basis shear. No moment oracle is implemented.

The critical primitive-coset search also has two constructive
steps. The [binary ramified normalization](BINARY_RAMIFIED_NORMALIZATION.md)
replaces every \(\pi^j\) shell by a product of at most \(\log_2n\)
scalar factors, preserving the entire affine point set while introducing
only quasipolynomial metric distortion. It applies to nonfree modules and
arbitrary input bases. Its four algebraic/product lemmas pass Lean, and
61 exact metric-layer checks include nonfree and large-basis-shear inputs.
The [odd-dual certificate construction](ODD_DUAL_CERTIFICATES.md)
turns covectors odd on a primitive coset into exact quadratic lower bounds.
A complementary sign-polynomial tower gives two-orbit certificates for
every standard rank-one coefficient lattice. A bounded LP/pricing search
now certifies the norm-97 example's global minimum ten using at most 451
covectors per layer, without enumerating the sign cube or primal points
for its lower bound. Its rational certificates replay independently of
the numerical discovery procedure. The
[nonfree trace calculation](ODD_DUAL_BOUNDARY.md) caps the raw bound at
two on the minimum-three example. Its primitive energies are odd, so
a bound above one already certifies three. A bounded input-only search
now supplies the exact bound \(47/40\) with fourteen dual orbits, and
the affine progression is computed as \(1+2\mathbb Z\). Affine congruence
rounding is essential here. The same module with metric
\(16q+q\circ(1-J)\) has primitive minimum in \([52,54]\), while
all these certificates remain at most 36 even after affine rounding.
This rules out completeness of the single quadratic certificate cone.
The existence construction still needs a stronger optimizer or sampler.
The new unit-transport, certificate/parity algebra and complete affine
square-exclusion checker contribute twenty named Lean statements. The
geometric isolation construction adds fourteen more. The local audit now checks
184 statements with only `propext`,
`Classical.choice` and `Quot.sound`. Matrix/number-field identifications
outside those statements retain their explicitly documented mathematical
and exact-arithmetic scope.

The primary paper and its Lean sources are now public. The
[published-theorem audit](PUBLISHED_BOUNDARY.md) pins the source, identifies
the positive scalar-tower and sampling algorithms, and compares their
guarantees with our stronger exact-SVP target. The module-SVP theorem is
an \(O(rn)\)-approximation. The determinant-scale decoding guarantee does
not reach primitive nongenerators, including every point of a nonfree
rank-one primitive coset. The exact objective below remains unproved.
The pinned released project now passes its full local paper-1/machine
build and the 248 named theorem axiom audit. Their only axioms are
`propext`, `Classical.choice` and `Quot.sound`; the separate Comparator
and independent nanoda replay have not been run here.
The [indecomposable-input reduction](INDECOMPOSABLE_REDUCTION.md) extracts
a positive exact preprocessing step from the released decomposition
theorem: at most \(r\) indecomposable residual modules, with ring ranks
summing to \(r\). The primitive task also reduces without rank growth.
The nonfree minimum-three test lattice is itself indecomposable, as a
new connected-minimum-vector certificate verifies.
The [trace-to-norm graph lift](TRACE_NORM_LIFT.md) gives a new exact
formulation for every primitive affine instance: at ring rank \(r+1\),
an explicitly shifted graph determinant encodes the original integral
energy threshold with polynomial bit length. For every input,
any sufficiently small-determinant submodule outside the known last-
projection kernel is automatically a saturated rank-one graph. Thus the
remaining task can be stated as relative minimum-determinant optimization
with one forbidden kernel. The unconstrained canonical-filtration solver
does not yet supply this relative optimizer.
The trace threshold, graph classification and integral orthogonal
projection underlying its determinant gap now have checked Lean proofs.
The gap follows from an equivariant unimodular projection and the index
\([K:\pi K]=2^{\operatorname{rank}_R K}\), so the relative reduction
itself needs no indecomposable preprocessing.
The number-field instantiation and quotient determinant bound are proved
in mathematical prose; no quasipolynomial relative search is asserted.
The [relative-search boundary](RELATIVE_DETERMINANT_BOUNDARY.md) now
reduces arbitrary principal-ideal CVP to the broader determinant search
at free ring rank two. With the cited CVP hardness theorem, this generic
extension is NP-hard. The reduction does not preserve our ramified
fixed target or kernel-gap promise. Those hypotheses remain available
to the intended algorithm; neither Euclidean CVP hardness nor the
separate infinity-norm SVP hardness theorem refutes the exact-SVP goal.
The [small-modulus recovery theorem](SMALL_MODULUS_RECOVERY.md) now removes
one obstacle on the quantum sampling route: under the primitive promise,
\((1-J)v\bmod QL\), with \(Q=O(\sqrt{rn})\), determines a bounded vector
and permits its quasipolynomial recovery with the released decoder.
The bound is independent of the input basis condition and coefficient
height. Adjacent orbital phase pairs give vector-dihedral phase samples
for that finite residue without postselection. Their algebra and the
recovery gap are checked in Lean. A source of samples concentrated on
short residues in the required primitive coset remains unconstructed.

The active existence construction is now the
[ramified-prime reduction](RAMIFIED_ROUTE.md), with the related
[Butson scalar-tower comparison](SCALAR_TOWERS.md) and
[quantum scalar-sector calculation](QUANTUM_ROUTE.md).
The current
[primitive-coset proof attempt](PRIMITIVE_COSET.md) isolates a sufficient
promised bounded decoder and proves its reduction to full exact SVP in
mathematical prose. Constructing that quantum decoder is the critical open step.
The [scalar Schur calculation](SCALAR_SCHUR.md) records the exact lower-field
conditional value function, disproves unpreconditioned greedy projection, and
gives polynomial scalar-unit normalization for the explicit obstruction family.
It also derives a complete polynomial-time rank-one branch for squared
length one from the Lenstra--Silverberg standard-lattice isometry algorithm;
the general primitive bound is still open.
The [small-energy rank-one argument](SMALL_ENERGY.md) classifies all inputs
with minimum at most two by ramified ideal powers and gives polynomial
recognition using an explicitly checked norm-prescribed isometry reduction.
This remains a restricted branch, not the universal algorithm.
The [correlation and relative-norm route](CORRELATION_ROUTE.md) proves a
conductor-independent sparsity bound at each fixed energy and gives explicit
rank-one reconstruction from a correlation candidate. Its candidate and
ideal-allocation costs remain too large for the full quasipolynomial target.
It yields a mathematical subexponential quantum algorithm for each fixed
energy bound at ring rank one. An input-only correlation search also recovers
a nonunit shortest vector on the norm-97 benchmark without a supplied
shortest vector or correlation candidate.
The [bounded class-product construction](WITTPIC_ALLOCATION.md) retains the
ideal-allocation intervals, gives exact merging via norm-prescribed equality,
and supplies an unconditional nonfree rank-one test input of minimum three.
Its order-17 ideal class survives every quadratic scalar-extension tower.
The [nonfree arithmetic recovery](NONFREE_RECOVERY.md) now discovers a
shortest point of that example from the input ideal, without a supplied
short vector or correlation, and independently verifies the four remaining
ideal allocations. It gives a proved rank-one decoder with explicit
correlation-mass and allocation-width parameters; a uniform
quasipolynomial bound on those parameters is not established.
The same mathematical decoder runs in polynomial time on every quadratic
scalar extension of this nonfree example, including arbitrary integral
changes of input basis: its successful correlation has mass seven and
only four prime allocations at every tower level.
The [bounded scalar-lift theorem](BOUNDED_SCALAR_LIFT.md) proves that every
point below the promised kernel threshold has exactly one nonzero original
component. It preserves the primitive task and its kernel gap exactly,
and shows why an ordinary product Gibbs proposal gains no conditional
short-point probability from lifting.
The [integral mixing bound](INTEGRAL_MIXING.md) shows that every genuinely
mixing two-copy scalar conformal block has image index at least \(2^{rn}\),
including for nonfree inputs. Its finite-product inequality is checked
in Lean; full determinant/energy identities are replayed over integers.
This rules out a small-index independent-output Gaussian combiner of
that form, rather than a general quantum sampler.
The [public-result scope note](PUBLIC_RESULT_SCOPE.md) records the new
primary CIRG runtime statement and a matching sufficient rank-preserving
recurrence. The public statement does not establish our exact-SVP target.
The [state-preparation and spectral-path candidate](STATE_PREPARATION.md) supplies
explicit reference states; its quasipolynomial gap bound remains unproved.
The [arithmetic route](ARITHMETIC_ROUTE.md) adds a checked quartic algorithm and
exact rank-preserving descent for identifiable orthogonal coefficient blocks.
The [prime-17 reduction](PRIME17_DESCENT.md) adds a checked scalar-divisor
shortening rule for arbitrary Hermitian module rank and growing field degree.
An exact [degree-sixteen counterexample](DYADIC_COUNTEREXAMPLE.md) rules out
restricting shortest-vector search to dyadic units. It leaves the full
quasipolynomial quantum existence target open.
The [coherent phase-state tower](PHASE_TOWER.md) gives a concrete deterministic
quantum scalar-extension operation with a checked polynomial copy recurrence.
It requires input samples with a common hidden secret and does not yet produce
those samples for an unknown shortest vector from the lattice basis.
The [metric-dependent Gibbs construction](GIBBS_FACTORY.md) gives a checked
energy-shifted rejection kernel and an explicit norm-97 benchmark sampler.
Its finite version has checked proposal normalization, valid rejection,
shortest-vector coverage and probability bounds without a Gaussian-state oracle.
Its full-class quasipolynomial acceptance bound is unproved. Ordinary product
Gibbs lifting and independently resampled secrets do not supply that bound.
The [cooling normalization theorem](COOLING_ROUTE.md) now also checks
gradual diagonal filtering. Constant individual stage probabilities
do not ensure an efficient complete sampler: a rank-one example has
exponentially small joint accepted shortest mass despite polynomially
many stages, all of acceptance above one half. A fresh product sampler
solves the same example efficiently. The seven algebraic lemmas pass
Lean; this is a limitation of the specified filters, not of quantum
sampling or the exact-SVP target.
The quadratic projection
construction below records the earlier route and its exact mathematical scope.

Target (exact SVP; fixed ring rank; growing field degree):

\[
n=2^k,\quad R_k=\mathbb Z[X]/(X^n+1),\quad D=rn,\quad
\ell=\operatorname{bits}(\text{input}).
\]

\[
\boxed{\quad
\forall r_0\ \exists A,c,C\ \forall k,\ 1\le r\le r_0,\ L:
\Pr[A(L)\in L\setminus\{0\},\ \|A(L)\|=\lambda_1(L)]\ge\tfrac23,
\quad T_A(L)\le 2^{C(\log_2(\ell+2))^c}.
\quad}
\]

Here \(A\) must be a uniform quantum algorithm, and all arithmetic, state preparation,
preprocessing, and recursive oracle implementations count towards \(T_A\).

An integral lattice with isometric \(R_k\)-action has a basis presentation

\[
G=G^{\mathsf T}\in M_D(\mathbb Z),\quad G\succ0,\qquad
J\in M_D(\mathbb Z),\quad J^{n}=-I_D,\quad J^{\mathsf T}GJ=G.
\]

\[
\operatorname{SVP}(G,J):\quad
\text{return }z\in\mathbb Z^D\setminus\{0\}\text{ with }
z^{\mathsf T}Gz=\min_{0\ne w\in\mathbb Z^D}w^{\mathsf T}Gw.
\]

This formulation permits nonfree modules and arbitrary invariant integral metrics.
The mathematical specification is [Problem.lean](../formalization/Problem.lean).
No universal solver or quantum complexity theorem is asserted by that file.

The construction under investigation is quadratic tower descent.
For the canonical coefficient metric, start with a full module \(L\subseteq R_k^r\),
put \(S=R_{k-1}\), \(\eta=X^2\), and write

\[
R_k=S\oplus XS,\quad v=a+Xb,\quad
\|v\|_{\rm coeff}^2=\|a\|_{\rm coeff}^2+\|b\|_{\rm coeff}^2,
\quad X(a,b)=(\eta b,a).
\]

Define

\[
P=\{a:\exists b\ (a,b)\in L\},\qquad
K=\{a:(a,0)\in L\}.
\]

The rotation symmetry gives

\[
P=\{b:\exists a\ (a,b)\in L\},\qquad
K=\{b:(0,b)\in L\}.
\]

Both \(P\) and \(K\) have \(S\)-rank \(r\), rather than \(2r\).
With \(Q=P/K\), the gluing relation is the graph of an \(S\)-linear automorphism

\[
\theta:Q\overset\sim\longrightarrow Q,\qquad
(a,b)\in L\iff[a]=\theta[b],\qquad \theta^2=\eta.
\]

The equal-projection, equal-kernel, and square-relation statements are checked in
[Quadratic.lean](../formalization/Quadratic.lean). The construction of the quotient automorphism
and its connection to the full matrix input have not yet been formalized.

For \(q\in Q\), put

\[
\mu(q)=\min_{a\in P,\ [a]=q}\|a\|^2.
\]

Then the exact recursion is

\[
\boxed{\quad
\lambda_1(L)^2=
\min\left\{\lambda_1(K)^2,
\min_{q\in Q\setminus\{0\}}\bigl(\mu(q)+\mu(\theta q)\bigr)\right\}.
\quad}
\tag{1}
\]

The zero syndrome must use a shortest **nonzero** vector of \(K\), not two zero
representatives. Coset minimization is an exact CVP subproblem; it is not free.
The local combination and finite candidate selection proofs, with explicit nonzero
constraints, are checked in [Gluing.lean](../formalization/Gluing.lean).
Equation (1) is a mathematical consequence of the displayed gluing description;
its full instantiation as an end-to-end Lean reduction remains to be done.

An executable quantum search strategy, without a quasipolynomial bound, would be

```text
QDescend(L):
    if degree = 1: solve the fixed-dimensional integer problem
    construct P, K, Q, theta
    v0 := QDescend(K)
    if Q = 0: return (v0, 0)
    q := quantum_minimum(q != 0, ExactCosetMin(K,q) + ExactCosetMin(K,theta(q)))
    reconstruct the two minimizing coset representatives
    return the shorter of their pair and (v0,0)
```

`ExactCosetMin` must itself be implemented, reversibly and with controlled error.
Recursive closure must include affine cosets and the nonzero-constrained branch.
The strategy above has not been implemented as quantum circuits.
The known minimum-finding primitive uses \(O(\sqrt{|Q|})\) evaluations:
[Dürr–Høyer](https://arxiv.org/abs/quant-ph/9607014).

Small ring rank does **not** bound \(|Q|\) polynomially in \(\ell\).
Already for

\[
L=(a+X)R_k,\qquad a\ge1,
\]

\[
P=S,\qquad K=(a^2-\eta)S,\qquad
Q\simeq S/(a^2-\eta)\simeq\mathbb Z/(a^n+1),\qquad \theta(q)=aq.
\tag{2}
\]

Thus \(a=2\) gives \(|Q|=2^n+1\) at rank one. Generic quantum search would still
use exponentially many quotient evaluations. This invalidates a bound obtained
by counting all quotient states; it is not a lower bound for structured algorithms.
The Gaussian specialization of (2), including both kernels, the exact congruence,
quotient cardinality, and exponential dependence on coefficient bit-length, is
checked in [Gaussian.lean](../formalization/Gaussian.lean).
The general-degree quotient identification in (2) is not yet formalized.

Importantly, this large-quotient family is actually easy:

\[
\lambda_1((a+X)R_k)^2=a^2+1\qquad(k\ge1,\ a\in\mathbb Z_{\ge0}).
\tag{3}
\]

For the negacyclic shift \(T\),

\[
\|(a+T)u\|^2=(a-1)^2\|u\|^2+a\|(1+T)u\|^2.
\]

\[
u\ne0\implies\|u\|^2\ge1,\qquad
(1+T)u\ne0,\qquad
\|(1+T)u\|^2=2(\|u\|^2+\langle u,Tu\rangle)\in2\mathbb Z_{>0}.
\]

Therefore \(\|(a+T)u\|^2\ge(a-1)^2+2a=a^2+1\), with equality at \(u=1\).
This uniform coefficient-model proof is checked in [Tower.lean](../formalization/Tower.lean).
The identification with the quotient-polynomial ring is stated mathematically,
not yet constructed as a Lean ring equivalence. No novelty is claimed for (3).

For the desired quasipolynomial descent, a sufficient missing result is a uniform
algorithm that selects only \(\ell^{O_r(1)}\) recursive coset problems at each level,
retains an exact optimum, and has polynomial cost per node in the **original**
input length. All descendant descriptions must have a common polynomial size bound.
Then, with \(k=O(\log\ell)\),

\[
T_{j+1}\le\ell^a+\ell^b T_j
\quad\Longrightarrow\quad
T_k\le\ell^a(\ell^b+1)^k
=\exp(O_r((\log\ell)^2)).
\]

The arithmetic tree bound is checked in [Budget.lean](../formalization/Budget.lean).
Such a selection algorithm is **not proved here**. Its construction, including the
cost of exact coset minimization, is the central unresolved algorithmic problem,
not an innocuous oracle assumption. The square-root relation \(\theta^2=\eta\)
and \(\mu(\eta q)=\mu(q)\) are concrete structure available to exploit.

In the coefficient model, index arithmetic does give a useful global size control.
Writing \(p=[S^r:P]\), \(q=[P:K]\), and \(\Delta=[R_k^r:L]\),

\[
\Delta=p^2q,\qquad [S^r:K]=pq\le\Delta,\qquad [S^r:P]=p\le\Delta.
\]

Hence descendant kernel and projection indices never exceed the original index.
Hermite normal forms and reduced affine representatives then admit a common
polynomial description bound in the original dimension and \(\log\Delta\).
This index argument is mathematical; it has not yet been formalized in Lean.

For the full \((G,J)\) target, the coefficient norm splitting also needs justification:
an arbitrary invariant integral Gram form can have cross terms between the two
tower coordinates. For instance, at degree four, \(G=3I+T+T^{\mathsf T}\) is integral,
positive definite, and \(T\)-invariant, but
\(q_G(1+X)=8\ne q_G(1)+q_G(X)=6\).
A metric reduction or a recursion carrying these cross terms is an additional
unproved obligation. No reduction to the orthogonal case is assumed.

For comparison, earlier ideal-lattice quantum algorithms obtain approximation
\(\exp(\widetilde O(\sqrt n))\) under stated number-theoretic assumptions
([Cramer–Ducas–Wesolowski](https://ir.cwi.nl/pub/30736/30736.pdf)).
Module reduction conditional on an auxiliary fixed-lattice CVP oracle is described by
[Lee–Pellet-Mary–Stehlé–Wallet](https://eprint.iacr.org/2019/1035).
Neither citation supplies the missing exact, quasipolynomial subroutine above.

Current status:

\[
\text{universal exact-SVP specification}\quad\checkmark
\]
\[
\text{quadratic symmetry and local optimization lemmas}\quad\checkmark
\]
\[
\text{exact rank-one test family, all power-of-two degrees}\quad\checkmark
\]
\[
\text{quasipolynomial quantum algorithm for the full class}\quad\textbf{unproved}
\]
\[
\text{refutation of existence of such an algorithm}\quad\textbf{unproved}.
\]

Check: `python3 lean/check.py`. This uses the existing read-only Lean 4.35/mathlib
installation under `../rumor`; all new sources and build outputs stay here.
The new universal coordinate determinant gap has the separate reproducible
check `python3 research_sources/check_ramified_gap.py`, using the pinned
Lean 4.34.1 setup and its own objects. The released paper-1/machine axiom
audit is `python3 research_sources/check_published.py`, after their Lake build.
