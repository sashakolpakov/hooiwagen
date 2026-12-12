# Actual joint boundaries in a balanced dyadic tower

Analytical note, 10 December 2026. This follows the [balanced unary basis theorem at its published checkpoint](https://github.com/sashakolpakov/hooiwagen/blob/b1b756a86278a73959e765aebf731f5687941457/research-audits/global-unconditional-audit-2026-12-06/BALANCED_DYADIC_TOWER_BASES_WITH_SHORT_PRIMAL_AND_DUAL.md). It gives an exact boundary object, a measured original-word processor, and counterexamples to two specific inferences from determinant balance. It does not assert a lower bound against symbolic or coherent processing. The results below are analytical; historical programs and experiments referenced by the sources were not rerun.

## 1. The exact boundary, with both zero arms included

At an actual balanced node write its ordinary basis in orthogonal physical coordinates as diag(B_A,B_P)[Id C;0 Id]. The two child Grams are G_A and G_P, and C is rational with entries in [-1/2,1/2]. Thus every original word has unique coordinates a,b in Z^m and energy

    q(a,b)=(a+Cb)^t G_A(a+Cb)+b^t G_P b.                 (1)

All matrices in (1) are acquired by the basis construction. Put K={b in Z^m: Cb in Z^m} and Q=(CZ^m+Z^m)/Z^m. HNF/SNF acquires K, the finite group Q and its exact addition without enumerating Q. Its written description has polynomial bit height in the node data. For u in Q choose any rational representative and define

    alpha(u)=min_(a in Z^m) (a+u)^t G_A(a+u),
    s(u)=min_(b: Cb=u mod Z^m) b^t G_P b.

The choice of representative does not affect either value. Both minima are attained. The exact original squared minimum is

    mu(M)=min{mu(A), mu(B_P K), min_(0!=u in Q)[alpha(u)+s(u)]}. (2)

For a nonzero class, minimizing the two independent affine problems gives a genuine original nonzero word, since their labels agree. At class zero, a or b must be nonzero: the two pure minima in (2) cover exactly these possibilities. In particular B_P K is the actual integral intersection with the perpendicular subspace, not the full projected child P. Completing a projected minimum can miss the minimum of (2).

Literal enumeration of Q and two exact m-dimensional affine solves per class gives the explicit price (|Q|+1)2^{O(m)} times a fixed polynomial in node bits, using the ordinary exact CVP/SVP interface credited by [CENTERED_SUBFIELD_AFFINE_FIBERS](../dyadic-single-row/CENTERED_SUBFIELD_AFFINE_FIBERS.md). This is an unconditional price, not a quasipolynomial claim. All impossible targets are detected by normal forms, and every failed solve or class is included. No quotient order is treated as merely its bit length.

## 2. What existing compressed processors actually supply

[SCHUR_CLASS_PREPARATION](../../SCHUR_CLASS_PREPARATION.md) already proves the more useful alternative: if the projected bodies have a priced finite transfer with additive completed Schur energy and label Cb modulo Z^m, retain the K+1 cheapest distinct labels at every state. A strict sentinel above the best completed energy certifies completeness. Its cost is polynomial in the actual number K_* of labels of Schur minimum at most mu(M), times the supplied transfer and opposite-fibre costs. Equality at the cutoff must be retained. This is a processor for the joint object (2), not an assertion that K_* is small.

[PHYSICAL_CHILD_TOWER_PREPARATION](../../PHYSICAL_CHILD_TOWER_PREPARATION.md) can avoid listing even those labels. Its one-join uniform-state success is N/(H_0 sqrt(Z_L Z_R)), with N the actual compatible count and H_0 the charged shared-fibre multiplicity bound. Its path version prices the average excess of one-half log(Z_L Z_R) along true residual chains, including terminal multiplicities. Tilted child states, target responses, precision and all failed calls remain explicit inputs to that price. The balanced basis does not itself bound that affinity or excess. This source already explains coherent history erasure; no additional root-guess penalty should be inserted into its proved interface.

[GLUED_ENERGY_QUANTILES](../../GLUED_ENERGY_QUANTILES.md) compresses energy histograms at each genuine interface key and has constant final acceptance on every occupied cap. It still charges generation of keys, compatible pairs and pretrim products. [SYMBOLIC_RESPONSES](../../SYMBOLIC_RESPONSES.md) gives an exact polynomial-bit floor/syndrome circuit for diagonal child metrics and a 625-candidate free-quartic response; these are actual coherent evaluators at named boundaries. It explicitly distinguishes evaluation from minimizing a dense exterior response. [SCHUR_PERIODS](../../SCHUR_PERIODS.md) proves large full rank-one periods but leaves cap-specific pruning open. The example below addresses actual low Schur classes for an admissible balanced split.

## 3. A permitted short split with exponentially many low classes

First take the canonical free source M=R=Z[zeta_(2n)], n>=64 dyadic, m=n/2, O=Z[zeta_(2n)^2]. Identify R=O+zeta O orthogonally in its coefficient metric. Set a=n/32, b=a+1, H=a^2+b^2 and s=a+b. The permitted short vector x=a+b zeta has norm sqrt(H)<=n/16<Phi_n, so even the actual stronger B(b) bound permits it. This statement concerns outputs allowed by that guarantee; it does not assert that a particular implementation chooses x.

The saturated half-field child is A=(a+b zeta)O. Its projected child is the image of O under t ->(-b,a)t/H. The integral lift of this projected t is (-t,-t), since b-a=1. In common coefficient bases,

    G_A=H Id,  G_P=H^(-1) Id,  C=-(s/H)Id,
    [original coordinates]=[a -1; b -1][child coordinates]. (3)

The displayed block matrix is unimodular. Also s/H<=5/13<1/2, so the lifts are already centered, and both child bases are optimally orthogonal at their own determinant scales. A shortest nonzero P-word has t equal to a signed coefficient unit. Its original fibre has least energy two: in each active pair the energy is Hk^2-2skt+2t^2, minimized at k=0. The original source has minimum one, whereas A has minimum H. Thus solving both homogeneous child minima and completing the projected minimum misses every original minimum. The true coefficient units project to labels t=a or -b, rather than t=1.

Since s^2+1=2H, gcd(s,H)=1 and Q is (Z/H)^m. Every t with ||t||^2<=H has Schur cost at most the original minimum one. For T=floor(sqrt(H/m)), the entire box [-T,T]^m is included. Its labels are distinct modulo H, because 2T<H. For large n its size is (2T+1)^m=exp(Omega(n log n)). Thus neither a quasipolynomial full-period bound nor a quasipolynomial low-Schur-class bound follows from the actual short-vector guarantee, determinant balance and centered gluing—even with diagonal C and optimal child bases. All displayed input coefficients have polynomial bit height.

This example is deliberately easy jointly. Its original Gram is the identity, and (3) makes the joint objective a sum of m two-dimensional positive forms. Solving those factors, or simply using the known original basis, finds a minimum in polynomial time. Large boundary counts do not refute compressed processing.

## 4. The same failure at linear normalized minimum

The following extension retains a linear normalized minimum. Let J be any canonical unitary ideal of the lower field F=Q(zeta^2), of degree m, with covolume one and squared minimum mu>=c m for a fixed c>0. Give M=JR the canonical metric. Its decomposition J+zeta J is orthogonal, so delta(M)=1 and mu(M)=mu. For sufficiently large n choose a=floor(sqrt(n)/100), b=a+1, H=a^2+b^2, s=a+b, and choose z in Min(J) only to exhibit an allowed short-vector output x=(a+b zeta)z. Since mu<=m and H<=n/2500, q(x)=H mu<=n^2/5000<Phi_n^2.

The actual half-field line is (a+b zeta)F independently of z; its saturated lattice is (a+b zeta)J. Formula (3) holds with Id replaced by the actual Gram G_J in both child metrics. Any common balanced basis of J gives simultaneously balanced bases of the children and the same C=-(s/H)Id. For a projected minimum t in Min(J), the closest J-point to (s/H)t is zero because (s/H)||t||<lambda_1(J)/2. Consequently every projected minimum has original completion cost exactly 2mu, while the original minimum is mu and the pure A minimum is Hmu.

All t in J with q_J(t)<=Hmu have low Schur cost at most mu. They give distinct labels modulo HJ: a nonzero difference in HJ has norm at least H sqrt(mu), greater than 2sqrt(Hmu) when H>4. Their number is at least

    #(J intersect ball(sqrt(Hmu))) >= (Hmu/m)^(m/2)
                                   >= (cH)^(m/2).          (4)

Indeed a radius-sqrt(Hmu)/2 ball contains a cube of side sqrt(Hmu/m). Averaging lattice translates of that cube gives at least its volume lattice points in one translate; subtracting one of them gives that many points in the radius-sqrt(Hmu) ball. Here H=Theta(n), so (4) is exp(Omega(n log n)). This is a high-minimum version of the same low-class failure. It does not turn the two-J product into a hardness result, nor does it say that every allowed short split is bad.

The typical-minimum subsection of [SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION](../dyadic-single-row/SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md) supplies such lower-field classes for fixed c<1/(2pi e). That existence contract is credited, not freshly reproved here. The extension itself holds for every J satisfying its explicit metric hypothesis. The use of a minimum z to exhibit a permitted oracle answer is not an input acquisition algorithm or a claim about the actual answer of B(b).

## 5. A fully measured simultaneous processor from the new basis

There is a direct positive bridge that needs no affine-CVP oracle and no enumeration of Q. Obtain the complete balanced basis U and its actual rational Gram G'=U^t G U. Keep the nonzero root short-vector incumbent B0. Formula (1) of the basis theorem gives coordinate bounds |v_i|<=16nF_n for every original word through B0. Sharper individual bounds are obtained exactly from

    D_i=floor sqrt(B0 (G'^(-1))_ii),     |v_i|<=D_i.        (5)

These integers are computed by rational square comparisons. Every original minimum is in the resulting finite box. D_i<=16nF_n; the numerical alphabet is quasipolynomial independently of the original height. For n=1 the basis itself solves SVP.

Choose a written coordinate order, for example the acquired tower order. After assigning sites 1,...,i let S_i be the past sites j<=i having some nonzero Gram entry G'_(j,k) with k>i. These exact frontiers are computed from G', without a minimizing word. Store the frontier values and a Boolean nonzero flag. When v_i is introduced, add G'_(i,i)v_i^2+2v_i sum_(j<i)G'_(j,i)v_j, retaining the least cost and a witness for each new state. Every past variable needed in this sum is in S_(i-1). Pair terms can be negative; no unproved partial-energy pruning is used. At the last site select the nonzero state and transport its witness by U.

This dynamic program minimizes the exact ORIGINAL energy over the entire box, so it returns an original minimum. It costs a fixed polynomial in node dimension and written height times the explicitly computable quantity

    T_order=sum_(i=1)^n (2D_i+1) product_(j in S_(i-1))(2D_j+1). (6)

Every candidate transition, including losing or impossible state combinations, is charged. Rational energies and backpointers have a fixed polynomial original-bit cost; the new basis theorem already charges acquisition and its failures. In particular constant frontier width gives exp(O(log^2 n)) poly(beta) total time. More generally the actual weighted frontier sum of log(2D_j+1), plus the next-site alphabet logarithm, need only be O(log^2 n). A finite input-generated portfolio of orders is allowed with its full attempted prices added. Testing a chosen order and its price does not assume that an affordable order exists.

This is the ordinary finite-range dynamic program already explicit in [HIDDEN_BAND_METRIC_RECOVERY](../../HIDDEN_BAND_METRIC_RECOVERY.md), applied to the newly acquired honest integer basis; it is not a new general sparse-metric theorem. Unlike a proper-index reading frame, this basis leaves no separate original membership state. The free control in Section3 has a paired order of width one and polynomial coordinate bounds, so (6) processes its exponentially many low Schur labels implicitly. For the high-minimum product in Section4, the internal interaction of J still contributes its actual width. Determinant balance has not been shown to bound (6), the Schur cutoff price, or the physical marginal normalization price on every input.

### 5.1. Counted and coherent readout from the paid table

Use the actual integer basis, coordinate box, frontier states and nonzero flag of this section. For each state retain its least rational accumulated energy and the number of prefixes attaining that energy. Initialize the empty state with count one. On a strictly cheaper transition replace the count; on equality add counts. Each coordinate word gives exactly one path, so these counts have at most `sum_i log_2(2D_i+1)+1` bits. They add only a polynomial bit factor to the already priced transition count `T_order`.

The terminal state with nonzero flag one has energy equal to the original minimum and count equal to the number of original shortest words. Every such word lies in the box. An optimal complete path must have a least-cost prefix for its frontier and flag: otherwise replacement by a cheaper prefix preserves all future interactions and the nonzero condition and lowers the complete energy. Thus no shortest word is lost by the table's minimization.

Backwards from the terminal state, consider each predecessor transition that attains its stored least energy. Assign probability equal to the predecessor count divided by the current count. These probabilities sum to one. Along a complete backwards path they telescope to the reciprocal of the terminal count. This gives classical exact uniform sampling from all original shortest words using exact count-based integer draws with expected rejection sampling; it has no inverse-probability dependence on the number of minima.

For a quantum version, prepare each predecessor-choice superposition with amplitudes given by the square roots of these known count ratios, to total state error at most epsilon. A binary cumulative-count tree supplies controlled rotations with polynomial dependence on the count bit length and log(1/epsilon); rotations are approximated sufficiently accurately for all n stages. Retain predecessor choices and history while descending. The complete coordinate word uniquely determines that history and every frontier state, so a reversible forward computation erases the ancillary history. Apply the acquired unimodular coordinate map reversibly. The resulting state is within epsilon of the uniform superposition of all original shortest words, with clean ancillary registers.

No QRAM assumption is required: the written table can be compiled into a reversible lookup circuit by scanning its entries. Even this conservative implementation uses only a fixed polynomial in the paid table size, dimension, original bit length and log(1/epsilon). If the table was acquired in strict quasipolynomial time under the stated frontier bound, compilation and coherent readout remain in the same strict quasipolynomial class. This assertion is about that complexity class, not equality of leading constants or linear overhead.

All basis-acquisition failures and all table transitions remain charged by the existing theorem. The quantum preparation starts from a classically constructed complete table and uses no postselection on an unknown winning branch. Conversely, it does not construct an affordable table on a general dense input. It is a concrete instance where acquisition and complete coherent original-word readout compose without a separate root-hit penalty. The counted transfer and history-erasure ideas are inherited from the repository's existing physical-child and Schur preparation interfaces.

### 5.2. A weighted lower bound for this explicit table

The determinant argument is inherited from [NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS](../dyadic-single-row/NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md), equation (4). It applies directly to (6); it is not a lower bound against compressed arithmetic or coherent processing.

Let G be any positive rational n-by-n Gram matrix with det G=1, let mu be its nonzero squared integer minimum, and take B>=mu>=4. In any written integer basis put Z=G^{-1}, D_i=floor(sqrt(B Z_ii)), and w_i=log(2D_i+1). For any ordering let S_j be the past coordinates adjacent to a future coordinate by a nonzero Gram entry. The full-box dynamic program has transition budget

    T=sum_i (2D_i+1) product_{j in S_{i-1}}(2D_j+1).

Then, for every basis and every ordering,

    T >= 2^{mu/8}.

Here is a direct proof. Hermite's inequality gives mu<=n. Set s=floor(mu/2), so mu/4<=s<=n/2. Divide the order into consecutive intervals of size at most s. There are r=ceil(n/s)-1 positive boundary cuts, with 1<=r<n/s<=4n/mu. Let S be the union of their frontiers and a=|S|. Removing S removes every edge between different intervals, so the complementary principal Gram is block diagonal with block sizes d<=s. Every nonempty block is an actual sublattice of minimum at least mu. Since the Hermite constant gamma_d<=d, its determinant is at least (mu/d)^d. Therefore

    det Z_SS = det G_{S^c,S^c} >= (mu/s)^{n-a} >= 2^{n-a}.

The first equality is Jacobi's complementary-minor identity. Empty determinants are one. Hadamard and Z_ii<(D_i+1)^2/B give

    2 sum_{i in S} log(D_i+1) > a log B+(n-a)log 2 >= n log 2.

The case S empty would contradict the preceding determinant lower bound, so the strict upper comparison is legitimate; S all coordinates is allowed. Since log(D_i+1)<=w_i and the weight of a union is at most the sum of its frontier weights, one boundary frontier has total weight greater than n log(2)/(2r), hence greater than mu log(2)/8. Its product occurs in a transition term of T, proving the claim.

Every tuple of frontier values from these independent digit boxes is attained by some prefix: assign those values and set all other processed coordinates to zero. Thus the bound also applies to the actual records materialized by the unpruned full-box processor, up to its Boolean nonzero flag. A processor using additional cap constraints, exact integral-suffix feasibility, or a symbolic representation need not materialize these tuples. On the known canonical unitary examples with mu>=c n, this particular table necessarily has exponential cost, even after the new balanced preprocessing. Counted coherent readout from a completed table remains valid; the bound concerns acquisition of that explicit table.

## 6. Source and review scope

The linked operative source versions are those present at the [basis checkpoint b1b756a](https://github.com/sashakolpakov/hooiwagen/tree/b1b756a86278a73959e765aebf731f5687941457). Full source bodies were read for the tower, Schur, response, energy, physical-child and band interfaces. Only the stated typical-minimum subsection was freshly checked for the class-existence citation. Historical experiments and formalization reports were not run or independently certified.
