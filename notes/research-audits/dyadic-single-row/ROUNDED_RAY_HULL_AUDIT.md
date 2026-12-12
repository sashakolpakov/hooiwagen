# Rounded-ray coverage and affine-hull subdivision

Alexander Kolpakov

The proposed jump-covariance operation computes the strict rounded image's real affine hull in polynomial bit time. Coverage is valid. For every output of the stated triangular compiler, however, coarse intervals have the entire source as their INTEGER affine hull. This audit concerns complete subdivision using those hulls, not arbitrary SVP algorithms or selection of one successful fine interval. The general proofs below do not depend on experiments. A later section independently verifies one finite expensive-seed certificate.

## Coverage and ties

Let M be an integral surjection from Z^(N+1) to Z^N, with primitive integer kernel v. The strict-cell decoded image is exactly

    {M round(tv): no coordinate is at a half threshold, t modulo 1}
        = Z^N intersect M((-1/2,1/2)^(N+1)).

One inclusion uses round(tv)-tv. Conversely, lift an integer y=M e, with e in the open cube, to an integer X. Then X-e=t v, so round(tv)=X strictly. Integer translations of t preserve the decoded word.

In [the compiler](DIAGONAL_LOW_RANK_MINIMIZATION.md#an-exact-positive-definite-reduction), an integral lift satisfies X=M^+y+t v and

    ||M^+y||_infinity <= ||M^+y||_2 <= sqrt(q_G(y))/(T(1-delta)).

The stated parameters make this less than one half for every word through the incumbent. Thus all such words occur in open plateaus. A nonzero decoded word cannot occur strictly at an integer t.

For nonzero a,b, put g=gcd(|a|,|b|). Their half-threshold grids intersect iff |a|/g and |b|/g are odd; common thresholds are (2j+1)/(2g). Counting these strictly inside a binary rational interval and multiplying by sign(a)sign(b) gives entries of S=sum delta delta^t over full simultaneous jumps. Zero coordinates contribute nothing. From the first strict-cell state z0, the real affine hull is z0+image(M S M^t). This costs O((N+1)^2) binary gcd/count calculations and exact linear algebra, without listing thresholds.

Mixed-sign half-up tie states require care: v=(1,-1), M=(1,1), interval (0,1) has strict decoded state zero on both sides of 1/2, but its half-up value at 1/2 decodes to one. The covariance misses that isolated state. Restricting to strict cells fixes the issue and preserves the proved coverage.

## Full integer hulls on coarse intervals

Use the specific compiler with R=H^(N+2), T=R^(5N+10). Number columns 0,...,N and put v_0=1. The last N columns of M are lower unitriangular. Its row recurrence is

    v_j=-sum_{i<j} M_(j,i) v_i,        j=1,...,N.

The pivot magnitude is at least T/R-1; every other entry is at most TR+1. Set A=T/(4R). The compiler has T>=16R^3 and A>=3. Induction gives

    |v_j| >= A|v_(j-1)|,
    sum_{i<j}|v_i| <= |v_j|/(A-1),

since T/R-1-(TR+1)/(A-1)>=A. The large-T condition, not merely A>=3, is used here.

On an open interval of length ell, coordinate j has at least ell|v_j|-1 thresholds. All slower coordinates together have at most ell|v_j|/(A-1)+j. If ell>2(N+1)/|v_j|, some j-th threshold has no slower participant. Faster coordinates can jump simultaneously. Descend from j=N: subtract the already recovered faster columns from that decoded jump. This isolates plus or minus M_j as an INTEGER combination of actual differences of adjacent strict states.

Thus ell>2(N+1)/|v_j0| puts every M_j, j>=j0, in the integer difference lattice. For j0=1 these are a unimodular basis. The exact integer affine hull is all Z^N, even before saturation. Its real lower distance is zero; optimizing the original lattice in that hull is the original SVP again.

Actual state witnesses for this claim also have polynomial bit cost. The compiler has A>N+1. Among the first N+1 j-thresholds in such an interval, each slower coordinate can collide at most once: its spacing exceeds the whole candidate block. Test those candidates and choose one with no slower participant. Rational predecessor/successor comparisons over all coordinates give the neighboring strict cells. Descending elimination supplies the claimed integer column certificates. This does not enumerate the large threshold set.

An interval of ordinary affine-hull rank at most h<N consequently has length at most 2(N+1)/|v_(N-h)|. Any complete cover of a period by such intervals requires at least

    |v_(N-h)|/(2(N+1)) >= A^(N-h)/(2(N+1))

members. Excluding finitely many thresholds does not affect the length bound. Even a cover by merely proper hulls costs at least A/(2(N+1)). The numerical scale A is large despite polynomial written bit length.

## Deterministic exact integer hull on every compiler interval

The growth bound also removes randomized fingerprinting from the actual compiler. Let j0 be the first coordinate with ell|v_j0|>2(N+1). All trailing columns M_j, j>=j0, already belong to the true integer jump lattice by the previous proof. Each earlier coordinate has at most 2(N+1)+1 internal threshold events. Enumerate and deduplicate only these O(N²) slow events. At each event insert the combined decoded slow jump, ignoring faster coordinates.

This computes the exact lattice, not only its saturation. Each inserted slow jump is an actual full jump minus a combination of the already generated fast columns. Conversely, every full jump is one of these slow jumps plus fast columns, or is entirely fast. HNF of this polynomial generator list, together with the first strict-cell anchor, therefore gives the exact affine integer hull in deterministic polynomial bit time. If there is no fast coordinate, all events already number O(N²).

To include literal half-up wall states, insert first the positive slow-coordinate changes and then the negative ones at each internal wall. Omitted partial fast changes lie in the generated fast-column lattice. Strict-cell coverage alone does not require this addition.

For arbitrary slopes, the [earlier composite-modulus fingerprint method](../../TOWER_WINDOW_AFFINE_HULL.md#classical-testing-of-a-composite-invariant) still applies to compressed arithmetic-progression jumps. Its positive violation witnesses are exact, but a zero test can miss a violation and stop at a too-small hull. That stopping rule has bounded error unless supplemented by a deterministic global certificate; the list decoder's recognized failures do not certify hull completeness. The deterministic algorithm above avoids this issue on every output of the stated universal compiler.

For marked affine decoding, close the direction lattice Gamma to Gamma_R=sum_j J^j Gamma and retain the translate a. The coset a+Gamma_R need not itself be invariant under J. Requiring that extra invariance instead adds (J-I)Ra to its direction and can destroy its index. On R with a=1 and Gamma=mR, the latter operation gives all R for odd m, and 1+pi R of index two for even m. Direction closure alone retains 1+mR. The decoder only needs the direction to carry the scalar action.

## A short address arc is already available, but its marked radius is insufficient

The compiler's section S=(0,U^-1) supplies the rational address covector c=S^t v/||v||². Its earlier section estimate gives, for every q_G(y)<=B,

    |c^t y| <= ||Sy||/||v|| <= R^(4N+3)/T = R^(-N-7).

Thus every affordable source word has a strict plateau centered in an explicit short arc about zero modulo one. The tighter squared dual norm c^t G^-1 c is also rational and directly computable. Acquiring this arc requires no dual closest-vector oracle. Different integral sections alter c by an integral covector, preserving all addresses modulo one.

For a unary source of dyadic degree n>=2, let x be any shortest vector, q(x)=mu. If the hull retains zero and all affordable words, its direction contains x and nd_min<=sqrt(mu), so the fixed-gamma guaranteed radius cannot reach sqrt(mu). Puncturing zero and taking one sign half does not supply a fixed margin either. Choose signs so epsilon_0 x and epsilon_1 Jx have positive addresses; strict roundability prevents a nonzero affordable word from having address zero. The marked difference direction then contains

    (epsilon_1 zeta-epsilon_0)Rx = pi Rx,

because 1-zeta and 1+zeta both generate the unique dyadic prime. Hence its least normalized determinant is at most 2^(1/n) nd(Rx)<=2^(1/n)sqrt(mu), by Hadamard on the n equal-length rotations of x. A guaranteed decoding radius reaching sqrt(mu) would require gamma<=2^(1/n). The published auxiliary rank is then Omega(n log n), outside its stated quasipolynomial work bound. [Parameter calculation](../../PUBLISHED_BOUNDARY.md)

This applies to either entire sign half containing all shortest words up to sign. It does not exclude a selectively acquired smaller subarc, other decoding guarantees, or unexpectedly larger returned radii. Merely making all affordable addresses close is therefore not the missing selection step.

## When the last column generates the module

The [primary interval algorithm](ROUNDED_RAY_INTEGER_HULL.md#searching-all-eligible-intervals-through-a-specified-address) prices both maximal determinant-eligible windows around a supplied strict seed. Its last-boundary argument has the following consequence. Suppose the last source column e_D generates the unary module: Re_D=L. This includes every free unary module written in a generator's power basis, for arbitrary invariant metric.

For any source word y through the compiler cap B, let t0 be its canonical strict address. The compiler has error at most 1/8 in every rounding coordinate there. Put V=|v_D|. Both boundaries of the fastest coordinate's slab are within 5/(8V) of t0. Every slower slope has magnitude at most V/2, so its rounding error throughout that slab is at most 1/8+5/16=7/16. Both plateau boundaries consequently change only the last source column, by plus or minus e_D.

Any connected open interval representing y and another strict decoded state crosses such a boundary. Its marked difference direction then contains Re_D=L. Its affine coset is the whole source, with real distance zero and nd_min(L)²<=mu<=B<gamma²B. It cannot pass the fixed-gamma determinant eligibility test.

Thus every eligible interval through an AFFORDABLE seed has one strict state, the seed itself. Its affine hull is a singleton, so even accepting decoded source words outside the interval cannot improve it. This holds for any rule selecting affordable seeds, not only written-column seeds. Likewise, if an eligible interval actually represents a minimum, every strict seed inside it already decodes to that minimum.

There is an important distinction for expensive seeds. An interval representing only words above B could have a marked affine enlargement containing a short source word whose rounded address is outside that interval. The proof does not exclude this. Such an output is valid for SVP after membership and energy checks; it need not be discarded merely because it fails the optional strict-interval membership filter. This expensive-seed use of the enlarged affine coset, a different presentation or compiler, and other decoding guarantees remain separate possibilities. Filtering by energy before forming the hull would also require a separately priced analysis.

The seed consequence was checked independently without rerunning the primary experiments. The primary reports 7,500 literal hull comparisons across its general and hierarchical implementations; those are reported results, not new runs by this audit. Its arbitrary unshifted-ray deterministic algorithm uses a Jacobsthal bound, extending the compiler-specific method audited above.

## An actual expensive-seed extrapolation certificate

The distinction above occurs on a triangular Cholesky compiler, not just on an arbitrary affine lattice. A [frozen 20-case probe](expensive-seed-probe/protocol.md) used degree-four invariant forms G=aI+b(J+J^t), two predetermined caps per form, and gamma=3/2. It located candidate intervals using the enumerated affordable source words. It therefore tests existence, not an input-only acquisition rule. The [complete ledger](../../../code/research-audits/dyadic-single-row/expensive-seed-probe/results.json) preserves six affordable coset witnesses, three attaining the true minimum, and fourteen declines, including five empty source balls. All cases finished within the budget; the run examined 1,159,327 affine proposals and 3,122,324 source-box points in 9.45 seconds locally. These are the probe's recorded measurements, not a repeated run. The experiment checked witnesses and the sufficient decoder radius; it did not execute the published quantum list decoder.

Choosing a smaller verified scale does not itself require a source promise. On any rational positive Gram and cap at most a written-column incumbent, double T until B times every diagonal entry of M^+G^-1(M^+)^t is at most 1/64 and the kernel frequencies grow by at least two. The universal compiler bounds guarantee termination after polynomially many bit operations and doublings. Rational LDL decomposition and integer square-root comparisons compute every truncation exactly. Surjectivity of M and the certified pseudoinverse bound give a strict rounded representative for every affordable word. The finite probe imposed an additional numerical cutoff and time budget; this general termination statement does not depend on its outcomes. This prices the scale choice, not the useful-interval choice.

For the explicit certificate, take G=17I+12(J+J^t) in degree four and B=1. With S=J+J^t, S^2=2I and G=(3I+2S)^2. The integral inverse 3I-2S proves that this is a presentation of the ordinary cube: the exact minimum is one and the full first shell has eight vectors. No hard-instance or new-family claim is attached to this control.

At T=16 the directly certified Cholesky compiler has primitive kernel v=(1,-65,3036,-19405,70267). The largest squared G-dual row norm of M^+ is

    114037529477791871 / 28336743947510570896 < 1/64.

Thus the affordable-word error bound used in the seed argument holds. The interval of half-width 1/(8*70267^2) about 579/38810 has exactly one wall, and its two strict decoded states are

    y_minus=(-1,-1,1,0),       q=51,
    y_plus =(-1,-1,0,-3),     q=139.

Their difference g=(0,0,-1,-3) has orbit matrix C=[g,Jg,J^2g,J^3g], index 82 and Gram determinant 6724. In a unary invariant lattice, scalar irreducibility and canonicity of the slope filtration give semistability, so nd_min(C Z^4)^2=6724^(1/4)=sqrt(82)>9/4. The marked coset is eligible for guaranteed decoding through B=1. It contains

    w=(-3,2,0,-2),       q(w)=1,
    y_plus=w+C(0,1,-1,0)^t.

Exactly one of the eight source minima lies in this coset. The vector w is not represented inside the interval. It is not even in the ordinary affine line of the two states, since g has first coordinate zero and w has a different first coordinate. Closing the direction under the scalar mark is essential.

The independent [exact verifier](../../../code/research-audits/dyadic-single-row/expensive-seed-probe/verify_certificate.py) recomputes the algebraic Cholesky truncations, the affordable error bound, every internal wall, both states, the integral isometry proving the source minimum, the determinant inequality and membership of every source minimum in the coset. It passed without using the search implementation or rerunning its enumeration. [Readable certificate](expensive-seed-probe/RESULTS.md)

This refutes pruning an interval solely because all its represented states exceed B, when the later operation decodes its marked affine enlargement. It does not provide a way to select the interval without a winner. It also uses a smaller compiler scale whose sufficient error condition was verified directly; the universal height-based default scale was not tested. The affordable-seed theorem and the complete-cover bounds above remain valid.

The [separate compiler audit](FLAT_AND_CHOLESKY_SEED_AUDIT.md) checks two distinctions analytically. For the flat compiler with columns T, zeta^(i-1)(1+T zeta), zeta^(n-1), a nonconstant eligible interval's scalar-closed coset has every word of coefficient infinity norm at least (T-2)/2. If all affordable words have coefficient infinity norm below T/8, even expensive seeds cannot help there. For the actual Cholesky metric of the finite witness, only its isolated highest-slow-wall branch is considered: at cap one and T>34000 it contains no affordable word. The obstruction is the exact row (0,12/17,1,12/17) of C^-1 J/sqrt(17), whose values on integral vectors stay at least 1/34 from the required half-integer. Both proofs and their constants were independently checked. The second conclusion concerns one wall type, not the entire Cholesky compiler; it shows why the successful finite scale must be stated.

## What this does and does not exclude

Every complete subdivision using only hull rank, the inherited affine lattice and its real distance must reach these small scales: a coarse interval represents the whole source, has trivial integer index and has real distance zero. This applies on every input to this particular compiler, including easy inputs. It does not exclude a tighter compiler, an input-derived choice of a few fine intervals, extra arithmetic pruning, or a global argument using energy information discarded by the hull.

Ordinary affine hulls need not be scalar-stable. In marked ring rank one, closing any nonzero rational direction under the irreducible scalar mark gives the entire field. A small ordinary hull is therefore not automatically a lower-field subproblem.

The [earlier affine-hull construction](../../TOWER_WINDOW_AFFINE_HULL.md) already distinguishes learning equations from guaranteed strict progress. The [convex-certificate bound](CONVEX_CERTIFICATE_COST.md#leaves-with-simultaneous-geometric-and-arithmetic-restrictions) treats complete real-exclusion/low-rank covers on high-minimum inputs. The [determinant-decoder cover corollary](DETERMINANT_DECODER_COVERS.md) also handles arbitrary-rank cosets whose guaranteed decoding radius covers the inherited cap. Both complete-cover arguments require their finite-core coverage hypotheses; neither excludes a selectively acquired minimum-bearing menu. A uniformly priced selector remains missing.
