# Short root frames, dual enumeration, and original unit fibers

Alexander Kolpakov — Advent 2026

The short-dual enumeration principle already used in the repository removes the root-chart premise from the forced-block completion algorithm. It also gives a classical complete original search through squared norm two when a verified root span has small codimension. The second conclusion has original minimum at most two; it is not an advance for growing normalized minima.

## 1. A short basis prices its entire dual ball

Let E be a positive rational lattice of rank r with a written basis b_1,...,b_r satisfying q(b_i)<=S, where S>0 is rational. Supply a rational target t in its real span and a rational d>=0. The complete set

    {w in E#: q(w-t)<=d}                                  (1)

can be enumerated deterministically by exact rational triangular enumeration, with at most

    (r+1)(2r+1)^floor(4 S d)                              (2)

feasible prefixes, and polynomial bit work per generated prefix in the written input and log(2+d). An empty remaining interval is charged to its feasible parent. At d=0 simply test membership of t; at r=0 the sole candidate is zero.

Here is the complete counting argument. Every Gram--Schmidt length of the displayed primal basis is at most sqrt(S). Its metric-dual basis, taken in reverse order, has Gram--Schmidt lengths equal to their reciprocals, and therefore at least 1/sqrt(S). This reciprocal identity follows either by inverting the triangular Gram--Schmidt factorization or by pairing the two flags successively.

Fix the later integer coordinates in the reversed-dual triangular enumeration. Let n_0 be a nearest integer to the current real center, with a fixed tie rule. If the current coefficient is n_0+j, j a nonzero integer, its distance from the center is at least |j|-1/2>=|j|/2. Its squared contribution is consequently at least j^2/(4S). Every feasible prefix obeys

    sum j_i^2 <= 4 S d,    sum |j_i| <= 4 S d.             (3)

The level and a string of floor(4Sd) signed positions or blanks encode all its deviations from the deterministic nearest defaults. Repeated positions encode larger deviations; surplus blanks pad the string. Defaults are recomputed from the already fixed later coordinates, so such data determine at most one prefix. This proves (2). The algorithm actually generates only the integer children in the exact remaining interval, so it does not traverse an unpriced coordinate box.

All tests use rational squared comparisons and integer endpoint calculations. To bound the coordinate heights of an unfinished feasible prefix, complete its unassigned coefficients over the reals at their minimizing values. The resulting vector differs from t by squared norm at most d. Pairing it with any b_i bounds its assigned dual coordinate within sqrt(Sd) of the corresponding pairing of t. Thus all generated coordinates, centers, Gram--Schmidt coefficients and partial costs have polynomial binary height. No root classification, discriminant-group scan, or closest-point oracle is required.

This is the short spanning-probe argument of [Dual-orbit trace SVP](../../DUAL_ORBIT_TRACE_SVP.md), section “Enumeration with a single known probe,” specialized from an orbit to an arbitrary written short basis. The full-span root-list application is also present in [Binary graph root spans](../original-target-2026-12-05/continuation/BINARY_GRAPH_ROOT_SPANS.md). The present proof includes the affine target and unfinished-prefix bookkeeping explicitly; it does not claim a new enumeration principle.

## 2. Removing the chart premise from forced root blocks

Suppose the complete pure-identity system fixes a positive integral r by r block E with diagonal two in the actual evaluation basis of the forced-block theorem. That displayed basis is already a norm-two basis. Apply (1)--(3) with S=2. For every d>=0, all dual vectors through squared norm d are obtained with

    (r+1)(2r+1)^floor(8d)                                 (4)

prefixes and polynomial input-bit cost.

Every cross column in a positive completion has dual norm strictly below its known tail diagonal d_j. Enumerating (4) at d_j and then testing strictness therefore supplies the complete cross-column list. Multiplying these costs over all tail columns gives (P+D+2)^{O(D)}, where D=sum d_j. The Schur-complement integer intervals, their exp(O(D^2)) total count, and the exact identity and positivity checks are unchanged. Thus the full forced-block algorithm and all-unit reader have exactly the stated price WITHOUT a supplied or acquired root chart.

The independently proved reflection-closure/chart construction in the previous note remains correct and may still be useful for other purposes. It is optional for this completion algorithm. A manuscript presentation of the combined theorem can state the chart-free hypothesis directly, rather than retaining a historical chart requirement.

## 3. A complete original search from a partial root frame

Let L=Z^N carry a positive integral Gram G. Acquire r independent original words w_1,...,w_r with q(w_i)=2, checking those identities exactly. The input basis words of norm two are one direct input-derived source of such a frame; any other acquisition must be separately paid. Put k=N-r, W=[w_1,...,w_r] and E=W^T G W. The root span need not be primitive in L, and its finite index in its saturation is not enumerated.

There is a deterministic classical algorithm listing EVERY original word of squared norm at most two in

    poly(N, original bits, frame bits) 2^{O(k^2)}           (5)

time, with an absolute polynomial exponent. In particular, if r>0, it returns the entire original first shell: a unit gives minimum one, and otherwise the known root gives minimum two. All tests and outputs refer to the original G and L.

For completeness, take B=1 or B=2. The orthogonal projection of any x in L into span_R(W) is

    w=W E^(-1) beta,    beta=W^T G x in Z^r.

It belongs to E# and has squared norm beta^T E^(-1) beta<=B. Enumerate every such beta by Section 1, at S=2 and d=B. There are polynomially many, with degree bounded independently of N and all input heights. For each beta solve the exact integer system

    W^T G x=beta.                                        (6)

Smith or Hermite normal form either rejects the fiber or returns x_0+K Z^k, where the columns of K form the actual integral kernel. Its Gram Q=K^T G K is positive integral. The rational vector x_0-w lies in that kernel's real span; write it as K a. Orthogonality gives the exact identity

    q(x_0+Kz)=beta^T E^(-1) beta+(z+a)^T Q(z+a).           (7)

Thus the remaining task is a rank-k affine integral-lattice ball of squared radius at most B. A 3/4-LLL basis has first squared length at least one, and its successive squared Gram--Schmidt lengths are at least 2^{-(k-1)}. Reverse triangular enumeration consequently has at most

    (k+1)(1+2 sqrt(B) 2^{(k-1)/2})^k=2^{O(k^2)}

nodes at B<=2, with exact rational center and endpoint tests. For k=0 there is only the unique rational solution of (6), checked for original membership and norm. Every real projection and affine center is rational and has polynomial height by exact linear algebra; large root-span index changes these bit lengths, not the number of residue classes searched. Filtering (7) at the original bound proves both completeness and soundness of (5).

The unit list has at most 2N elements, since distinct integral unit lines are orthogonal. No output-size assumption is needed for the ball through two: the enumeration above already bounds all generated outputs. The algorithm never assumes a short word outside the known root span, or a particular original minimum.

## 4. Scope and source pins

This gives an actual original-lattice class: a nonempty input-acquired norm-two frame of codimension k=O(log N) yields strict quasipolynomial complete first-shell recovery. It includes arbitrary integral gluing along that span and arbitrary binary-height remaining Gram entries. It does not acquire such a frame on every input. Since one norm-two word is already known, it has no growing-normalized-minimum claim. In the feature-completion application, the separate protecting-polynomial and actual-reader requirements are unchanged.

The [forced-block source](FORCED_ROOT_BLOCKS_AND_REFERENCE_FREE_INTEGRAL_GRAM_COMPLETION.md) supplies the completion search. The prior [short-probe enumeration](../../DUAL_ORBIT_TRACE_SVP.md) and [full-span root application](../original-target-2026-12-05/continuation/BINARY_GRAPH_ROOT_SPANS.md) contain the earlier interfaces specialized here.
