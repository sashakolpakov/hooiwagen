# A common endpoint bank determines every short word

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The endpoint distribution below is acquired from the original input. The conclusion is simultaneous coverage by full-rank equation systems, not an algorithm selecting the matching rows. All selected rows and all recovered words are classical exact data.

## 1. Setting and statement

Let P be an integral positive-definite marked lattice of ordinary dimension d=rn, with r fixed, and let q(x)=<x,x>. Let B>=1 be a polynomial numerical bound on the protected grades. Supply a polynomial numerical upper bound lambda>=1 on its largest canonical length scale. Suppose acquired linearly independent words b_1,...,b_d in P satisfy ||b_i||<=L, where L is polynomial numerically. They need only span P over R; they need not generate it over Z. The marked short-vector preprocessing supplies such an L in the setting of the fixed-shell theorem; this preprocessing and its failure probability are paid once.

Increase the integer Gaussian width, before sampling, to

    s >= max{sqrt(B), 300 sqrt(d) lambda, 4 L^2 sqrt(B), 1}.      (1)

All quantities are bounded by fixed powers of n. The sharp single-shell construction on P perpendicular R, with one additional unscaled free track, provides an input-only grade G=O(d s^2) and a bounded-precision circuit approximating the uniform full shell

    S_G={(U,b): U in P, b in R, q(U)+q_0(b)=G}.                (2)

There is an absolute constant c_0>0, uniform at the fixed native rank, such that the following holds. Set

    delta = c_0/(1+s sqrt(B)).                               (3)

For every nonzero v in P of grade at most B, and every proper affine subspace F of

    H_v={U: <U,v>=q(v)},                                    (4)

one endpoint sampled from (2) satisfies

    Pr[U in H_v and U notin F] >= delta.                    (5)

Consequently one common bank of

    M = d ceil(delta^(-1) [log(d/eta)+d log(1+2 sqrt(B))])     (6)

independent endpoints, with an increase of the absolute constant if needed, simultaneously contains an affine basis of H_v for EVERY nonzero v in P with q(v)<=B, with probability at least 1-eta. Formula (6) is polynomial in the numerical parameters and log(1/eta). For only the first shell one can replace d log(1+2 sqrt(B)) by d log 3.

No v, its grade, its direction, or its partners on the shell are inputs to this construction. The bank has polynomial written size. The useful subset of d endpoints for a particular v is not identified by the theorem.

## 2. Uniform anti-concentration within an incidence hyperplane

Fix v only for the proof, put a_i=<b_i,v>, and define

    k_ij=a_i b_j-a_j b_i in P intersect v^perp.              (7)

The a_i are integers. At least one is nonzero. Fixing such an i, the vectors k_ij span v^perp over R: their b-coordinate vectors span the kernel of the nonzero row (a_1,...,a_d). Furthermore

    ||k_ij|| <= 2 L^2 sqrt(B) <= s/2.                      (8)

Let K=P intersect v^perp. Under U~D_{P,s}, conditional on U in H_v, the distribution is exactly

    U=v+Z,  Z~D_{K,s}.                                    (9)

This follows because v belongs to P and q(v+z)=q(v)+q(z) for z perpendicular v.

For a proper affine subspace F of H_v, at least one k=k_ij is outside its direction space. Write A=K intersect(F-v). The three sets A, A+k, A-k are pairwise disjoint subsets of K. This remains true when F-v does not contain zero. For each z in A,

    exp(-pi q(z+k)/s^2)+exp(-pi q(z-k)/s^2)
      >= 2 exp(-pi q(k)/s^2) exp(-pi q(z)/s^2).             (10)

Indeed the sum of the two cross-term factors is twice a hyperbolic cosine, at least two. Summing (10) and using disjointness yields

    Pr[Z in A] <= 1/(1+2 exp(-pi q(k)/s^2)) < 2/3,         (11)

where q(k)/s^2<=1/4 and exp(-pi/4)>1/4. If A is empty the same conclusion is immediate. Therefore

    Pr[U notin F | U in H_v] >= 1/3.                      (12)

This argument needs only an acquired short spanning set for K, not a short basis of K or its individual successive minima. The spanning set (7) is used in the proof; it need not be computed without v.

## 3. Transfer to the one actual uniform shell

We use two estimates proved in [the sharp single-shell incidence proof](../dyadic-single-row/SHARP_ROTATION_INCIDENCE_ON_ONE_UNIFORMLY_PREPARABLE_SHELL.md), SHA256 9571a167f3379fc564347ffaef1fa59a6847f0c9c5862ead9d6a5ef778fefe4f. They remain valid after increasing s by a polynomial factor as in (1).

First, with m=s^2, under the conditioning U in H_v,

    Pr[ |q(U)/m-d/(2pi)| <= C_1 sqrt(n) ] >= 3/4,           (13)

for an absolute C_1 in the fixed-rank setting. The proof uses the determinant of P intersect v^perp, the reciprocal theta function and its logarithmic convexity; it does not require a basis of that intersection. The same estimate holds unconditionally. Second, for the free track energy T=q_0(b), b~D_{R,s},

    Pr[T=j] <= C_2/(m sqrt(n)) for all integers j,
    Pr[T=j] >= c_2/(m sqrt(n))
          if |j-n E_{D_Z,s}(z^2)| <= C_3 m sqrt(n).         (14)

The constants may be chosen for any fixed C_3. The input-only G differs from md/(2pi)+n E(z^2) by at most 2m. Thus (13) implies the lower range of (14) for j=G-q(U).

Intersecting (12) and (13), without assuming independence, leaves conditional probability at least 1/12. If p_v=Pr_{D_{P,s}}[U in H_v], independence of the free padding gives

    Pr[U in H_v, U notin F, q(U)+T=G]
                >= p_v c_2/(12 m sqrt(n)).                 (15)

The unconditional grade probability is at most C_2/(m sqrt(n)) by the global upper bound of (14). The product Gaussian is exactly constant on (2), so division yields

    Pr_{uniform S_G}[U in H_v, U notin F]
                >= c_2 p_v/(12 C_2).                     (16)

The projection estimate from the same source gives

    p_v >= exp(-pi B/s^2)/(1+s sqrt(B)).                    (17)

Since s>=sqrt(B), (16)--(17) prove (5) with c_0=c_2 exp(-pi)/(12C_2). All constants are independent of v and F. Bounded exceptional small dimensions are handled by fixed-dimensional exact search, as in the source theorem.

For comparison, the earlier two-track shell also proves a weaker inverse-polynomial form of (5): apply its arbitrary-event estimate to {U in H_v, U notin F}, whose Gaussian probability is at least p_v/3. The sharper one-track estimate keeps the original order of the incidence probability.

## 4. One bank for all protected words

Let W be the finite set of nonzero v in P with q(v)<=B. Since P is integral, its shortest nonzero length is at least one. Disjoint open radius-1/2 balls about the protected words lie in a ball of radius sqrt(B)+1/2, giving

    |W| <= (1+2 sqrt(B))^d.                              (18)

For a first shell, use radius sqrt(mu)/2 instead to obtain |W|<=3^d. These are counting bounds only; the algorithm never lists W.

Divide the endpoint bank into d consecutive batches of equal size m_0. Fix v for the probability argument. Until the incident points already seen affinely span H_v, their affine span is a proper subspace F of H_v. If no incident point has been seen, treat that stage as empty; its next-hit probability is at least delta by (16) or (5) with any fixed proper F. Conditional on every earlier sample, fresh samples in the next batch fail to enlarge this affine span with probability at most (1-delta)^m_0<=exp(-delta m_0). The span only increases, so requiring one increase in each of d batches is sufficient to obtain d affinely independent points of the (d-1)-dimensional hyperplane.

Taking m_0>=delta^(-1) log(d |W|/eta) and applying a union bound over the d stages and all W gives (6). The affine span in this argument depends on v and is not computed by the algorithm; adaptivity here occurs only in the probability proof. The algorithm simply records the independent endpoints of (2).

For arbitrary requested confidence eta, no per-endpoint precision proportional to eta is needed. Implement each fresh shell draw, including any bounded-repetition failure symbol, to total variation error at most delta/4 from its ideal law. Conditional on successful shared preprocessing, use fresh independent preparation and measurement for each draw. Then every next-hit event in (5), even for the affine subspace determined by all earlier samples, still has probability at least 3delta/4. Repeat the batch proof directly with that lower bound, increasing (6) by its fixed constant factor. Allocate the remaining failure budget to the initial preprocessing. This avoids a union bound on the approximation error across M draws.

Here delta is inverse polynomial in n. The sharp-shell acceptance is also inverse polynomial at the enlarged polynomial width. The Gaussian source accuracy needed for a shell error delta/4 is therefore only inverse polynomial. Its logarithmic accuracy parameter is O(log n), compatible with (1) and the source preparation's width requirement; bounded exceptional dimensions are handled separately. Increasing log(1/eta) only increases the number of independent samples and the recognized preprocessing-confidence cost. It does not demand arbitrarily fine Gaussian accuracy at fixed width. The full bank remains within the paid QP preprocessing and shell-preparation clocks, with polynomially many fresh preparations and polynomial classical storage in the displayed numerical parameters and log(1/eta). No single quantum register is copied or reused to obtain independent endpoints.

## 5. Exact decoding from a matching group

Suppose d endpoints U_1,...,U_d are affinely independent and are known to lie on some H_v. Compute a nonzero rational normal w to the d-1 independent differences U_i-U_1, and put h=<U_1,w>. Then

    v = (h/q(w)) w.                                      (19)

To verify (19), write v=t w. The incidence equation t h=t^2 q(w), together with v!=0, implies t=h/q(w). In particular h cannot be zero for a true group. Formula (19) is invariant under rescaling w. It uses no separately supplied grade mu and no numerical root reconstruction. Rational linear algebra, lattice membership, nonzeroness and q(v)<=B are checked exactly in the original metric.

Any proposed group can be tested by this same calculation; false groups are rejected unless they really produce another protected word. Therefore the common bank is a finite, input-acquired source of full-rank certificates for every protected word. Exhaustively trying all d-subsets would cost M^{O(d)}, which is not QP in d. The theorem does not replace that cost by an unproved row-selection or amplitude claim. A useful next operation would select one matching group, or extract its normal by a joint arithmetic calculation, while charging the original probability and all failed branches.

## 6. Dependencies and scope

The operative peer-track sources are published in the immutable research checkpoint `cdf793c0971875fa9f7eaa2a010bc7e608bab11a`: [the sharp single-shell incidence proof](https://github.com/sashakolpakov/hooiwagen/blob/cdf793c0971875fa9f7eaa2a010bc7e608bab11a/research-audits/dyadic-single-row/SHARP_ROTATION_INCIDENCE_ON_ONE_UNIFORMLY_PREPARABLE_SHELL.md) (SHA256 9571a167f3379fc564347ffaef1fa59a6847f0c9c5862ead9d6a5ef778fefe4f) and [the earlier two-track shell proof](https://github.com/sashakolpakov/hooiwagen/blob/cdf793c0971875fa9f7eaa2a010bc7e608bab11a/research-audits/dyadic-single-row/ONE_FIXED_PREPARABLE_SHELL_FOR_ALL_SHORT_ROTATION_PACKETS.md) (SHA256 168d2b56b34b3492253025990698337ca47da6f8e4c491913636bb8287b1e212). This note is a root-track consequence of those published results. The proof uses their actual unchanged-metric Gaussian and full uniform shell contracts, not a sampler conditioned on an unknown word.

This note proves simultaneous equation determination from one paid endpoint bank; unrestricted first-word selection from that bank remains unproved. The next unresolved step is a priced algorithm selecting a matching group or extracting its normal, with the original probabilities and failed branches charged.
