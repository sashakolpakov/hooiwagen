# One Archimedean Hopf center determines an original first

Alexander Kolpakov — Advent 2026

Research corollary, 10 December 2026. This uses the reviewed source draft of the compact pair reader [COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md](COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md), SHA a0186921aefbcb95814de2b1704a9ca7f8b236aa1afd6ab2ae01843946053317. No mathematical program, numerical experiment, test, or build was run.

Let (I,alpha) be any written weighted unary dyadic cyclotomic lattice of degree n>=4. Use the actual rank-two pair module Gamma=span_R{(sigma x,x):x in I}, the raw pair metric with weights sigma alpha,alpha, and its original squared determinant scale g. Fix one complex-conjugate pair of embeddings nu_0.

Suppose a supplied rational complex line S in the weighted local pair coordinates satisfies

    sin angle(S,y_(nu_0)(x)) <= d,
    d = 1/[2(8n)^(n/2)]                                  (1)

for some original shortest word x. No restrictions are imposed on the local pair at the other n/2-1 complex places. The line, not x or its exact ratio, is the extra input.

At nu_0 put H=d P_S+d^(-1)(1-P_S), relative to the raw weighted metric. At every other place keep that metric unchanged. Each relative determinant is exactly one. The actual Gamma therefore still has squared scale at least g. At the selected place the protected pair has local norm at most 2d times its raw norm; elsewhere the multiplier is one. Thus, with the geometric mean over n/2 complex places,

    rho_H(sigma x,x)
       <= (2d)^(2/n) GM_nu ||y_nu(x)||^2
       <= 2mu (2d)^(2/n)
       = mu/(4n) <= g/4.                                (2)

The exponent is 2/n, not 1/n: nu_0 denotes one complete conjugate pair.

The rational invariant rounding and cutoff from the compact reader apply unchanged. Construct (3/4)H<=H'<=H, then choose a rational b in [g/2,5g/8]. The complete prefix through b is proper and contains the protected pair, hence is a K-line. Extract the ratio from a nonzero pair on that line and solve sigma z=c^(-1)z in the actual source. For sigma(zeta)=zeta^5 the solution section is Gaussian, of ordinary dimension two. Every false center is rejected or returns a verified original nonzero word; a center satisfying (1) returns a shortest word.

There is no exponential-precision cost hidden in (1). The dyadic or rational description of d has O(n log n) bits. A rational projective center meeting the stated tolerance, if one is supplied, also needs only O(n log n) bits of local coordinate accuracy in a compact stereographic chart. The auxiliary H has minimum relative eigenvalue d, so the rational Loewner-rounding precision costs O(n log n) additional bits beyond a polynomial bound from the original Gram and actual Gamma basis. Each conjugate weight and the few required square roots are approximated separately with certified intervals; no symbolic field containing all independent roots is constructed. Fourier conversion to the ordinary Gram, entrywise rounding, and averaging by the actual scalar mark have polynomial original-bit cost.

Consequently the complete reader has expected quantum 2^O(log^2 n) poly(beta) cost, including the O(n log n)-bit center, and fixed polynomial exponent in the original height beta. A bounded retry policy has the same recognized-failure scope as the canonical-filtration theorem.

More generally, a set of j complex places can share this precision budget. If all j protected local errors are at most d_j and each is assigned the same determinant-one anisotropy d_j, take

    d_j = (1/2)(8n)^(-n/(2j)).                             (3)

Then their combined multiplier is (2d_j)^(2j/n)=1/(8n), proving (2). A rational choice within a fixed smaller factor suffices when the exponent is not integral. The total leading number of precision bits over the j places is (n/2)log_2(8n), plus O(j); this is a precision-allocation statement, not a count of candidate centers.

In particular the corollary does not price a mesh of all lines at tolerance (1), nor derive a useful sampling probability. Its contribution is a single-place rigidity and reconstruction interface: global ideal membership and the original minimum cap turn one sufficiently precise compact Archimedean direction into an exact global Gaussian section. A source-derived center, a joint arithmetic representation with a hit, or another paid selection mechanism is still needed.

