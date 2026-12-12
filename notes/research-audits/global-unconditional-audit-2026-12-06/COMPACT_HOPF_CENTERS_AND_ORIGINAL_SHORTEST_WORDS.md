# Compact Hopf centers for an original shortest word

Alexander Kolpakov — Advent 2026

Research note, 10 December 2026. No mathematical program, numerical experiment, test, or build was run. This note gives a compact projective alternative to the relative-ratio center reader. It uses the actual integral span of the source pairs and retains the original metric. It does not acquire a minimum-bearing center bank on every input.

## 1. Input and the compact target

Let K=Q(zeta_(2n)), R=Z[zeta_(2n)], with dyadic n>=4. The written unary input is a fractional R-ideal I and a totally positive alpha in K^+, with

    q(x)=Tr(alpha x bar(x))/n,
    g=(NI)^(2/n) (N alpha)^(1/n),
    mu=min_(0!=x in I) q(x).

Thus g is the squared normalized determinant of the original ordinary lattice, and mu<=n g. Fix a nonidentity field automorphism sigma. The fixed field F has degree m over Q. In particular sigma(zeta)=zeta^5 fixes Q(i), so m=2.

For one representative nu of each complex-conjugate pair, put

    D_nu=diag(nu(sigma alpha),nu(alpha)),
    y_nu(x)=(sqrt(nu(sigma alpha))*nu(sigma x),
             sqrt(nu(alpha))*nu(x)).                         (1)

For nonzero x neither coordinate vanishes. Its projective class [y_nu(x)] belongs to CP^1, a compact sphere after the Hopf map. All local amplitudes and the original weight occur in (1); this is not the unweighted ratio x/(sigma x).

A center datum is a list of nonzero vectors v_nu in Q(i)^2, one per complex place, describing lines S_nu=C v_nu. Let

    e_nu(x)=dist(y_nu(x),S_nu)/||y_nu(x)||.

This is the sine of the projective angle and lies in [0,1]. A center is protected when there is an original shortest x such that

    e_nu(x)<=delta=1/(16n) at every complex place.             (2)

The algorithm is given only the centers and the source, not x, its ratio, or mu. The choices at different embeddings need not be conjugates of a common algebraic field line.

## 2. The actual pair lattice

Form the R-module

    Gamma=span_R{(sigma x,x): x in I}
          subset (sigma I) direct-sum I.                     (3)

It is acquired exactly: for an ordinary Z-basis b_1,...,b_n of I, take the n^2 vectors zeta^j(sigma b_i,b_i), 0<=j<n, and compute the ordinary lattice basis by rational denominator clearing and HNF. This is the actual R-span, not its saturation in the raw direct sum.

It has native rank two. For any nonzero b in I, the two pairs for b and zeta b have determinant

    (zeta-sigma zeta)*(sigma b)*b != 0.

The raw pair metric is

    q_pair(u,v)=Tr((sigma alpha)u bar(u)+alpha v bar(v))/n.

The two summands have the same squared normalized determinant g. Consequently the raw direct sum has squared scale g, and finite-index containment gives

    g_pair(Gamma)>=g.                                        (4)

More precisely, an index h multiplies that scale by h^(1/n). For every x in I,

    q_pair(sigma x,x)=2q(x),
    GM_nu ||y_nu(x)||^2 <= 2q(x).                            (5)

The second inequality is ordinary AM-GM with n/2 places. No assumption on their individual amplitudes is used.

## 3. A determinant-one Hopf patch metric

Let P_nu be the Euclidean Hermitian projector onto S_nu. In the weighted coordinates (1), define

    H_nu = delta P_nu + delta^(-1)(1-P_nu).                   (6)

This is positive and has determinant one. In the original pair coordinates its matrix is D_nu^(1/2) H_nu D_nu^(1/2). Its determinant relative to the raw pair metric is still one. Therefore the exact ideal real invariant metric H satisfies

    g_H(Gamma)=g_pair(Gamma)>=g.                             (7)

For a protected pair,

    H_nu[y_nu(x)]
      = [delta(1-e_nu(x)^2)+delta^(-1)e_nu(x)^2]
           ||y_nu(x)||^2
      <= 2delta ||y_nu(x)||^2.

Write rho_H(w)=GM_nu H_nu[w_nu] for the squared normalized scale of the scalar orbit Rw. By (5), a protected first satisfies

    rho_H(sigma x,x)<=4delta mu<=g/4.                        (8)

This is the whole amplitude calculation. No relative balance partition, separate phase choice, or numerical value of mu is supplied.

Acquire an exactly rational invariant metric H' with

    (3/4)H <= H' <= H.                                      (9)

Its construction and height are described below. Then (8) remains valid while

    g_H'(Gamma)>=(3/4)g.

Choose by exact determinant comparisons a positive rational threshold b with

    g/2 <= b <= 5g/8.                                       (10)

A constant-relative-precision rational approximation to the n-th root of the original Gram determinant suffices; its bit cost is polynomial in the written input.

Compute the largest canonical prefix of (Gamma,H') whose squared slopes are at most b. It is proper by (9)-(10), since otherwise determinant multiplicativity would give g_H'(Gamma)<=b. It contains every protected pair: local orthogonal projection to a quotient can only decrease each local norm, hence the orbit's geometric-mean scale. A nonzero projected orbit of scale <=g/4<b would contradict the minimum normalized determinant of the quotient after that prefix. Saturation only improves this inequality.

Thus a protected nonzero pair forces the prefix to have native dimension exactly one. This conclusion depends on the actual lattice (3). No comparison of the Euclidean lengths of a returned basis with (8) is needed.

## 4. Original-word readout and all false centers

For every center datum, construct (3), H', and b, and compute the certified prefix. If it is empty, reject. It is always proper, even for a false center. Choose a nonzero row (u,v) in its one-dimensional K-span. If u or v is zero, reject. Otherwise set c=v/u and solve over Q

    sigma z=c^(-1)z.                                       (11)

If the kernel is zero, reject. Otherwise it is one F-line, of ordinary dimension m: the ratio of any two nonzero solutions is fixed by sigma. Intersect that rational space with I by HNF and solve exact nonzero SVP there in the original Gram q.

Every accepted false center therefore returns a valid original nonzero word, not an approximate tag or an unverified grade. If a center satisfies (2) for a first x, its prefix contains (sigma x,x), so (11) contains x and the exact section minimum is mu. Taking the least verified grade over a bank returns a global shortest word whenever at least one datum is protected.

For sigma=5 the final section has dimension two. More generally its cost is 2^O(m) times a polynomial in original heights. A bank covering only one first supplies search, not automatically the entire global shell.

## 5. Rational implementation and original-bit costs

The local center projectors are rational complex matrices because v_nu is a rational complex pair. The factors sqrt(nu alpha) and sqrt(nu(sigma alpha)) in (1) need not belong to a common polynomial-degree field. We never adjoin all of them symbolically. Each is an individually computable positive real algebraic number of degree at most 2n. Certified interval evaluation of these numbers and the cyclotomic embeddings computes all entries of the real Gram H to any required binary precision in polynomial bit time.

In the actual ordinary basis of Gamma, let G_pair be its written rational raw Gram. The exact local construction implies

    delta G_pair <= H <= delta^(-1) G_pair.

A positive rational eigenvalue lower bound for G_pair, obtained from its determinant and trace, supplies a polynomial-bit absolute error target. Round the entries symmetrically to an operator error <=epsilon, then subtract epsilon times the identity. For 2epsilon <= (delta/4)lambda_min(G_pair), the result lies between (3/4)H and H. Average it under the finite scalar group generated by the actual mark. Congruence preserves both Loewner inequalities because H is invariant. This gives exactly rational invariant H' satisfying (9).

The matrix dimensions, the HNF basis in (3), the actual mark, the field arithmetic, and all needed precisions have polynomial bit height in n, the original input length beta, and the written center length. The above argument uses the known lower bound delta lambda_min(G_pair); it does not assume well-conditioned original coordinates. There is no exponential extension degree from independently selected square roots.

The rank-two canonical filtration has expected quantum cost

    2^O(log^2 n) poly(beta + center_length),                   (12)

with a fixed exponent on original heights. The published zero-error contract returns a certified correct filtration or recognized failure; retrying gives the stated expected cost. A bounded retry policy declares failure with the appropriately allocated probability. The original-word section solve adds 2^O(m) poly(beta+center_length). Every false or empty center is charged.

In particular a strict quasipolynomial bank of polynomial-height local projective centers is a priced input for this reader. This is a processing theorem; it is not a proof that such a bank can be generated with a hit on every source.

## 6. A weaker product-error condition

Uniform (2) is sufficient but unnecessary. For any supplied positive rational local anisotropies d_nu, use

    H_nu=d_nu P_nu+d_nu^(-1)(1-P_nu),
    a_nu(x)=d_nu(1-e_nu(x)^2)+d_nu^(-1)e_nu(x)^2.

The relative local determinant remains one. The exact retention quantity is

    rho_H(sigma x,x)=GM_nu[a_nu(x)||y_nu(x)||^2].            (13)

A certified bound on this actual product below g/4 gives precisely the same rational rounding and prefix proof, with the minimum d_nu or d_nu^-1 used in the precision bound. A simpler sufficient inequality at a first is

    GM_nu a_nu(x) < 1/(8n),                                (14)

because GM||y||^2<=2mu<=2ng. For the unrounded metric alone, any bound GM a_nu<1/(2n) already makes a protected orbit have scale below g; a rational cutoff and rounding must then use its proved spare margin.

If the actual errors are positive and known, the local minimizing choice is d_nu=e_nu/sqrt(1-e_nu^2), with a_nu=2e_nu sqrt(1-e_nu^2); endpoints use limits and positive approximations. This is an existence calculation, not an algorithm for learning unknown errors. The errors and anisotropies may be extremely unequal across places. The theorem does not replace a product by an arithmetic average, and does not assert that all anisotropy assignments can be tried at strict quasipolynomial cost.

## 7. Geometry antecedents and precise remaining task

The operative spherical join in the local [tetrahedral-enumeration geometry source](/Users/sasha/Research/tetrahedral-enumeration/bipyramid.md), under "Universal spherical triangulation and forgetting orientation", realizes C_m*C_m. Its four cross edges per tetrahedron have fixed length pi/2. Refining its two circular factors alone therefore does not give the small Hopf-base patches used above. The related sparse-page and suspension constructions encode combinatorial geometry; they do not supply an original-metric minimum-bearing center by themselves.

The earlier HOPF_SUSPENSION_CELLS_AND_ORIGINAL_AFFINE_LABEL_READOUT.md gives per-cell original-coordinate decoding and paid sparse-active covers. PROJECTION_AWARE_HOPF_BATCHING_AND_AFFINE_OFFSET_SCOPE.md batches whole fibers and suspension latitudes through actual rational projections. [tensor product-width sections](https://github.com/sashakolpakov/hooiwagen/blob/426aa14ccdfdc2300488c40e24244f8e6e0aa6da/research-audits/dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md) proves the product-height canonical-prefix lemma used here. This note changes the acquisition target to a compact, weighted local CP^1, retains its actual original pair module, and gives a constant native-rank original reader without a relative ratio imbalance cost.

The universal relative-ratio companion is [relative-ratio companion](RELATIVE_RATIO_CENTERS_AND_EXACT_MINIMUM_READOUT.md), reviewed source-draft SHA a9b6049b8ca0cfafabe082881da58bb5726817960f0cc5ee3524d05fb6c9396e. The present theorem does not require a common field element approximating all ratios. Its local projective centers can vary independently, but producing or jointly processing a minimum-bearing collection remains necessary. In particular no independent per-place product grid is being charged as one quasipolynomial query.

The next possible constructive interface is a source-acquired, low-real-parameter family of these compact projective data. A joint sign-condition traversal can be applied only after its parameter count, degrees, exact arithmetic and original-minimum coverage are established. None of those coverage claims is inferred from the present reader.

