# Comparing many CRT packets on one physical graph

At one integer carry of a native join write \(\Delta=A(u)-B(v)-jp\), and take \(H\ge2\) with \(|\Delta|\le H\) on the physical grade. Choose distinct small primes \(\ell_1,\ldots,\ell_m\). The exact bits \(t_i=1[\Delta\ne0\bmod\ell_i]\) have weight zero on a correct pair and weight at least \(d_0=m-\lfloor\log_2 H\rfloor\) on any incorrect pair. We use \(d_0>0\). Walsh contraction on each residue alphabet gives the same comparisons. All costs include the original physical grade and any previous restrictions. [Hadamard comparison windows](HADAMARD_SHARED_KEY_WINDOWS.md)

Suppose binary predictions \(\widehat t_i\) are computed on the original record by small local factors in a common graph. For example one predicts each endpoint's residue from a bag of its digits and compares the predictions, or predicts the comparison bit directly from a joint bag. The latter can use correlations between the two sides. Let \(D=\sum_i\widehat t_i\). Have each factor contribute its bit at a bag where it is evaluated. A tree decomposition with at most \(W\) assignments to a bag then counts all pairs at each \(D\) with one \(0,\ldots,m\) additive counter. Ordinary sum-product on matched separators also works for pins of the physical digits. This assumes the decomposition includes the native children's original grade constraints. Compute \(t_i\) itself on the same graph whenever needed by adjoining the additive residue of \(\Delta\) modulo that single prime. At a join charge the product of the active small moduli and the cost of the actual separator table. Predictions and latent states must be deterministic functions of each physical record, or the counts and state preparation use their representation multiplicities.

## An exact replacement for accumulated packets

Write \(E(x)=\sum_i1[t_i(x)\ne\widehat t_i(x)]\) for paired record \(x\). If \(E(x)\le e\) everywhere and \(2e<d_0\), the local test \(D\le e\) is precisely the full integer equality. Indeed true records have \(D\le e\), and false ones have \(D\ge d_0-e>e\). Its conditional counts and state preparation cost \(\operatorname{poly}(m,W,\text{graph size})\), apart from the arithmetic precision and original constraints. The error budget can grow linearly with the number of packets. If one predicts endpoint symbols separately, the sum of their two error counts bounds \(E\).

For additive endpoint approximations one can check a deterministic wordwise budget. Combine the true and predicted discrepancies before computing their difference. At packet \(i\), record all physical transitions at which the predicted and true discrepancy increments differ modulo \(\ell_i\). If a record's terminal discrepancies differ then at least one of its used transitions is recorded there. Weight each transition by its number of affected packets and maximize the additive cost on the physical grade graph. Include any discrepant affine offsets as initial transitions. The maximum bounds \(E\). For example, a local prediction may use one bag of digits and a small number of global additive counters shared by all packets. A coefficient mismatch at a zero digit contributes no error. Max-plus transfer accepts any deterministic cancellation already encoded in the states. The algorithm never assumes it can adjoin all true residue counters simultaneously.

## Correcting an approximate comparison by counting its errors

There is an input-calibrated operation when the global maximum is too large. Let
\[
 F_1=\#\{i:\widehat t_i=1,\ t_i=0\},\qquad
 F_0=\#\{i:\widehat t_i=0,\ t_i=1\}.
\]
Take the union of any chosen bins \(D=d\) as initially accepted. At a rejected bin every true record has \(F_1=d\). At an accepted bin every false record has \(F_0\ge\max(0,d_0-d)\). Thus the following nonnegative mass bounds the number of classification errors at every physical prefix. In an accepted bin sum \(\binom{F_0}{k}/\binom{d_0-d}{k}\), with \(0\le k\le\max(0,d_0-d)\), using the value 1 at \(k=0\). In a rejected bin sum \(\binom{F_1}{k}/\binom d k\), with \(0\le k\le d\). Allow different \(k\)'s at different bins up to a fixed cap \(k_*\). Each numerator costs at most \(m^{k_*}\) joint queries, each adjoining at most \(k_*\) true residue counters to the original *prediction* graph. This follows by summing the indicators over subsets of that many packet errors. One may include previously acquired small common counters on the graph at their full combined cost.

First compute these bounds on the entire graph. At every \(d\) choose the cheaper of the accepted and rejected estimates and their orders. Keep those choices fixed during prefix descent. Write \(U\) for the resulting total bound. At a prefix with bound below 1, the predicted acceptance decisions are exact throughout that prefix. At a prefix with bound at least 1, split it and repeat, verifying physical pairs directly at leaves. At each depth at most \(\lfloor U\rfloor\) prefixes expand, since the same nonnegative mass adds over disjoint prefixes. This computes exact hit counts, emptiness and arbitrary priceable signed counts at a cost polynomial in \(1+U\), the depth and alphabet size, times the stated moment cost. The number of earlier packet cuts and \(m\) may greatly exceed \(k_*\). This procedure can correct both falsely retained and falsely omitted physical words.

For preparing one word a relative estimate suffices. If the accepted bins have \(T>0\) pairs and their false-positive bound is \(U_+\), a uniform record from those bins succeeds with probability at least \(\max(0,1-U_+/T)\). The resulting state after physical verification is uniform over the accepted genuine records with unique encodings. The rejected-bin error bound controls any required completeness across all records.

The predictors can be obtained before selecting a minimum. In each proposed small bag and for each of its assignments, one extra true residue counter gives the bit counts at packet \(i\) on the full grade. Their majority minimizes the marginal classification error among that bag's lookup tables. For endpoint predictors use the most frequent residue. The moment certificate then tests these local choices *jointly*. One may also use any written competing tables and compare their certificates at their actual cost. Small marginal errors alone can still conceal all true records. In particular predicting every bit as 1 can give a very low *relative* error on an exponentially sparse true set while discarding that whole set.

## Acquiring a scalar predictor by convex regression

The individual comparisons may each be hard to predict while their *sum* \(d(x)=\sum_i t_i(x)\) is easy to predict on the physical record. Let \(s_\theta(x)=\sum_{j=1}^h\theta_{j,v_j(x)}\) for local observations \(v_j\) on a common graph. The parameter box is \([-G,G]\) in every coordinate, for an integral \(G\ge1\). No table entries or active conductor coordinates are supplied. For \(k\ge1\) minimize the convex polynomial

\[
                     V(\theta)=\sum_x(s_\theta(x)-d(x))^{2k}.
\]

Compute its value and gradient without carrying the full tuple of true residues. Expand only the powers of \(d\). Each term needs at most \(2k\) actual residue counters, and its coefficient uses univariate moments of the additive local score \(s_\theta\) on that restricted graph. The binomial shift of a partial moment vector processes real or rational score increments without a score table. Pinning one local observation computes the corresponding gradient entry. An alternative expansion into specified local features and raw packets costs \((1+h+m)^{O(k)}\) transfers. Both prices include the combined sizes of the requested small counters and the written prediction graph.

One can find a rational point with value at most the infimum plus 1 in polynomial oracle complexity. Indeed let \(N\) be the total record count. For a sup-norm displacement \(r\le1\) within the box the objective changes by at most \(Lr\), where \(L=1+2kNh(1+hG+m)^{2k-1}\). The box has a full-dimensional ball, and contracting it about an optimum by a factor \(1/(8G L)\) gives a box of radius \(1/(8L)\) inside the optimal sublevel plus \(1/2\). Rational value and gradient evaluations separate a rational sublevel constraint. Ordinary weak ellipsoid feasibility plus bisection to constant additive tolerance therefore costs polynomially in the number of parameters and the logarithms of \(L,G\) and the initial objective range. Tighter constant tolerances give the asserted additive 1. With polynomial working bit lengths, the exact rational contraction has polynomial bit growth in those lengths, the graph length, \(k\) and \(\log(2+N)\).

Round each selected entry to the nearest multiple of \(1/(8h)\) and classify a record as genuine when the resulting \(\widetilde s\le d_0/2\). This compilation uses an integer counter of range \(O(1+h^2G)\), independent of \(\prod_i\ell_i\). If the classification is wrong then \(|s_\theta-d|\ge d_0/2-1/16\), since \(d=0\) or \(d\ge d_0\) and the rounding changes the score by at most \(1/16\). Thus the count of errors has the nonnegative upper bound

\[
           \frac{V(\theta)}{(d_0/2-1/16)^{2k}}.
\]

The same numerator with a prefix pin is priced by the earlier \(2k\)-packet transfer. Splitting only prefixes where this mass reaches one gives an exact count and preparation as above. This competition with the *best unknown additive local score* handles cancellations between prediction errors on different packets. It costs polynomially in \(G\) for the compiled classifier and logarithmically in the total number of records for the regression oracle precision. An absent low-residual predictor does not give an emptiness certificate.

## The need for information beyond isolated digit bags

Suppose a child admits a full \(s\)-bit cube with different integer raw labels for each assignment. For instance, where signed magnitudes on one proper part of a minimum can vary freely, a raw collision gives a nonzero native half-difference of energy strictly below that minimum. Fix a height bound for differences of any two raw labels on this cube, and let \(d_0\) use this bound. Suppose each *endpoint symbol* predictor depends only on a common \(J\)-valued observation and at most \(b\ge1\) of the cube's sites. Call an assignment good if at most \(e<d_0/2\) packet predictions disagree with its true code. There are at most \(mb\) site–packet incidences. Choose \(s'\ge \lfloor s/2\rfloor\) sites of degree at most \(2mb/s\), and fix all other sites arbitrarily.

Two good assignments with the same observation have predicted code distance at least \(d_0-2e\). Changing \(t\) of the selected sites changes at most \(2mbt/s\) predictions. Hence in each observation fiber the good assignments form a binary code of distance at least \(d_*=\lceil(d_0-2e)s/(2mb)\rceil\). Disjoint Hamming balls in the \(s'\)-cube give the good fraction at most

\[
   \min\left(1,\frac{J}{\sum_{h=0}^{\min(s',\lfloor(d_*-1)/2\rfloor)}
              \binom{s'}h}\right).
\]

The same bound applies after averaging over the fixed sites. This limitation concerns accurate *endpoint* decoding on a whole sign cube. Joint predictors of the comparison bit and certificates restricted to particular predicted bins need only distinguish the native join. No universal bound on their attained error mass, or on the width of a successful prediction graph, follows from this packing argument.
