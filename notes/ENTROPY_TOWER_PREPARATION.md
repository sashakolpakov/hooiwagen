# A certified initial state from local marginals of the true shell

The unmasked root histogram gives the minimum energy \(e\), its physical multiplicity \(M\), and low-order marginals of the uniform shell law. These determine a normalized initial state on physical bits and a computable lower bound on its ground probability. A suitable source can have ground probability one even when individual trial transcripts have exponentially small prior probability. The test does not require isolation or a bound on the number of minimizing orbits.

## Training at the first occupied score

Use a canonical encoding with one valid transcript per physical word. Select the first occupied positive energy in the affordable interval from the same unmasked root histogram \(C\) used for the marginals. Write \(P\) for the uniform distribution on the \(M=C(e)\) valid physical words, expressed by their canonical bits \(X_1,\ldots,X_d\). Each physical bit used below is an input or a wire of the independent binary trial cube. Gate auxiliaries can be omitted from the prepared state because the verifier recomputes them deterministically. [Full-input score and energy readout](FULL_INPUT_ROOT_READOUT.md)

For any set \(I\) of at most \(k+1\) bits, delete the corresponding binary factors from \(C\) and translate the target by the weights of the requested ones. This prices every assignment on \(I\) from the same model. Each inverse contributes a signed sum on two modular progressions. For a fixed-dimensional mixed-difference model, \(k+1\) deletions add \(O(k+1)\) variables to the polynomial-weighted integer count, with \(2^{k+1}\) parity choices. For fixed \(k\) the price is polynomial in the model, the bit lengths, and the number of assignments queried. Growing \(k\) requires an explicit bound for the growing-dimensional pricer. [Joint binary-factor division](ROOT_ORBIT_MOMENT_READOUT.md)

Choose a directed acyclic graph on the physical bits with at most \(k\) parents \(\mathcal P_i\) for bit \(i\). In topological order prepare the conditional probabilities

\[
        Q(X_i=a\mid X_{\mathcal P_i}=u)
          =\frac{P(X_i=a,X_{\mathcal P_i}=u)}{P(X_{\mathcal P_i}=u)} .
\]

For a parent configuration with zero denominator, use any fixed normalized conditional, for example the deterministic value zero. Such a row has no weight under \(P\), even if \(Q\) reaches it. Controlled binary rotations prepare a pure state with amplitudes \(\sqrt{Q(x)}\), where \(Q\) is the product of these local conditionals. All \(2^k\) rows can be priced before a physical prefix is selected.

Use natural logarithms. The input tables give the number

\[
          \Delta=\sum_i H_P(X_i\mid X_{\mathcal P_i})-\log M .
\]

It is exactly the relative entropy \(D(P\Vert Q)\), because each conditional's cross entropy under \(P\) equals its conditional entropy. For the actual ground event \(A\),

\[
 D(P\Vert Q) = -\log Q(A)+D(P\Vert Q(\,\cdot\,|A)),
 \qquad Q(A)\ge e^{-\Delta}.
\]

Every ground record has positive \(Q\)-probability. The certificate uses both the local uncertainties and the **unmasked physical multiplicity**. If \(\Delta=0\), the prepared distribution is uniform on the entire physical ground shell. Otherwise fresh classical trials cost \(O(e^\Delta\log(1/\eta))\) to find a ground word with failure probability at most \(\eta\). Standard amplitude amplification using the original energy and membership verifier costs \(O(e^{\Delta/2}\log(1/\eta))\) preparations and inverses with a verified upper bound on \(\Delta\). Approximate rotations can be taken to trace error less than \(e^{-\Delta}/4\) per prepared source before amplification. Their required precision has polynomial dependence on the input bit lengths and \(\Delta+\log(d/\eta)\).

## Which dependence structure is affordable?

For a fixed bit order, try every choice of at most \(k\) earlier parents independently at each bit. Choosing the least conditional entropy at each step minimizes the sum for that order. This needs \(d^{O(k+1)}\) local tables including the table entries for fixed \(k\). For one parent with unrestricted order, a directed spanning tree rooted anywhere has entropy sum

\[
     \sum_i H_P(X_i)-\sum_{\{i,j\}\mathrm{\ in\ the\ tree}} I_P(X_i;X_j).
\]

A maximum-weight spanning tree on the known pairwise mutual informations acquires the best tree. Adding zero-weight edges also permits an independent forest. For bit complexity, evaluate the rational-count entropies with absolute error \(O(\xi/d)\) per local objective. Fixed-order optimization or the spanning-tree calculation then has total entropy within \(O(\xi)\) of the best and yields a certified upper bound for the selected model. This needs polynomially many precision bits in the input size and \(\log(d/\xi)\). Exact comparisons of arbitrarily close real entropies are unnecessary.

The same calculation can retain only an interface \(Y\) of physical bits if a separately priced tower decoder lists the omitted affordable physical completions for any proposed interface. If each occupied interface at the target energy has at most \(K\) completions, its entropy under the uniform physical law satisfies \(H_P(Y)\ge\log M-\log K\). For a model on the retained bits alone the probability that the drawn interface has a genuine minimum completion is therefore at least

\[
       \exp\!\left(\log M-\log K-
               \sum_{i\ {\rm retained}} H_P(Y_i\mid Y_{\mathcal P_i})\right).
\]

This requires the decoder to find a minimum whenever the drawn interface is occupied, with failed attempts also charged. Exact uniqueness gives \(K=1\). An available upper bound on the shell average of the logarithm of the fiber size can replace \(\log K\).

## Conditioning on an actual carry before the next bits are prepared

For the integer packed score, flip negative-weight bits and translate the target so that the equation is \(\sum_i w_i b_i=s\), with \(w_i>0\). This section samples the full transcript. Zero-weight bits are independent uniform bits on the attained fiber and can be appended. The auxiliary prime can be chosen larger than twice the original integer score range, so this transformation uses the exact feasible integer score. Group the positive weights by their distinct increasing dyadic valuations \(v_1,\ldots,v_l\). Write \(B_j\) for the bit group at level \(j\), \(w(B_j)\) for its integer contribution, and choose a sentinel \(2^{v_{l+1}}>\sum_i w_i\).

For horizon \(h\ge1\), let \(j'=\min(j+h,l+1)\). After preparing groups before \(j\), the source knows the actual integer residual \(u_j=s-\sum_{a<j}w(B_a)\). Abort with a distinct flag if \(u_j<0\) or \(2^{v_j}\nmid u_j\). Otherwise the source can compute

\[
 R_{j,h}=(u_j/2^{v_j})\bmod 2^{v_{j'}-v_j}.
\]

On **every true transcript** the same reading is the reduction of \(\sum_{a=j}^{j'-1}w(B_a)/2^{v_j}\) modulo that power of two. Thus the true table \(P(B_j,R_{j,h})\) is acquired using at most the bits of these \(h\) groups, even when the previous partial sum uses nearly every score bit. Form the table by enumerating the attained patterns of the local groups and aggregating by their actual readings. A huge unoccupied modulus range is never enumerated. The source samples \(B_j\) from \(P(B_j\mid R_{j,h})\); an unobserved reading can abort. No actual future bit is consulted at preparation time. Extra earlier parents can be included in the same training table if paid for.

With the abort outcome present the operation is normalized. On a true transcript its probability is exactly the product of the chosen conditionals. Consequently its ground mass is at least \(\exp(-\Delta_h)\), where

\[
       \Delta_h=\sum_{j=1}^l H_P(B_j\mid R_{j,h})-\log M_+ .
\]

Here \(M_+\) counts the positive-weight bit patterns at the target, dividing \(M\) by the known multiplicity of any zero-weight bits. Increasing the horizon retains every shorter reading by modular reduction, so the certified exponent cannot increase. When the horizon reaches the sentinel at every level, the reading determines the entire residual on the true law. Independence of the original unconstrained bits then makes it a sufficient statistic for the conditional next group; this limiting construction is the exact uniform bridge. The price at finite horizon includes the joint marginal order and the local pattern count. In particular for bounded \(h\) and bounded group size all tables are affordable at a fixed-dimensional root model. No universal sufficient horizon follows from this argument.

The full residual is sufficient at every level, so the chain rule gives \(\Delta_h=\sum_j I_P(B_j;u_j\mid R_{j,h})\). Write \(W_{\rm past}\) and \(W_{\rm future}\) for the sum of the input weights before level \(j\) and from level \(j\) onwards, respectively. On the true law \(u_j\) ranges in an interval of length at most \(\min(W_{\rm past},W_{\rm future})\). Equal readings require the remaining possibilities to be separated by \(2^{v_{j'}}\). This yields the entirely input-derived bound

\[
       \Delta_h\le \sum_j\log\!\left(1+
       \left\lfloor\frac{\min(W_{\rm past},W_{\rm future})}{2^{v_{j'}}}
          \right\rfloor\right).
\]

For instance, when every past range is shorter than its horizon modulus the finite-horizon construction is already exactly uniform. Verified tighter ranges at the target may replace these unconditional ranges.

At horizon one there is also a source requiring no learned marginals. For each group choose uniformly among all patterns meeting the required local residue, aborting when none exist. Let \(c_j\) be the largest number of group patterns in any one local residue cell, using the sentinel for the final group. Every true transcript has probability at least \(1/\prod_j c_j\); hence the ground mass is at least \(M_+/\prod_j c_j\). The table costs \(2^{|B_j|}\) operations per group. This mandatory arithmetic conditioning applies independently of sparsity of any numerator.

## Unmasked native check

The Gaussian input \(x+2y=0\bmod5\) used the same 13-bit independent cube and one unmarked histogram as the quartic orbit decoder. The first positive energy was five, with four physical words. The source retained the ten coordinate one-hot bits and evaluated validity on the resulting coordinates. It used the unmarked histogram to train its distributions before enumerating any completed ground words. Exact enumeration of the \(2^{10}\) prepared bit assignments then verified normalization and the bound in all three cases.

| Prepared source | Certified lower bound | Actual ground mass |
| --- | ---: | ---: |
| Independent physical bits | 0.0444946289 | \(729/16384\) |
| Best pairwise tree | 0.5443310540 | \(7/12\) |
| Up to three earlier parents per bit | \(1\) | \(1\) |

Across the three models the replay used 386 distinct local tables. It checked the entropy inequality exactly by raising the rational success probability to power \(M\) and comparing with the rational number \(\exp(-M\Delta)\). The replay stores this small root histogram explicitly. For larger inputs the costs of acquiring its compressed representation and of each requested marginal are part of the preparation. There is no general upper bound here on the fitted entropy gap or on the cost of acquiring that representation. [Executable exact-mass check](../code/experiments/entropy_tower_state.py)
