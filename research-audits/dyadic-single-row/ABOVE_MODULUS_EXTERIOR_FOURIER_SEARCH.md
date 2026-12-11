# Searching determinant readings above the graph modulus

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) with dyadic \(n\ge2\), let \(K=\mathbb Q R\), and let \(L=\{(x,y)\in R^2:y=Hx\bmod QR\}\), for any integer \(Q\ge2\). Write \(q\) for the sum of coefficient squares in both tracks and \(\operatorname{av}\) for the mean over all \(n\) embeddings. Given one nonzero graph word \(v\) of squared grade \(m=q(v)\), all words through a rational squared cap \(B\ge0\) have their determinant with \(v\) on a deterministic list of cost
\[
        2^{O((1+mB/Q^2)\log^2(2n))}\operatorname{poly}(\beta).
\]
Here \(\beta\) includes all written inputs. For each nonzero determinant a second list prices its entire affine fiber. If at least one word through the cap lies outside the anchor line, two passes price the full nonzero ball. Otherwise the procedure certifies that the cap reduces to homogeneous search on this single saturated line. Taking \(B\) to be a known incumbent gives the global shortest word and every tie once the indicated single-line search, if needed, is completed. The earlier determinant-coordinate search prices the coefficient one-norm of the direction, and the complementary-line search prices a specific isometric model and its orthogonal projection. [Gaussian determinant fibers](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) · [Complementary-pair graph fibers](COMPLEMENTARY_PAIRS_AND_GRAPH_FIBERS.md)

## A list controlled by the mean embedding size

For a graph word \(w\) through \(B\), set \(z=\det(v,w)/Q\). The graph congruences make \(z\in R\). At each embedding \(|\det(v,w)|\le\|v\|_2\|w\|_2\). Cauchy–Schwarz across embeddings gives
\[
           \operatorname{av}|\sigma z|\le D=\sqrt{mB}/Q .
\]
In fact the image ideal is \(J_v=(v_1,(v_1H-v_2)/Q)\), by writing \(w=(x,Hx+Qy)\). A nonzero \(z\in J_v\) has \(\operatorname{av}|\sigma z|\ge(NJ_v)^{1/n}\) by the integer ideal index and AM–GM. Thus a smaller \(D\) excludes off-line words immediately. To handle the general case, extend the integral coefficients \(z_j\) to a function \(f\) on \(\mathbb Z/(2n)\) by \(f(j+n)=-f(j)\). For the Fourier transform normalized by \(1/(2n)\), the even coefficients vanish and the odd coefficient at \(s\) is \(z(\exp(-\pi i s/n))/n\). Thus the Fourier algebra norm \(\sum_s|\widehat f(s)|\) equals \(\operatorname{av}|\sigma z|\), with no factor depending on \(n\).

Here is an explicit enumeration with no random trials. Take \(M=\max(1,\lceil\sqrt{2mB}/Q\rceil)\), computable by integer comparisons. The sum of the absolute real and imaginary parts of the Fourier coefficients is at most \(\sqrt2D\le M\). Accordingly \(f(j)\) is the expectation of a bounded function \(M\operatorname{Re}(\epsilon\exp(\pi i s j/n))\), using \(\epsilon\in\{1,-1,i,-i\}\) and one additional zero function. The distribution uses the absolute real and imaginary Fourier parts divided by \(M\), and assigns the unused mass to zero. This distribution is needed only for the existence proof.

Let \(N=64M^2\lceil\log_2(4n+1)\rceil\). Hoeffding's inequality gives failure probability at most \(2\exp(-N/(32M^2))\) at one site for error at least \(1/4\) in the empirical average. A union bound over \(2n\) sites gives probability less than one. Enumerate all \((8n+1)^N\) ordered samples. For each, round every coordinate of its approximate average to the nearest integer, taking a fixed choice at a tie. At least one sample rounds to each eligible \(f\).

It suffices to approximate the unscaled phases to absolute error \(1/(16M)\). All needed real parts, including the quarter phases, are \(\cos(\pi j/n)\), using signs, periodicity and \(i=\exp(\pi i/2)\). On \(0<j<n\) these are the distinct roots, in decreasing order, of the degree-\((n-1)\) Chebyshev polynomial \(U_{n-1}\). Its recurrence gives coefficients of \(O(n)\) bits. Rational real-root isolation and dyadic refinement give a common rational precision with polynomial bit cost in \(n,\log(2M)\); the two endpoints are exact. The approximate average differs from the exact one by at most \(1/16\), leaving strict room for integer rounding on each good sample. Accumulate the rational samples and round exactly. Reject outputs that violate antisymmetry, retain the first \(n\) coordinates of the rest, and deduplicate or recheck repeated candidates. The stated bound includes all incorrect samples, arithmetic and duplicate processing.

The same explicit list works for \(\xi\in t+R\) with an arbitrary known \(t\in K\) and \(\operatorname{av}|\sigma\xi|\le D\). The sampling argument applies to its rational antisymmetric coefficients without change. At site \(j\) round the approximate average into the known grid \(t_j+\mathbb Z\), using \(t_{j+n}=-t_j\). Every true sample within \(5/16\) recovers the exact rational coefficient. Comparisons use the written rational shifts, so the work per sample depends polynomially on their bit lengths.

There is also a polynomial-size list at each fixed \(D\). The quantitative idempotent theorem for integer-valued functions bounds the number of signed coset indicators representing \(f\) by \(L_D=\exp(D^{4+o(1)})\) as \(D\) grows. Every nonsingleton subgroup of \(\mathbb Z/(2n)\) contains the half turn. Subtracting the half-turn translate therefore annihilates its coset indicators, while the difference is \(2f\). Counting the two entries contributed by each singleton gives \(4\sum_{j<n}|z_j|\le2L_D\). Enumerating signed coefficient sums up to this bound suffices. This is the earlier correlation sparsity argument applied to the **determinant divided by \(Q\)**. The elementary list above gives explicit uniform costs without a constant from the structural theorem. [Correlation sparsity](../../CORRELATION_ROUTE.md) · [Sanders, Bounds in Cohen’s Idempotent Theorem](https://doi.org/10.1007/s00041-020-09732-y)

## One anchor prices every off-line fiber

For each proposed \(z\ne0\), impose \(\det(v,w)=Qz,\ w\in L\) by integral normal forms. Skip empty fibers. From any physical lift \(w_0\) put
\[
 \alpha=v_1\bar v_1+v_2\bar v_2,\qquad
 t_0=(\bar v_1w_{0,1}+\bar v_2w_{0,2})/\alpha,\qquad
 I=\{c\in K:cv\in L\}.
\]
The denominator \(\alpha\) is totally positive. All lifts have parallel scalar \(t\in t_0+I\) and exact decomposition
\[
      w=t v+(Qz/\alpha)(-\bar v_2,\bar v_1).
\]
For every \(c\in I\), the determinant \(\det(cv,w_0)/Q=cz\) belongs to \(R\). Consequently the unknown \(zt\) lies in the known rational coset \(zt_0+R\). At every embedding the two terms in the decomposition are orthogonal, and the squared norm there satisfies
\[
     \sigma(\alpha)|\sigma t|^2+
       Q^2|\sigma z|^2/\sigma(\alpha)\ \ge\ 2Q|\sigma(zt)|.
\]
Hence \(\operatorname{av}|\sigma(zt)|\le B/(2Q)\). Use the translated-grid list above at this cap. For each putative \(\xi=zt\), divide by \(z\), reconstruct \(w\), and check integral coefficients, graph membership, nonzeroness and actual energy. The integral equations for \(w_0\), their HNF lift, the scalar \(zt_0\), and field inversions have polynomial bit length in the input and the generated coefficients. All first-list coefficients have absolute value at most \(M+1\), even for samples that miss the Fourier target.

This prices every off-line word in
\[
     2^{O((1+(mB+B^2)/Q^2)\log^2(2n))}\operatorname{poly}(\beta).
\]
Suppose \(m\le B\). If one such word is found, repeat with it as the anchor. The two different field lines intersect only at zero, so the union of the off-line lists contains the full nonzero ball. If the first pass is empty, every word through \(B\) lies in the exact saturated lattice \(Iv\), computable by HNF. Its homogeneous unary minimum is then the full graph minimum. In either case the two-pass cost or the cost of producing the single-line certificate is \(2^{O((1+(B/Q)^2)\log^2(2n))}\operatorname{poly}(\beta)\). A general unary shortest-vector call, when still needed, has its own cost.

## One weighted line chart or two independent anchors

For each candidate \(z\), impose \(\det(v,w)=Qz,\ w\in L\) by integral normal forms. A nonempty fiber is \(w_0+P\), where \(P=L\cap Kv\) is the full saturated line. A chart on this line can price its zero reading and can also handle other fibers directly.

Suppose an acquired and verified chart writes \(P=c\pi^eR\), where \(c=(c_1,c_2)\in K^2,\ \pi=1-X,\ 0\le e<n\), with \(c_1\bar c_1+c_2\bar c_2=h\rho\), \(h>0\) rational and \(\rho\in K^+\) totally positive. Put \(a=\operatorname{av}(\rho)\) and \(\kappa=\lceil a/\min_\sigma\sigma\rho\rceil\). It can be computed by binary search for the least integer \(k\) making multiplication by \(k\rho-a\) positive semidefinite in the trace metric. Rational matrix arithmetic, including the inverse of multiplication by \(\rho\), gives a polynomial-bit initial upper bound. The chart supplies the nonzero incumbent \(c(1-i)^{\lceil2e/n\rceil}\) of squared grade at most \(4ha\). Use that word or any cheaper acquired word on the line as \(v\), and put \(B=m\).

Project \(w_0\) orthogonally onto \(Kv\), obtaining \(c t_0\). The scalar \(t_0=(\bar c_1 w_{0,1}+\bar c_2 w_{0,2})/(h\rho)\) has rational power-basis coefficients. An affordable word \(w_0+cu\), \(u\in\pi^e R\), has
\[
          q_0(t_0+u)\le B/(h\min_\sigma\sigma\rho).
\]
Round \(-t_0\) coefficientwise to an integer vector \(r\). Then \(|u_j-r_j|\le2|u_j+(t_0)_j|\), also at ties. Enumerate the integral corrections \(u-r\) of squared norm at most \(16\kappa\), as sums of signed coefficient units. Test \(u\in\pi^eR\) and the full physical grade. Perform the same search on the zero reading with the physical zero discarded. This lists the entire nonzero ball, including ties, in
\[
   2^{O((1+(m/Q)^2)\log^2(2n))}\,n^{O(1+\kappa)}\operatorname{poly}(\beta).
\]
In particular \(m=O(Q)\) and \(\kappa=O(\log n)\) suffice above the usual determinant threshold. For a larger prescribed cap replace \(16\kappa\) by \(\lceil4B\kappa/(ha)\rceil\) and retain \(D^2=mB/Q^2\). [Acquiring a physical dyadic chart](BLIND_COMPLEMENTARY_LINE_RECONSTRUCTION.md)

Alternatively, supply two graph words \(v_1,v_2\) independent over \(K\), with grades \(m_1,m_2\). Generate both lists at cap \(B\). Every pair of proposed determinants determines a unique candidate \(w\in K^2\) by two linear equations. Check its integral coefficients, graph membership, nonzeroness and physical grade. This prices the whole nonzero ball in
\[
          2^{O((1+(m_1+m_2)B/Q^2)\log^2(2n))}\operatorname{poly}(\beta).
\]
The method uses arbitrary coefficient profiles and ideal classes in this case. For instance, two independently supplied words of grade \(O(Q)\) give exact global SVP by taking their smaller grade as the cap. The search cost is conditional on acquiring the indicated words or chart.
