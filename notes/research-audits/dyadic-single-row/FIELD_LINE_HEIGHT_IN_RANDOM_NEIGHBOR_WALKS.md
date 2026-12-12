# Recovering a field line by random changes of lattice and metric

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(n\ge2\) dyadic, \(m=n/2\), and let \(L\) be an \(R\)-lattice of rank \(r\ge2\) with invariant Euclidean metric. For a nonzero field subspace \(W\), write \(g_L(W)=\operatorname{covol}(L\cap W)^{2/\dim_{\mathbb Q}W}\), and write \(g_L\) for the ambient value. A move changes the lattice at a finite prime or the Hermitian metric at a complex place. A spherical move selects a shape using any rule based on the full input and the history. It then chooses the orientation uniformly in the compact group of the current local lattice or Hermitian space. Successive orientations are fresh conditional on the past.

For each fixed rational field line \(U\), the variable
\[
              Z_t(U)=\bigl(g_{L_t}/g_{L_t}(U)\bigr)^{mr}
\]
is a nonnegative martingale. Thus the probability that one such walk ever makes \(g_{L_t}(U)\le g_{L_t}\) is at most \(\min(1,Z_0(U))\). Returning \(U\) as the first canonical term requires this inequality. The bound covers arbitrary aspect ratios, indices, choices of place, and stopping times. It sums over any prescribed finite set of lines, including all lines of an original first shell. Restarts and branches generate additional trials. The single-place inverse-square integral and a finite-place primitive-content process have antecedents. [Half-field angle decoding](HALF_FIELD_LINE_ANGLE_DECODING.md) · [Projective sampling](PROJECTIVE_SAMPLING_OF_AFFORDABLE_FIELD_LINES.md#adaptive-filters-and-the-canonical-filtration)

## The two local volume identities

At one complex place use coordinates orthonormal in the current metric. Replace its Hermitian matrix by a Haar conjugate of \(A>0\), with the conjugate replacement at the conjugate embedding. The multiplier of \(Z_t\) has the law \(\det A/(u^*Au)^r\) for a uniform complex unit vector \(u\). Its expectation is one. The ellipsoid \(z^*Az\le1\) has real volume equal to the complex unit ball volume divided by \(\det A\). Radial integration expresses the same ratio as the spherical mean of \((u^*Au)^{-r}\).

At a finite place with residue cardinality \(q\), write \(\mathcal O\) for the local integers. In a basis of the current lattice, prescribe any full fractional lattice \(D\) in the local vector space and rotate it by uniform \(\mathrm{GL}_r(\mathcal O)\). Write \(q^{-a}\) for its Haar volume relative to \(\mathcal O^r\). For a uniform primitive \(u\in\mathcal O^r\), let \(b(u)\) be the least integer such that \(\varpi^{b(u)}u\in D\). It can be negative for overgroups. The change of ambient squared scale is \(q^{2a/(nr)}\), and that of the saturated line is \(q^{2b(u)/n}\). Decomposing the volume of \(D\) into its uniformizer annuli gives
\[
       q^{-a}=(1-q^{-r})\mathbb E_u\sum_{k\ge b(u)}q^{-rk}
             =\mathbb E_u\,q^{-rb(u)} .
\]
The multiplier \(q^{a-rb(u)}\) therefore has conditional mean one for every finite Smith type. Nonprincipal global modules have the same local proof. Applying the two identities conditionally proves the martingale. Stopping at the first upcrossing of one or at a finite horizon gives the probability bound. Increasing the horizon gives it for walks of unbounded length.

## Matching recovery probability in rank two

At the prime \(1-\zeta\), choose uniformly among the three index-two marked sublattices containing \((1-\zeta)L_t\) at each step. The saturated line retains its local lattice with probability \(1/3\) and has local index two with probability \(2/3\). Thus \(\log_2(Z_t/Z_0)\) has independent \(+1,-1\) increments of probabilities \(1/3,2/3\). The probability of ever hitting a positive integer \(a\) is \(2^{-a}\). Under the changed path law with the probabilities interchanged, each first-hit path at \(a\) has likelihood \(2^a\) times its original likelihood, by multiplying the step probabilities. The changed walk hits \(a\) almost surely with mean time \(3a\) by the biased-walk hitting-time recurrence. Hence reaching \(a\) within \(6a\) original steps has probability between \(2^{-a-1}\) and \(2^{-a}\).

If \(Z_0\le1\), take \(a=\lfloor\log_2(1/Z_0)\rfloor+1\). At that hit the line scale is strictly below the ambient one, making \(U\) the unique first term in rank two by the determinant inequality for two lines. The walk uses no advance knowledge of \(U\). Given \(B\ge g_L(U)\), use \(6\max(1,\lfloor n\log_2^+(B/g_L)\rfloor+1)\) steps and inspect every proper first term, saturating it back in the original lattice. It recovers \(U\) with probability at least \(Z_0/4\) when \(Z_0\le1\). For \(Z_0>1\) the initial filtration already returns it. Each finite step has three HNF choices and increases the total log index by one bit. Refreshing the basis in the original coordinates keeps bit lengths polynomial. Filtration acquisition is zero-error expected quantum quasipolynomial at fixed rank. A returned line retains its original unary word search cost, and missing a target leaves the cap undecided. [Deterministic line recovery](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

## An input-dependent orientation and its relative entropy

Fix a finite horizon. Compare the law \(P\) of a directionally biased walk to the law \(P_0\) using the same policy for choosing spectrum, Smith type, place, and stopping rule from each history, with a fresh spherical orientation. For a prescribed set \(\mathcal U\) put \(p_0=\min(1,\sum_{U\in\mathcal U}Z_0(U))\). If the biased walk exposes one of these lines with probability \(p\), data processing for relative entropy gives
\[
                     D(P\Vert P_0)\ge p\log(1/p_0)-\log 2 .
\]
The chain rule expresses the left side as the sum of conditional divergences of the orientation laws, in expectation under \(P\). A singular directional choice can have infinite divergence. Divergence measures the statistical change required for this readout. A highly biased direction can still be inexpensive to generate. Correlations between places can also carry information.

At \(Q=n^2\) the known native examples have \(g_L(U)>9Q/8\) on every line. After a sufficiently small invariant perturbation isolates a single winning line, its probability of exposure is exponentially small, irrespective of walk length. The next family keeps every minimum tie in the native coefficient metric. [Native high minimum and line isolation](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md#what-the-first-levels-reveal-on-graphs-with-high-minimum)

## Large line determinants at polynomial written precision

For all sufficiently large dyadic \(n\), take \(Q=2^{n^2}\) and prescribe \(H\bmod4R\), for example \(1+2X\). Draw the other digits uniformly. For an absolute constant \(c_0>0\), with probability at least \(1-2^{-n}\) the native lattice \(L=\{(x,y):y=Hx\bmod QR\}\) satisfies
\[
    g_L=Q,\qquad
    g_L(U)>c_0\,\frac{\sqrt n}{\log(2n)}\,Q
    \quad\hbox{for every field line }U.
\]
Both tracks have the usual coefficient metric. The input has polynomial bit length. To prove the estimate we count small projective heights of rational lines in the base cube, then impose the exact random congruence on each saturated line. All classes and all subfield-defined points are included.

Write \(N_0(G)\) for the number of field lines in \(R^2\) of squared determinant scale at most \(G\). For some absolute \(C\), and \(G\ge G_*=\exp(Cn\log(2n))\), we claim
\[
       N_0(G)\le A_n G^n,\qquad
       A_n=\left(\frac{C\log(2n)}{\sqrt n}\right)^n .                 \tag{1}
\]
The exponent and discriminant factor are consistent with the projective height counting formula. We prove the bound with the indicated uniform height range. [Schanuel height counting and its extensions](https://arxiv.org/abs/1204.0927)

For each ideal class choose one integral ideal \(I\) of norm at most \(2^n n^{n/2}\) by the Minkowski bound, using \(|\Delta_K|=n^n\). Represent each line by a pair \((x,y)\) with \((x,y)=I\) in its class. The remaining ambiguity is exactly multiplication by a unit. Its saturated integral parameter ideal is \(I^{-1}\). Put \(r_i=\max(|\sigma_i x|,|\sigma_i y|)\) at the \(m\) complex places. The determinant bound gives
\[
      \left(\prod_{i=1}^m r_i\right)^{1/m}\le T=\sqrt G\,(NI)^{1/n},
\]
since \(g_{R^2}(U)=(NI)^{-2/n}\mathrm{GM}_i(|\sigma_i x|^2+|\sigma_i y|^2)\). Also \(g_{R^2}(U)\ge1\), using one nonzero integral projected ideal \(xI^{-1}\) or \(yI^{-1}\).

Write \(s_i=\log r_i-m^{-1}\sum_j\log r_j\). Logarithms of absolute values of units give a lattice in \(\sum s_i=0\). Use first-\((m-1)\)-coordinate volume on this space, and let \(R_{\rm abs}\) be its regulator. Representatives \(v\) for the true log-unit torus can be chosen with \(\max_i|v_i|=O(n\log(2n))\). Indeed the \(m-1\) independent circular units \((1-\zeta^a)/(1-\zeta)\), for \(1<a<n\) odd, have logarithms at every embedding of absolute value \(O(\log(2n))\) by the sine formula. Their parallelepiped covers the torus. A measurable section inside it suffices. [Circular units at prime-power conductor](https://www.dml.cz/bitstream/handle/10338.dmlcz/133268/MathSlov_55-2005-1_4.pdf#page=4)

Let \(\mathcal B=\{(d_1,\ldots,d_{m-1},-\sum_{i<m}d_i):0\le d_i<1\}\). It has first-coordinate volume one and each coordinate is at most one. Average over uniform \(v\) on the true torus. Each line contributes exactly \(w_K/R_{\rm abs}\) representatives on average with \(s\in v+\mathcal B\), where \(w_K=2n\) counts root units. This is the integral of the periodized box indicator. For each \(v\), all such representatives lie inside the product of disks of radii \(eT\exp(v_i)\) for each of \(x,y\). Their product volume is at most \(C^n G^n(NI)^2\), since \(\sum v_i=0\).

In the ordinary complex embedding coordinates the covolume of \(I^2\) (the product of two copies) is \(2^{-n}|\Delta_K|(NI)^2\). A Voronoi cell of \(I\) has radius \(O(n\,NI)\) there. Indeed \(NI\,R\subset I\), and the coefficient power basis is orthogonal for the real embedding inner product with squared lengths \(m\). Rounding coefficients in \(NI\,R\) gives the covering bound. Every disk radius used above exceeds this covering bound for \(G\ge G_*\) with the specified sufficiently large constant. Thicken the disks by one covering radius and divide their product volume by the covolume. This bounds the number of lattice pairs by \(C^n G^n/|\Delta_K|\), uniformly in the class and torus point.

Summing over ideal classes and undoing the unit multiplicity costs \(h_K R_{\rm abs}/w_K\). The analytic class number formula with \(R_{\rm abs}=2^{1-m}R_K\) bounds this factor by \(C^n\sqrt{|\Delta_K|}\operatorname{Res}_{s=1}\zeta_K(s)\). The residue is bounded by \((C\log(2n))^{n-1}\). Indeed \(\zeta_K\) is the product of the Riemann zeta function and the primitive Dirichlet \(L\)-functions of the nontrivial characters of \((\mathbb Z/2n)^\times\). For each such character a period sum is zero. Sum \(1/j\) to its conductor and use partial summation for the tail to obtain \(|L(1,\chi)|\le\log(2n)+O(1)\). This proves (1). The argument counts lines without requiring a class group or regulator computation.

## Incidence with the selected graph

Put \(\ell=n\log_2 Q\). At first choose a uniform free projective line \(C\) modulo \((1-\zeta)^\ell\), with preimage \(L_C\) in \(R^2\). For a base saturated field line \(U\), let \(j\) be the common prefix length with its reduction. Its scale in \(L_C\) is \(g_0(U)2^{2(\ell-j)/n}\), where \(g_0(U)\) is its base scale. The probability of a match to any specified depth \(j\) is at most \(2^{-j}\), including \(j=0\). To have scale at most \(cQ\) requires \(g_0(U)\le G_j=cQ^{-1}2^{2j/n}\). Sum the prefix probabilities and base counts as an upper bound on the expected number of eligible lines. The terms with \(G_j\ge G_*\) give at most
\[
        \sum_{j=0}^\ell 2^{-j} A_n c^n2^{2j-\ell}
          < 2A_n c^n .
\]
The other nonempty terms have \(G_j\ge1\), so \(j\ge (\ell-n\log_2 c)/2\). Their sum is bounded by \(2(c/Q)^{n/2}N_0(G_*)\). With the stated choice \(Q=2^{n^2}\ge G_*^2\) at sufficiently large \(n\), (1) makes this at most \(2A_n c^{n/2}\). For a fixed systematic prefix \(H\bmod4R\), conditioning on the corresponding projective line through \(2n\) digits costs \(3\cdot2^{2n-1}\). Conditional on this event the remaining systematic slopes are precisely the uniform \(H\) in the claimed distribution. For \(c=c_0\sqrt n/\log(2n)\ge1\), choosing the absolute \(c_0\) sufficiently small gives conditional expected count at most \(2^{-n}\). Markov's inequality proves the assertion.

On the resulting input every shortest line has \(Z_0(U)\le c^{-n}\). Distinct shortest words are distinct modulo \(3L\), since their difference has length at most twice the minimum length. There are at most \(3^{2n}\) of them. The probability that a single spherical walk ever exposes any minimum-bearing line is therefore at most
\[
                 \left(\frac{C'\log(2n)}{\sqrt n}\right)^n .
\]
This covers the original coefficient metric, all ties, all finite Smith types, and an adaptive mixing of finite and complex places under the stated conditional orientation law. A constant-success biased walk with this readout requires relative entropy \(\Omega(n\log n)\) from its spherical comparison on this family. A direct full-Gram selection rule or a different readout can use information outside this calculation.
