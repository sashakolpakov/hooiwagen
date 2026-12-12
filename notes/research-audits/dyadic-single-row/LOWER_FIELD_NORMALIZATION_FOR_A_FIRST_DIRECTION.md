# Acquiring a first direction with an unknown lower ideal and metric


Fix a dyadic cyclotomic field \(F\) of degree \(d\), allowing \(F=\mathbb Q\). Let \(K=\mathbb Q(\zeta_{2n})\supset F\) have dyadic degree \(n\), \(R=O_K\), \(e=n/d\), \(\pi=1-\zeta_{2n}\). Write \(q_0(x)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(x\bar x)\). On \(F\) this is its own normalized coefficient metric. Input is an integral positive Gram and its integral root isometry of ring rank one, of total written length \(\beta\). An orbit chart gives a fractional ideal \(I\) and \(q(x)=\operatorname{av}(\alpha x\bar x)\) with \(\alpha\) totally positive, using rational linear algebra. Here \(\operatorname{av}\) is the mean over the \(n\) embeddings.

Suppose there exist \(b\in K^\times\), a fractional \(F\)-ideal \(A\), an integer \(t\), a positive lower archimedean weight \(\kappa\in(F^+\otimes\mathbb R)_{>0}\), and nonnegative scalar weights \(w_a\) such that
\[
 I=b\pi^t A R,\qquad
 \alpha b\bar b=\kappa\sum_{0<q_0(a)\le s,\ a\in R}w_a a\bar a.       \tag{1}
\]
The upper profile in (1) is the actual physical one. None of these witnesses or the minimum is supplied. For integer \(s\ge1\), an original-input algorithm returns the **entire signed first shell** on these inputs in zero-error expected quantum time
\[
       (2n+1)^{O_F(s^4)}(1+s)^{O_F(s^2)}
                n^{O(\log n)}\operatorname{poly}(\beta,\log(2+s)).
\]
For fixed \(F\) and \(s^4=O(\log n)\) this is strict \(n^{O_F(\log n)}\operatorname{poly}(\beta)\). With no promise, an accepted chart still proves a global optimum. A completed unsuccessful search reports that this sufficient class was not recognized. The result computes the nonzero starting direction itself. It does not infer a direction by separately drawing high-shell endpoints. The sparse-row profile dictionary and quantum affine decoder are from [Hidden diagonal dominance](../../HIDDEN_DIAGONAL_DOMINANCE.md); that note prices an exterior chart search by an ordinary index cap. Here the comparison ideal may have arbitrary lower-field index and the metric may have an arbitrary common lower-field distortion.

## Fixed field data

Prepare one integral representative \(C\) of each ideal class of \(F\), its true coefficient basis, a \(q_0\)-shortest \(u_C\ne0\), and units whose squared absolute logarithms span the hyperplane of mean zero over the complex pairs (or real places). These fixed data are effective by ordinary class-group and unit computation, or exhaustive Minkowski class bounds and certified independent units. A full independent unit *sublattice* suffices once its log span is certified. The work may depend arbitrarily on the fixed field. A variable field would require the costs and sizes of all these data and constants. The units' logarithmic parallelepiped gives a certified constant \(K_0\ge1\): multiplying any positive embedding tuple by some \(\epsilon\bar\epsilon\), \(\epsilon\in O_F^\times\), makes its largest entry at most \(K_0\) times its smallest. For example use the bound from the sum of the sup norms of the log basis, then exponentiate and round up. This uses Dirichlet's unit theorem. Finding the unit for the unknown tuple is unnecessary.

Fix a finite dictionary \(k_j\in F^+\) of totally positive elements whose cone contains every positive tuple with largest/smallest ratio at most \(K_0\). This can be made effectively with rational coordinates in a power basis of \(F^+\). In the real embedding coordinates of dimension \(d_+\), approximate the columns of \(I+\delta{\bf1}{\bf1}^{T}\), where \(\delta=(10d_+ K_0)^{-1}\). For tuples normalized to have minimum 1 and maximum at most \(K_0\), the inverse of the displayed matrix sends the entire box to vectors with every entry at least \(9/10\). Take sufficiently close strictly positive approximants; verify the inverse on all box vertices, using exact real algebraic comparisons. The image of the rational power-basis coordinates is dense, so this search terminates. Let \(K_1\) be an integer upper bound on the maximum aspect of the \(k_j\). For \(d_+=1\) just use 1.

## Acquiring and certifying a chart

Write \(\pi_F=1-\zeta_{2d}\) in the lower field (\(\pi_F=2\) over \(\mathbb Q\)). Total dyadic ramification gives \(\pi^e R=\pi_F R\). Absorb the integral quotient of \(t/e\) in \(A\). Try all \(0\le t<e\) and all class representatives \(C\), forming
\[
                  E=I(\pi^t C R)^{-1}.
\]
For the correct trial \(A=\xi C\) and \(E=(b\xi)R\). Replacing \(\xi\) by a lower unit multiple keeps the ideal equality. By the fixed balancing bound there is a generator \(b'=b\xi\epsilon\) for which \(h=\alpha b'\bar b'=k H\), with \(H=\sum w_a a\bar a\) and \(k=\kappa\,\xi\bar\xi\,\epsilon\bar\epsilon\) of aspect at most \(K_0\).

Let \(\mathrm{GM}\) denote the geometric mean of all embedding values of a positive profile. Superadditivity and homogeneity of the geometric mean give \(\sum w_a\le\mathrm{GM}(H)\), since every nonzero integral row has \(\mathrm{GM}(a\bar a)=|N_K a|^{2/n}\ge1\). Integral coordinates give \(\|a\|_1\le q_0(a)\le s\). The lower tuple \(k\), potentially a real rather than rational algebra element, has coefficient \(\ell^1\) norm at most \(d\max_\sigma |k_\sigma|\), by the inverse power-basis Fourier transform. Its upper embedding uses only the lower power slots. Negacyclic multiplication is submultiplicative in coefficient \(\ell^1\), so
\[
                       \|h\|_1\le d K_0s^2\,\mathrm{GM}(h).             \tag{2}
\]
Further, \(h\) belongs to the rational polyhedral cone generated by all \(k_j a\bar a\) in the stated sparse-row range. This is what will be *tested*.

For each trial clear the Gram denominators on \(E\) by a common positive integer, updating \(\alpha\) temporarily. This multiplies both sides of (2) by the same scalar. The Hermitian pairing ideal \(P=\alpha E\bar E\) is then integral. Put \(g=N(P)^{1/n}\). On a valid chart \((h)=P\) and \(g=\mathrm{GM}(h)\). In the coefficient metric the least normalized determinant of \(P\) is \(g\) by root invariance of its canonical first term and rational irreducibility. Choose an integer power of two \(U\in[g,2g]\) by integer comparisons. Put \(H_0=\lceil dK_0\rceil s^2\), \(A_0=U H_0\) and \(N_0=64H_0^2\). Enumerate targets \(A_0 N_0^{-1}\sum_{i=1}^{N_0}v_i\) with \(v_i\in\{0,\pm\zeta^j:0\le j<n\}\). Selecting independent signed atoms of expectation \(h/A_0\) gives expected squared approximation error at most \(A_0^2/N_0\le g^2/16\), hence some target is within \(g/4\).

On \(P\) use the released marked affine list decoder at \(\gamma=3\) on each target. Its guaranteed radius is at least \(g/3\); here the list has size at most one. This is the single quantum subroutine. At fixed ring rank and ratio it has zero-error expected \(n^{O(\log n)}\operatorname{poly}(\beta)\) cost including rational target bits, or gives a heralded failure to retry. [Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) and [the binary-length factor](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L56). Returned coefficient heights are polynomial in the written trial data: any returned point is nearest to its target because there is at most one in a ball containing it, and zero provides a comparison.

Test each returned \(h\) for total positivity, reality, \((h)=P\), and feasibility of the rational LP \(h=\sum_{a,j}w_{a,j}k_j a\bar a,\ w_{a,j}\ge0\). A basic solution has at most \(n\) positive weights and polynomial written size. The row list costs \((2n+1)^{O(s)}\) by signed unit increments. Apply the polynomial-time prescribed-generator algorithm to \(E\) and \(h/\alpha\) and verify \(E=b'R,\ \alpha b'\bar b'=h\) exactly. The input identity \(E\bar E=(h/\alpha)\) has already been tested. The field, ideal and chart bit sizes are polynomial in \(n,\beta,\log(2+s)\), since \(t<n\), \(C\) is fixed and there are only \(O_F(n)\) trials. [Lenstra–Silverberg prescribed-generator algorithm and the checks in coefficient charts](../../HIDDEN_DIAGONAL_DOMINANCE.md#rational-targets-and-exact-chart-recognition). Use the original Gram for final verification.

## Pricing a first direction

In any accepted chart put \(Z=\pi^t C R\). Then \(2CR\subseteq Z\subseteq CR\). The trial word \(2b'u_C\) is a verified nonzero physical incumbent. Let \(\nu=q_0(u_C)\). For any true first \(b'z\), its sum of all positive LP terms cannot exceed the sum for this incumbent. Therefore one positive pair \((a,j)\) satisfies
\[
 \operatorname{av}(k_j\,az\,\overline{az})
       \le 4\operatorname{av}(k_j\,a u_C\,\overline{a u_C}),
 \qquad 0<q_0(az)\le 4K_1s^2\nu .
\]
The second inequality uses \(\max_\sigma|\sigma a|\le s\). Since \(az\in CR\), its \(e\) independent packet coordinates in the orthogonal sum \(\bigoplus_{l<e}\zeta^l C\) each have zero grade or grade at least \(\nu\). At most \(B=\lfloor4K_1s^2\rfloor\) are occupied. List every word of \(C\) through \(B\nu\) in the fixed lower dimension; disjoint half-minimum balls bound the list by \((1+2\sqrt B)^d\). A fixed coefficient basis of \(C\) also gives a finite box of side \(O_F(1+\sqrt B)\) for exact enumeration. Enumerate the at most \(B\) occupied locations and their entries, optionally filtering their total cost. For each positive LP row divide the resulting nonzero \(y\) by \(a\) in \(K\), require \(y/a\in Z\) by HNF, and evaluate \(b'y/a\) in the original lattice. Keep every word of least original grade, including ties. The certified bound covers every first, even when different firsts require different rows. Hence the first accepted chart suffices to solve the original problem, regardless of whether the hypothesized witnesses were those reconstructed. The signed sparse-row and packet lists, trials, decoder repetitions, feasibility checks and false row divisions are all included in the displayed cost.

For example take \(n=32e\), a fixed lower degree-32 nonprincipal ideal \(C\), \(t=\lfloor e/3\rfloor\), any lower fractional \(A\) in its class, and any lower totally positive factor. An allowed upper profile is \(1+M(1+\zeta+\zeta^2)(1+\bar\zeta+\bar\zeta^2)\) with arbitrary positive integer \(M\). Clear denominators for an integral presentation. The source can be presented in any integral basis. Its ramified index in the natural comparison chart includes \(2^{\lfloor e/3\rfloor}\), and neither the lower distortion nor \(M\) is required as advice. This example illustrates the hypotheses; it does not assert that the same lattice has no other easy chart. [An explicit nonprincipal degree-32 ideal](CHARACTERISTIC_CERTIFICATES_AND_ODD_MINIMA_ON_CANONICAL_IDEALS.md)

There is an intrinsic limit. If \(g_I=(\det G_I)^{1/n}\) is the original squared determinant scale, the same incumbent and superadditivity give \(\mu(I)/g_I\le4K_1 s^2\gamma_d\), with \(\gamma_d\) the ordinary Hermite constant. Indeed \(g_I=\mathrm{GM}(h)\,(NC)^{2/d}2^{2t/n}\) in the chart and \(\nu\le\gamma_d(NC)^{2/d}\). Thus this initializer does not cover canonical classes of linear minimum in the stated strict budget. Its claim is an actual original-input first direction on the recognized family.

## A growing normalized minimum within the strict budget

One can combine a nonprincipal lower ideal, an exponentially large ramified index and a growing normalized minimum on the same inputs. Take \(n=32e\), the preceding fixed \(C\), \(k=\lfloor\frac14\log_2\log_2 n\rfloor\), and \(t=2^k\lfloor e/(3\cdot2^k)\rfloor\) for sufficiently large \(n\). In \(I=\pi^t C R\) use the profile
\[
                   h_*=\prod_{j=0}^{k-1}(3+\zeta^{2^j}+\bar\zeta^{2^j}).
\]
Each factor is \(1+|1+\zeta^{2^j}|^2\); expansion is a sum of squared rows whose coefficients are zeros and ones on distinct binary-sum positions. Thus \(s=2^k\) suffices and \(s^4\le\log_2 n\). The index in \(CR\) is \(2^t\). Since \(2^k\) divides \(t\), this ideal extends from degree \(n/2^k\); all top \(k\) successive quadratic packet splits are integrally orthogonal for the unweighted parent metric.

At one such split let \(x=u+Xv\) and \(Y=X^2\), and let \(Q\) denote the lower profile norm. The upper grade after multiplication by \(3+X+\bar X\) is
\[
             Q(u)+Q(v)+Q(u+v)+Q(u+Yv).
\]
For a nonzero pair at most one of these four words vanishes, and an axis attains three times the lower minimum. This factor's geometric mean in upper degree \(N\) is \(c(1+c^{-N})^{2/N}\), where \(c=(3+\sqrt5)/2\); factor \(3+X+\bar X=c(1+X/c)(1+\bar X/c)\). The product of the finite-degree corrections over the active dyadic levels is bounded above by an absolute constant. The bottom normalized minimum is bounded above and below by positive constants depending on \(C\): sandwich its ideal between \(2CR_{\rm bottom}\) and \(CR_{\rm bottom}\) and use their orthogonal \(C\)-packets. Hence the exhibited source has
\[
             \mu/g_I=\Theta_C((3/c)^k)
                =\Theta_C((\log n)^{\,\log_2(6/(3+\sqrt5))/4}).
\]
The per-level sharp ratio is the one already proved in [All-depth small-index tower lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md#sharp-determinant-bound-from-the-parent-mark). Its use here demonstrates simultaneous growth and large index in the new chart test. One may also add arbitrary binary-written nonnegative binomial-square weights of total at most \(1/4\). Their sum as a profile is at most one everywhere, and \(h_*\ge1\), so the normalized ratio changes by at most a factor two while the same sparse-row certificate remains valid. No uniqueness or inapplicability of alternative algorithms is required for these examples.

The same enumeration, retaining all distinct original words through the certified incumbent rather than only the shortest ties, gives the actual full cap on each accepted input. The row bound above uses only comparison to that incumbent. Exact filtering of this list prices every prescribed grade-and-reading bucket through the incumbent, including the forward bit used in the [tangent-shell reduction](SHORTEST_WORDS_FROM_A_MOD_FOUR_TANGENT_SHELL_COUNT.md).
