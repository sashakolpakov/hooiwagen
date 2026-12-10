# Recovering the smaller prime check and its metric

Fix \(r\ge2\), dyadic \(n\ge4\), \(N=rn\), and \(R=\mathbb Z[\zeta_{2n}]\). In the two-stage reduction from an arbitrary marked input, one can arrange that the bare final prime check \((n,p,a,c)\) determines a polynomial-size list containing the **actual smaller prime dual check and a coordinate map onto it**. The recovered map specifies the final, exact Euclidean objective, including its correction to the smaller unweighted metric. Recovering the list and testing its maps takes deterministic polynomial bit time at fixed \(r\). The reduction that produces such outputs uses the existing expected-polynomial-time narrow sampler. [Two-stage reduction](A_RECOVERABLE_PRIME_COFACTOR_AT_EVERY_FIXED_RANK.md) · [Hessenberg matrix and suffix minors](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md)

The smaller prime \(q\) can be taken sufficiently tall that every final minimizer has a **nonzero** residue in the smaller prime dual. Each such residue has just one possible lift at the required radius. This places the outstanding search on that smaller prime; the numerical \(q\) can exceed every quasipolynomial in \(n\).

## An integral tie breaker for one-word reductions

This optional preprocessing ensures that one minimum of the true smaller check maps to one minimum of the final physical check, even when there are ties. Start in the original integral marked basis, with mark \(J\) and positive integral-grade form \(Q\). Obtain any attained upper bound \(B\) on its nonzero minimum. For the coordinate readings \(l(w)=w_i\) and the pair sums \(l(w)=w_i+w_j\), use
\[
                       E_l(w)=\sum_{t=0}^{2n-1}l(J^t w)^2 .
\]
These are nonnegative integral invariant forms. On \(Q(w)\le B\), each rotated coordinate has magnitude at most \(\sqrt{B\max_i(G^{-1})_{ii}}\), where \(G\) represents \(Q\). Choose an integer \(M>1\) strictly larger than every resulting bound on \(E_l\). Number the readings \(j=0,\ldots,m-1\) and replace \(Q\) by \(M^m Q+\sum_jM^j E_{l_j}\). The new form has polynomial written bit length because \(m=O(N^2)\). Its minima are original minima and have identical vectors of digits. Nonnegative additions exclude higher original grades even outside the original cap.

Equality of the coordinate and pair-sum digits gives equality of every entry of \(\sum_t J^t w (J^t w)^{\mathsf T}\). Every \(J\)-invariant quadratic form takes the same value on such words, by pairing with this matrix and dividing by \(2n\). Therefore any subsequent mark-preserving linear change of coordinates and invariant metric which separates this first grade from higher grades sends the **whole tie-broken first shell** to the whole new first shell. The original problem asks for one word and the tie breaker can select a proper subset of its original ties. The digit construction is the earlier method of separating all invariant pairings. Here it ensures that a single smaller-dual winner transfers to the final physical minimum. [Separating all invariant pairings](UNMARKED_COMMENSURABLE_SPLITS_AND_EXACT_SVP.md#separating-all-invariant-pairings-on-a-finite-ball) · [Orbit covariance measurements](ORDINARY_COVARIANCES_AT_ONE_SMALL_PRIME.md)

## The chart and the available precision

Apply the dual-first construction, setting the first tolerance from an incumbent for the new integral form if tie breaking is used. Its first output is a prime \(Q_1\) above \(q\), with last row coefficient one. Write \(D=\bar Q_1\). In the original coefficient metric the dual of that check is
\[
   (k_1+t_1u,\ldots,k_{r-1}+t_{r-1}u,u),
           \qquad k\in R^{r-1},\quad u\in D^{-1},
\]
where the \(t_i\) are integer lifts of its first \(r-1\) row coefficients. In the second compiler put \(qu\in qD^{-1}\) first and use the \(k_i\) as the remaining free columns. Its Hermitian determinant in these coordinates is \(q^{-2}\) and the free block is the identity. Denote its final Hessenberg matrix by \(A\), its free columns by \(V_1,\ldots,V_{r-1}\) and \(V=[V_1\ \cdots\ V_{r-1}]\). Put \(Y=(pq)^{1/N}\), the scale for the unscaled dual coefficient metric. If the compiler clears a rational Gram denominator internally, the scale after undoing that clearing is still \(Y\).

Use a second squared distortion bound \(e<\min(1/(1000q),1/(100(B'+1)))\), where \(B'\) is the original tie-broken incumbent, and use the cofactor recovery spread from the two-stage construction. Increase the second norm cutoff until
\[
                 (2Y)^{r-1}<2^{-(n+1)/2}p^{1/n}.                  \tag{1}
\]
This only requires \(\log p>(r-1)\log q+O_r(n^2)\). The earlier \(q\) is known when the cutoff is chosen. The guarantees on \(A\) hold at each complex embedding. In particular
\[
 (1-e)Y^2I \preceq V^*V\preceq (1+e)Y^2I .                      \tag{2}
\]
The true determinant multiplier \(g_0=q\det A\) satisfies \((g_0)=P D\), \(P=(p,\zeta-a)\). From \(n,p,a\), the real-line algorithm lists \(D\) and a root-of-unity associate \(g\) of \(g_0\) among \(O(1+\log p)\) possibilities. To include the literal previous row, try all \(2n\) root multiples of each returned generator; one associate suffices for a chart up to a signed rotation of the last lane. [Cofactor recovery](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md)

## Reconstructing all the free columns

Let \(s_i=(-1)^{r-i}\det A_{[i+1,r]}\), with \(s_r=1\). The public data give their evaluations \(c_i\). Hadamard's bound and (2) give \(\|s_i\|_0\le(2Y)^{r-i}\), since each suffix is a minor of free columns and the bound holds at every embedding. Apply coefficient \(3/4\)-LLL and nearest-plane rounding to find a small representative in each coset \(c_i+P\). The shortest length in \(P\) is at least \(p^{1/n}\) by AM–GM. Every Gram–Schmidt length of its LLL basis is at least \(2^{-(n-1)/2}p^{1/n}\). By (1), subtracting the true \(s_i\) leaves a lattice point whose nearest-plane rounding is exact, so the true \(s_i\) is returned. No enumeration of possible field representatives is involved.

The first \(r-1\) rows of \(V\) form a lower triangular matrix with diagonal one. Since \(s^{\mathsf T}V=0\), the columns are an integral basis of \(\ker_R s^{\mathsf T}\). Recover them in decreasing order of \(j\). The column \(v_j=e_j-s_j e_r\) is in the kernel and agrees with the upper \(j\) entries of \(V_j\). Thus \(V_j=v_j+V_{>j}d_j\) for an integral column \(d_j\). If there are later columns, put
\[
          b=(V_{>j}^*V_{>j})^{-1}V_{>j}^*v_j .
\]
At every embedding, (2) bounds \(\|b+d_j\|\le e/(1-e)\): the right hand side bounds the product of the inverse Gram norm and the off-diagonal block coupling \(V_{>j}\) to \(V_j\). Each power-basis coefficient of a field element is bounded in magnitude by its house, by Fourier inversion. Hence coefficientwise rounding of \(-b\) gives \(d_j\) exactly. With no later columns \(V_j=v_j\). This argument reconstructs the triangular integral basis even if its entries have large coefficients.

## Recovering the smaller unweighted form

For each verified cofactor candidate use
\[
  u=s^{\mathsf T}w/g,\qquad w=Vk+e_rgu,\qquad
  u\in D^{-1},\quad k\in R^{r-1},\quad w\in H_P .
\]
These formulas are a bijection: \(s^{\mathsf T}w\in P=gD^{-1}\), and subtracting \(e_rgu\) leaves the exact integral kernel. On the true branch write \(\gamma=g/[(-1)^{r-1}g_0]\), a root of unity. The actual first column in the new \(u\) gauge is \(F=\gamma qA_{\cdot,1}\in D^r\). It satisfies \(s^{\mathsf T}F=g\), hence \(F-e_r g=Vz\) with \(z\in D^{r-1}\) by the integral unit triangular minor. The true free coordinates before this change were \(k-zu\), with original last coordinate \(\gamma u\). Thus the smaller coefficient metric is
\[
     q_{\mathrm{small}}(k,u)=q_0(k+\alpha u)+q_0(u),
                       \qquad \alpha=\gamma t-z\in R^{r-1}.       \tag{3}
\]
Its underlying lattice in the displayed physical coordinates is the usual dual check at \(\bar D\) with row \((\bar\alpha_1,\ldots,\bar\alpha_{r-1},1)\) evaluated there. The possible rotation of the last lane is an isometry.

Compute \(b=(V^*V)^{-1}V^* e_r g\). In coordinates \(v=k+\alpha u,u\), the physical map has columns \(V\) and \(e_r g-V\alpha\); its normalized Gram differs from the identity by at most \(e\) at each place. The off-diagonal block gives \(\|b-\alpha\|\le e/(1-e)\). Round \(b\) coefficientwise to recover the **integral** \(\alpha\), not just its projective row modulo the smaller prime. The exact final grade of any smaller physical word \((v,u)\) is now
\[
                           q_0\big(V(v-\alpha u)+e_r g u\big).    \tag{4}
\]
Check the HNF maps bijectively, all residue conditions, and the positive Gram sandwich about \(Y^2 q_{\mathrm{small}}\) with tolerance \(e_0=1/(100q)\). The known \(Y^2\) is real algebraic of degree at most \(N\), so a sandwich is testable by rational algebra and sign determination at that root. Reject any failure. These tests certify legitimate smaller charts on every accepted branch. Only the promise on the constructed input guarantees that the list contains its generating branch. At fixed \(r\), the ideal arithmetic, LLL, coefficient rounding and exact matrix tests have fixed polynomial bit cost in the written output, including failed trials.

## A nonzero smaller label for every minimum

The smaller dual has determinant scale \(q^{-2/N}\), contains every integral word, and has squared grades in \(q^{-1}\mathbb Z\), since \(qD^{-1}\bar D^{-1}\subset R\). The gap and \(e_0=1/(100q)\) separate its first grade from higher grades in the physical metric. Without tie isolation, one can evaluate (4) on its entire first shell to find the physical minimum. For a tie-broken source as above, the true smaller minimum set is the image of the selected original shell: the first inverse transpose is mark-preserving and its distortion was chosen from the tie-broken grade gap. The same is true of the physical minimum set after the second compilation. In particular a single exact smaller-dual minimizer on that branch gives a physical minimizer. If an oracle is used on the polynomially many accepted branches, compare all returned words by their exact physical grades.

The first compiler can make \(q\) large enough that \(\frac{1+e_0}{1-e_0}N q^{-2/N}<1/4\); it suffices to prescribe \(\log q>\tfrac N2\log(8N)\). Minkowski bounds the smaller squared minimum by \(Nq^{-2/N}\). Thus every smaller word eligible for a physical minimum has coefficient length less than \(1/2\), using the sandwich. Its residue \(\lambda=u\bmod R\) in \(D^{-1}/R\) is nonzero; for a zero residue all \(N\) coefficients in (3) are integers. There are \(q\) scalar residues. From a given residue choose any representative of \(u\), center its coefficients modulo integers, and likewise center \(\alpha_i u\) modulo \(R\) to obtain \(v_i\). Whenever the small word exists these are its unique physical coordinates. Verify membership and cost via (4). This evaluation uses only polynomially many operations on input-sized numbers for each named residue. Finding the best residue with quasipolynomial total cost remains open. The recovered prime is strictly smaller, but an arbitrary smaller dual check need not admit a further descent. In particular its unit incumbent gives \(\mu_{\mathrm{small}}/g_{\mathrm{small}}\le q^{2/N}\), so a high normalized minimum can itself require superquasipolynomial numerical \(q\).
