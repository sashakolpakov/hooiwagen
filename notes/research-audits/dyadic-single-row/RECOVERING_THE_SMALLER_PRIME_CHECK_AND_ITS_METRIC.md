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

## What the tie breaker implies for symmetry

The range of the orbit-averaged matrix of a nonzero \(w\) is the real span of its root orbit, whose rational points span precisely \(K w\). Thus all first words on the selected shell lie on one \(K\)-line. This also holds on both of its transported first shells. In particular any finite-order isometry commuting with the mark acts on the winning line by a root of unity in \(K\). Its order on that line divides \(2n\).

For the smaller prime, let \(a_1\) denote the native primitive root modulo \(q\). Any scalar \(\lambda\) stabilizing the multiset of nonzero signed row evaluations can be realized by a signed permutation commuting with the native mark: match lane copies in cosets of \(\langle a_1\rangle\), using a signed rotation in each matched pair, and leave zero lanes fixed. It preserves both the smaller primal check and its dual. Its action on the nonzero scalar quotient of the dual modulo the cube is multiplication by \(\lambda^{-1}\). On a dual first word, however, it must act by \(J^j\) on that line and therefore by \(a_1^{-j}\) on this same nonzero residue. This proves that the scalar stabilizer of the smaller row is exactly \(\langle a_1\rangle\). The conclusion does not require a distribution on the compiler's outputs.

Zero and repeated lane cosets of the smaller row yield an exact reduction of its optimization rank. A zero lane of an eligible dual word is integral, hence zero. If two row coefficients differ by \(a_1^j\), their dual word entries agree modulo \(R\) after the corresponding signed rotation \(J^{-j}\): the generator of the dual quotient has coefficient vector proportional to \((1,a_1,\ldots,a_1^{n-1})\) in a lane. Both entries have norm below \(1/2\), so their centered lifts agree exactly. Keep one representative per distinct nonzero coset with the metric weighted by its multiplicity. This smaller dual check expands integrally into the former dual by signed duplication, and its image contains every former minimizer. Thus the optima coincide, with all ties recovered by expansion. This reduces the module rank whenever there is a zero lane or a repetition. The distinct-lane case can persist at the original rank.

When the smaller lane cosets are all nonzero and distinct, the signed-residue classification now gives its full ordinary group: it is cyclic or dihedral. The same real orthogonal maps act on the primal and its dual. An isometry exchanging the two isotropic lines of the odd-prime discriminant has off-diagonal action with reciprocal entries, so its square acts trivially there. The signed cube stabilizer acts faithfully on one line. Thus such a swap has square \(+I\). On the final physical check a signed packing into a larger dyadic field is also incompatible with the single winning line: the new shift would commute with \(J\) but its half-turn is \(-I\) at an exponent divisible by \(2n\). Odd stabilizer factors on the physical check already give a short enumerable orbit sum when the lane cosets are nonzero and distinct. These statements constrain symmetry-based recursion; they do not decide the optimal smaller label. [Signed-residue classification and packing test](SIGNED_RESIDUE_SYMMETRIES_OF_A_SINGLE_SPLIT_CHECK.md)

## Two individual lane grades determine a field ratio

Write \(a_1\) for the evaluation root of the smaller primal row \(c\), and \(x=(x_i)\) for a physical word in its unweighted dual. Assume \(0<\|x\|^2<1/2\). Its scalar residue modulo the cube is nonzero. Discard zero row lanes, whose entries have to be zero. In each remaining lane set \(k_i=q\|x_i\|_0^2\). These are positive integers. For any two such lanes, their two integers \(k_i,k_j\) and the public row determine the exact field ratio \(x_i/x_j\) in polynomial bit time. The scalar residue itself is unnecessary for this calculation. On a squared cap \(B\), the range is \(q^{1-2/n}\le k_i\le qB\). The lower bound follows from \(x_i\in D^{-1}\setminus\{0\}\) by AM–GM and \(N(D)=q\). The interval can have superquasipolynomial numerical length.

To see this, put \(h_{ij}=x_i\overline{x_j}\). Then \(qh_{ij}\in R\) and its reduction modulo \(q\) is supported only at \(a_1^{-1},a_1\). Indeed \(x_i\) has possible denominator only at the simple prime above \(a_1^{-1}\), and conjugation exchanges these two primes. The coefficient at position zero of \(qh_{jj}\) is \(k_j\). Its evaluations at the two places agree by conjugation, so each equals \(n k_j/2\bmod q\) by finite Fourier inversion. The evaluations of \(qx_i\) at \(a_1^{-1}\) are proportional to \(c_i\), with one common nonzero multiplier. This follows directly from the dual generator with lane entries \(c_i a_1^l/q\) in the coefficient basis. At that place, \(qh_{ij}\) therefore evaluates to \((c_i/c_j)n k_j/2\). At \(a_1\) it evaluates to \((c_j/c_i)n k_i/2\) by conjugating \(qh_{ji}\).

Consequently coefficient \(l\) of \(qh_{ij}\) is the centered representative modulo \(q\) of
\[
       \tfrac12\left((c_i/c_j)k_j a_1^l+
                     (c_j/c_i)k_i a_1^{-l}\right).
\]
Each unscaled coefficient is an inner product of one lane with a signed rotation of the other. Its absolute value is at most \(\|x_i\|_0\|x_j\|_0<1/2\), including on the diagonal. This makes the reconstruction exact over the integers. Applying the same formula to \(h_{jj}\) gives \(x_i/x_j=h_{ij}/h_{jj}\).

In particular, a bank of pairs of integer grades for just two lanes translates to a bank of submodules of rank at most \(r-1\). Reconstruct the fields in the formula, skip a zero denominator, and intersect the written smaller lattice with the rational linear equation \(h_{jj}x_i=h_{ij}x_j\) by integer normal form. Use the exact physical metric (4) on each nonzero section. If any pair belongs to a physical minimum, the least first word returned over the sections is a physical minimum. One can keep a cheaper word on a section even if its grades differ from the trial pair. Every trial produces an explicit section in polynomial bit time, while minimizing on a general section still requires a lower-rank solver. The cost of acquiring a minimum-bearing pair is separate. With all \(r\) grades the recovered matrix determines the entire field line. On this line write \(x=z t\) with \(z_j=1\) and \(z_i=h_{ij}/h_{jj}\). Its scalar ideal is \(A=\{t:zt\in L^\#\}\). Test total positivity of \(h_{jj}\). In the certified case \(A\bar A=h_{jj}R\) with \(h_{jj}\) totally positive, the prescribed-norm generator algorithm decides \(t\bar t=h_{jj}\) in deterministic polynomial time. Any solution generates \(A\), by taking norms of the ideal inclusions. Its other solutions differ by roots of unity. The equality is an input test and can fail. The full physical word and cost are checked on each returned phase. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373) · [The two scalar discriminant coordinates](TWO_DISCRIMINANT_COORDINATES_ON_THE_SMALLER_PRIME_DUAL.md)


## One ratio modulo the smaller prime suffices for a rank reduction

Keep two nonzero row entries. Put \(Q=\bar D\), and suppose a single value \(\rho=k_i/k_j\bmod q\) is given. The hypotheses on a short word ensure that \(0<k_i,k_j<q\). In particular \(\rho\) is a unit. In the two-place calculation above, evaluation at \(D\) gives \(n k_i/2=(qx_i)(D)\,x_i(Q)\) in \(\mathbb F_q\). The common factor in the leading residues therefore cancels. The two coordinates satisfy
\[
                         x_i(Q)/x_j(Q)=\rho\,c_j/c_i .
\]
Thus the two individual integer grades need never be reconstructed for this rank reduction.

Take integer lifts \(b_-=c_i/c_j\bmod q\) and \(b_+=\rho c_j/c_i\bmod q\). Build the pair lattice by ideal intersection and integer normal form,
\[
  \Lambda_\rho=\{(u,v)\in(D^{-1})^2:
                u-b_-v\in R,\quad u-b_+v\in QD^{-1}\}.
\]
The first condition is the original leading residue at \(D\), the second is the reading at \(Q\). For any two rows of this lattice their two-by-two determinant lies in \(QD^{-1}\). At \(D\), subtracting \(b_-\) times the second coordinate makes the first integral, and the determinant has valuation at least \(-1\). At \(Q\), subtracting \(b_+\) times the second coordinate gives valuation at least one. Everywhere else it is integral. The fractional ideal \(QD^{-1}\) has absolute norm one. A nonzero determinant therefore has absolute field norm at least one. On the other hand, Hadamard at each complex embedding and AM–GM bound its absolute norm to the power \(1/n\) by the product of the two ordinary coefficient lengths. Any two pairs of length below one on this trial consequently lie on the same \(K\)-line.

This line can be found before any lower-rank SVP call. In ordinary dimension \(2n\), use \(3/4\)-LLL on \(\Lambda_\rho\) and retain the prefix through the last squared Gram–Schmidt length at most \(B\). Every pair through this squared cap lies in the prefix span, by projecting along its last nonzero integer coefficient. If there is no such index then only zero is eligible. Size reduction and the Lovász inequalities give squared length at most \(2^{2n}B\) for every retained basis vector. Require \(2^{2n}B<1\), or check directly that every retained vector has squared length below one. On the compiled inputs, the first-prime precision of the two-coordinate decoder already enforces the uniform bound because \(N=rn\ge2n\). A nonempty prefix then gives one field line. A nonzero vector on that prefix cannot have a zero lane, since the native condition would make its remaining lane integral. One such basis vector supplies its exact lane ratio; HNF imposes that relation on the original smaller dual, as in the two-grade construction. For an individual row where the measured gate fails this last guarantee need not apply. [First-prime precision](TWO_DISCRIMINANT_COORDINATES_ON_THE_SMALLER_PRIME_DUAL.md#coordinates-and-the-gate-for-decoding)

All these computations, including empty or false trials, take deterministic polynomial bit time per \(\rho\). A nonzero univariate polynomial over \(\mathbb F_q\) constraining a winning ratio gives at most its degree in trials by finite-field root finding in expected polynomial time in the numerical degree and \(\log q\). This prices a reduction to smaller module rank once one ratio or a short covering list is acquired. The written row alone places no opposite congruence on unrestricted lattice words: after fixing a nonzero leading residue at \(D\), independent integral shifts in the two lanes realize arbitrary values at \(Q\). A coverage guarantee must use further input information or shortness. The Gaussian family provides an example in which the row determines the field ratio by a two-dimensional calculation even though common lists of scalar addresses need exponentially many entries. [Gaussian orientations](GAUSSIAN_ORIENTATIONS_OF_THE_TWO_DISCRIMINANT_LABELS.md)


## Finding every ratio in a rotated proper subfield

The second local place can be any prime \(S\ne D\) over \(q\). Keep the native congruence at \(D\) in the pair lattice and substitute \(SD^{-1}\) for \(QD^{-1}\) in the second condition. Its two-by-two minors now lie in \(SD^{-1}\), also of absolute norm one. The same LLL prefix computes one field line per supplied direction at \(S\). Every nonzero lane \(u\) of an eligible word is a unit at every such \(S\). Otherwise \(u\in SD^{-1}\) would give \(|N_Ku|\ge1\), contradicting \(q_0(u)<1\).

This gives a menu constructed from the row. For every nonidentity involution \(\gamma\) of \(K/\mathbb Q\) and every signed root \(\theta\in\mu_{2n}\) with \(\theta\,\gamma(\theta)=1\), put \(S=\gamma D\) and try \(b_+=\theta(D)c_i/c_j\bmod q\) there. Here the notation identifies the split residue fields with \(\mathbb F_q\). The group of odd residues modulo \(2n\) has at most three involutions of order two, so this takes at most \(6n\) polynomial-bit trials per lane pair. If \(z=x_i/x_j\) obeys \(\gamma z=\theta z\), then \(z(S)=\theta(D)z(D)\) supplies exactly this trial. In particular, any root multiple of a ratio in any proper subfield is covered. The subgroup fixing that field is a nontrivial 2-group and contains an involution, and a root multiplier contributes a root-valued phase. This uses no height bound on the ratio and no basis of the subfield.

There is also an exact converse on pairs with squared length below one. For a pair \((u,v)\) satisfying a trial's two local conditions, the element
\[
                        E=(\gamma u)v-\theta u(\gamma v)
\]
is integral. The congruences give cancellation of its only possible pole at \(D\): the residues of \((\gamma u,\gamma v)\) there come from \((u,v)\) at \(S\). Applying \(\gamma\) and using \(\theta\gamma(\theta)=1\) gives cancellation at \(S\) too. At every embedding the magnitude is bounded by the product of the local pair lengths at the two permuted embeddings. AM–GM gives \(|N_KE|^{1/n}\le q_0(u)+q_0(v)<1\). Hence \(E=0\). For conjugation, this covers exactly ratios whose principal fractional ideal is invariant under conjugation, since \(\bar z/z\) is then a unit with all conjugates on the unit circle. Other involutions can cover different field lines.

Intersecting the recovered lines with the full lattice gives a reduction to actual lower-rank optimization on every input for which a winning pair satisfies the stated condition. The number of sections and their construction cost are bounded on every input. Ratios generating the full field can fall outside all the trials. For example, set \(J=D^{-1}\), \(g=m(2+\zeta_{2n})\), \(m\) a positive integer prime to \(q\), and \(c=(g(D)^{-1},1)\), with \(g(D)\ne0\). If \((1+9m^2)^2\mu(J)<1\), the shortest pairs all satisfy \(x_2=gx_1\). Indeed any shortest \(y\in J\) gives a feasible pair \((y,gy)\) of grade at most \((1+9m^2)\mu(J)\), and the integral difference \(x_2-gx_1\) then has squared norm below one by Cauchy–Schwarz at the embeddings. No nonidentity \(\gamma\) sends \(g\) to a signed root multiple of itself. Its coefficient \(2m\) fixes both the position and sign of that root, and the second coefficient then forces \(\gamma\zeta=\zeta\). This case can occur with \(q\) arbitrarily tall. In contrast, the Gaussian-oriented family is covered by the proper-subfield trials at every \(n\ge4\). [Gaussian family and exact unary reduction](GAUSSIAN_ORIENTATIONS_OF_THE_TWO_DISCRIMINANT_LABELS.md)


## Exact rank-three check

A degree-four fixture starts with the 659-bit prime \(p=(K^4+1)/q\), the root \(a=-K\bmod p\) and the row \((T^2+1,-T,1)\bmod p\). In constructing the fixture \(q=1714266900041\), \(T=22+2q\cdot100109\), and \(K=T^3+T\). The reconstruction routine receives only \((p,a,c)\). It recovers \(q\) at dyadic stage 21, the smaller root \(1214767763000\), and the smaller row \((q-22,484,1)\). The free columns are \((1,T,-1)\) and \((0,1,T)\), and the rounded shear is \((-T,T^2)\).

Independent exact rational enumerations in ordinary dimension twelve give the smaller squared minimum \(17731173239/q\) and the physical squared minimum \(1218490507845137547098410317687681\). The reconstructed map matches all eight shortest words. Their smaller labels are nonzero, distinct, and uniquely liftable by centering. On each of the eight words, reconstructing the nine Hermitian matrix entries from the three individual lane grades agrees coefficientwise with direct multiplication. This exercises the blind inverse and grade comparison on a constructed matrix. The example uses PARI principal-ideal generation and verifies its norm adjustment in this quartic field. General deterministic cofactor decoding and expected-time prime generation use the cited proofs. [Executable exact fixture](../../../code/research-audits/dyadic-single-row/check_smaller_prime_metric_recovery.py)

On the same fixture the three integer lane grades are \(6726015434,3906878410,7098279395\). The first two give the single ratio \(377283237709\bmod q\). The script lifts \(a_1\) to a root modulo \(q^2\) when evaluating a fractional lane \(z/q\) at \(Q\), by dividing \(z\) at that lifted root by \(q\). With squared cap \(1/8\), the successful two-lane prefixes for all three pairs have ordinary rank four, and each recovers the correct field line for all eight words. Increasing the first ratio by one gives an empty prefix.
