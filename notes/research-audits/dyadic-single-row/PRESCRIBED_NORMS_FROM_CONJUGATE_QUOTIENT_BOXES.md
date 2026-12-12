# Completing a prescribed Hermitian norm by successive conjugate quotients

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(R=O_K\), let \(I\) be any nonzero fractional ideal, and let \(h\in K^+\) be totally positive. Put
\[
          \mathfrak D=(h)/(I\bar I),\qquad t=(N_K\mathfrak D)^{1/n}.
\]
Reject a nonintegral \(\mathfrak D\). For every fixed rational \(c<4\cdot3^{16/27}\), the complete list of \(x\in I\) with \(x\bar x=h\) can be obtained when \(t\le c\) in bounded-error quantum \(2^{O_c(\log^2(2n))}\operatorname{poly}(\beta)\) time. The limiting constant is approximately \(7.67\). The algorithm requires no initial field root, odd prime allocation, or factorization of \(\mathfrak D\). It retains all ties, including solutions differing by roots of unity. For \(h=0\) the only solution is zero.

The earlier midpoint algorithm uses an arbitrary-center phase list and reaches each fixed \(c<2\cdot3^{8/27}\). Here the supplied ideal \(\mathfrak D\) bounds all powers of the unknown integral cofactor. Interpolation uses these valuation intervals and the bound decreases on restriction to a half-field line. [Midpoint completion](PRESCRIBED_NORM_FROM_MIDPOINT_PHASES.md) · [Four-place interpolation in a hidden tower](FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md) · [Laurent coefficient bounds](LAURENT_DECODING_OF_TWO_ARM_PROFILES.md)

## A quotient in any divisor box

Write \(d=[K:\mathbb Q]\) at the current node, initially \(d=n\). For \(d\ge8\) put \(\tau(\zeta_{2d})=-\zeta_{2d}\), \(\sigma(\zeta_{2d})=\zeta_{2d}^3\). For a true \(x\), the integral ideal \(T=(x)/I\) satisfies \(T\bar T=\mathfrak D\). Seek
\[
           a=x/\tau x,\qquad A=I/\tau I,\qquad
           (a)/A=T/\tau T,\qquad a\bar a=h_a=h/\tau h.              \tag{1}
\]
We have \(NA=\operatorname{GM}(h_a)=1\). Above 2 and 3 every prime is fixed by \(\tau\), so \(T/\tau T\) is a unit there. Remove this support from \(\mathfrak D\) to obtain \(D_0\). For example the removed divisor is \(\mathfrak D+(6)^B\), with integer \(B>\log_2(N\mathfrak D)\). Put \(M=(ND_0)^{1/(2d)}\le\sqrt t\).

For even \(k\) and \(0\le i\le k\), set \(s_i=\min(i,k-i)\). Away from 2 and 3 impose on the \(i\)-th univariate monomial coefficient the ideal
\[
                 J_i=A^{-i} D_0^{-(i+s_i)/2}
                             (\tau D_0)^{(i-s_i)/2}.                 \tag{2}
\]
All powers are integers. For each \(P\) of exponent \(e\) in \(D_0\), the contribution from (1) is \(+z\) at \(P\) and \(-z\) at \(\tau P\), with \(z=v_P(T)\in[0,e]\). Keep these two contributions even when the places coincide or another pair meets either place. At sign \(\varepsilon\) the contribution to the \(i\)-th term's evaluation order is \(i\varepsilon(z-e/2)-(e/2)s_i\). This is minimized at \(i=k/2\): its first slope is nonpositive and its second nonnegative. The two minima sum to \(-ke/2\). The mean coefficient order from these two contributions is \(-ek^2/[4(k+1)]\) since \(\sum_i s_i=k^2/4\). Coefficient orders add exactly on overlaps, and the sum of all evaluation lower bounds holds at every common site. Since \(NP=N(\tau P)\), the one-variable evaluation ideal has norm \((ND_0)^{-k/2}\), and the one-variable odd squared determinant factor is \(M^{-k^2/(k+1)}\).

## Interpolation and field readout

Take \(s\ge2\) fixed variables for \(a,\sigma a,\ldots,\sigma^{s-1}a\) and \(N=(k+1)^s\). The starting monomial coefficient ideal is \(\prod_{j<s}\sigma^jJ_{i_j}\). Use the normalized trace Gram with squared place weight \(N\prod_{j<s}(\sigma^j h_a)^{i_j}\). At a true tuple Cauchy–Schwarz gives evaluation norm at most one at each embedding. The preceding valuation calculation applies separately to all slots, including intersections between their supports.

At two try \(r=1,\pi/\tau\pi\) as residues of \(a\bmod 2\), with \(\pi=1-\zeta_{2d}\). To verify the list, remove the uniformizer power from \(x\); \(\tau\) acts trivially on local units modulo 2 and \((\pi/\tau\pi)^2\equiv1\bmod2\). Use shifted local tensor columns \(\prod_{j<s}2^{-i_j}(X_j-\sigma^j r)^{i_j}\). At every prime above 3, \(\tau\) fixes that prime, \(A,a\) are units, and Frobenius is \(\sigma\). Put \(h_j'=\min(\lfloor i_j/3\rfloor,k-i_{j+1})\) for \(j<s-1\) and \(h_{s-1}'=0\). Use the columns
\[
        \prod_{j<s}X_j^{i_j-3h_j'}
        \prod_{j<s-1}\big((X_j^3-X_{j+1})/3\big)^{h_j'} .
\]
They evaluate integrally and stay in the degree box. Every nonleading index is lexicographically smaller; clearing the powers of 3 in each column gives an integral triangular matrix with diagonal 1. Both local enlargements contain the starting monomial lattice at their prime. Assemble them by HNF/CRT while retaining (2) elsewhere. [Fixed Frobenius chain, indices and shifted residues](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md#a-fixed-chain-raises-the-phase-radius)

Write \(A_k=(k+1)^{-2}\sum_{i,j=0}^k\min(\lfloor i/3\rfloor,k-j)\). The 2-adic and 3-adic squared determinant factors are \(2^{-sk}\) and \(3^{-2(s-1)A_k}\). At a true tuple every nonzero evaluated subideal has squared scale at least \(M^{-2sk}\). Thus the ratio of the coefficient module's squared normalized determinant to that lower bound is
\[
       \mathcal R=(k+1)^s 3^{-2(s-1)A_k}(M/2)^{sk}M^{sk/(k+1)}.     \tag{3}
\]
If \(\mathcal R<1\), the first semistable canonical term evaluates to zero on all true tuples in this dyadic trial. A nonzero rank-one image of the term would have squared scale at least \(M^{-2sk}\) in the coefficient metric, while the quotient metric and semistability bound it above by the ambient squared scale. Take any nonzero polynomial in the term. One has \(A_k/k\to4/27\) by integrating \(\min(x/3,1-y)\) over the unit square. For \(\sqrt c<2\cdot3^{8(s-1)/(27s)}\) some fixed even \(k\) therefore makes (3) strict uniformly. First choose \(s\), then \(k\) for the given \(c\). Already \(s=2\) covers each fixed \(c<(2\cdot3^{4/27})^2\), approximately \(5.54\). Degrees below \(\max(8,2s)\) can use the terminal search below. [Canonical filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Choose a prime \(\ell>\max(k,c^4)\) congruent to 3 modulo \(2d\), of numerical size polynomial in \(d\) at fixed parameters, by the enlarged dyadic progression and Linnik bound of the earlier readout. At a degree-\(d/2\) prime \(\mathfrak l\) above \(\ell\), \(a,A\) are units because \(\tau\) fixes that prime. Normalize the polynomial by a coefficient of least \(\mathfrak l\)-valuation and reduce. Substitution \(X_j=X^{\ell^j}\) preserves distinct multi-indices. All admissible residues occur among at most \(k\sum_{j<s}\ell^j\) roots, including when \(\ell\mid N\mathfrak D\). Compute the linear factors over the residue field, whose binary size is \(O(d\log\ell)\). Combine each residue and the dyadic trial to obtain \(r'\in A\) by CRT. The rank-two module \(R+(2\mathfrak l A)^{-1}(X-r')\) with squared weights \(2,2h_a\) in the unshifted basis has squared scale \(1/\sqrt\ell\). Its evaluations lie in the inverse of the denominator of \((a)/A\), whose norm is at most \(ND_0\le c^d\) by (1). At \(\mathfrak l\) and at two use the matching residues, and elsewhere \(r'\in A\). A nonzero evaluation would have scale at least \(c^{-2}>1/\sqrt\ell\). A nonzero polynomial from its first canonical term gives at most one candidate \(a\); a nonzero constant rejects. Verify \(a\tau a=1,\ a\bar a=h_a\). All modular roots and trial fibers are charged. [Reading prime and linear lift](FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md#a-single-split-into-modular-residues)

## Exact contraction of the remaining norm

Solve \(x=a\,\tau x\) by rational linear algebra as a line \(zE\) over \(E=K^\tau\); reject a zero solution space. Its actual lower ideal and value are
\[
               I_E=(I/(z))\cap E,\qquad h_E=h/(z\bar z).
\]
The check on \(a\bar a\) implies \(h_E\in E^+\). The lifts are exactly \(x=zy\) with \(y\in I_E,\ y\bar y=h_E\). A feasible node has integral \(\mathfrak D_E=(h_E)/(I_E\bar I_E)\). Moreover
\[
         I_E R\subseteq I/(z)\quad\Longrightarrow\quad
         \mathfrak D_E R\supseteq\mathfrak D
         \quad\Longrightarrow\quad
         (N_E\mathfrak D_E)^{1/[E:\mathbb Q]}\le t.                  \tag{4}
\]
The last step uses the elementary norm formula for an extended ideal. Thus the same fixed parameters suffice at every nonempty child. At a bounded terminal degree enumerate integral ideals \(T\) with \(T\bar T=\mathfrak D\), whose norm test now involves only the bounded numerical norm \(N\mathfrak D\le c^d\). For each such \(T\), test \(IT\) for a generator of absolute square \(h\). Recover one if it exists, multiply by every root of unity, and verify the outputs. These are all solutions because generators of a single ideal with the same Hermitian value differ by a unit whose conjugates all have modulus one. [Prescribed generators over CM orders](https://arxiv.org/abs/1706.07373)

For the actual fractional intersection in (4), choose \(D_*\in\mathbb Z_{>0}\) clearing the integral-basis coordinates of \(I/z\), intersect \(D_* I/z\) with \(O_E\) by HNF, and divide the resulting lattice by \(D_*\). An independent PARI/GP check used degrees \(d=16,32\), split rational primes \(p=97,193\), respectively, and \(T=(1-\zeta)P\,\tau P\) for a prime \(P\mid p\). At \(d=32\) it also included one prime above 3 in \(T\). With \(x=(3+\zeta+2\zeta^3)/(1+\zeta^2)\), \(I=(x)/T\), \(h=x\bar x\), and nonintegral line scalar \(z=x(2+\zeta^2)/(3+\zeta^{-2})\), both intersections gave \((N_E\mathfrak D_E)^2=N_K\mathfrak D/4\). The two initial \(t\)'s were approximately \(3.4223\) and \(6.0483\). This checks intersecting ramified, overlapping and odd local data in the original rational coordinates.

Refresh each line in the original field to prevent iterative coefficient growth. Write the original data as \(I_*,h_*\), and choose \(T_*\in\mathbb Z_{>0}\) clearing the denominators of \(I_*\). A viable line of present degree \(d\) contains \(d\) independent integral rotations of \(T_*x\), all of coefficient length \(T_*\sqrt{\operatorname{av}(h_*)}\). Reject its saturated integral section if its covolume exceeds this bound to the power \(d\). Take a short nonzero scalar from an LLL-reduced basis of every surviving section and recompute the restricted ideal and norm from the original data. The binary size of this scalar is polynomial in \(n,\beta\), including on false branches. Each next section is computed from a single step on refreshed data. The rational metrics, coefficient ideals, output bases, CRT lifts and terminal candidates consequently have polynomial bit height at fixed \(s,k\). There are at most \(\operatorname{poly}_c(n)\) admissible residue trials per node through \(O(\log n)\) levels. All quantum filtration calls have fixed field rank and can be amplified over the full tree. Test accumulated solutions in the original ideal and norm. Optional preprocessing by verified quantum factoring can first incorporate the forced half-exponents of conjugation-fixed primes in \(I\); this only enlarges the class of inputs satisfying the residual norm cutoff. [Forced allocations](PRESCRIBED_NORM_FROM_MIDPOINT_PHASES.md#one-midpoint-for-every-solution)

## A high-geometric-mean part of a physical ball

For an arbitrary positive invariant Gram \(q(w)=\operatorname{av}(\alpha w\bar w)\), let \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). In strict quantum quasipolynomial time one can list every word satisfying
\[
                 q(w)\le (17/4)g,\qquad
                 \operatorname{GM}(\alpha w\bar w)\ge4g .             \tag{5}
\]
Neither the value nor the odd cofactor is supplied. Use the earlier Laguerre/Frobenius value search with \(s=32,\ u=3,\ T=4,\ C=17/4\). Its sufficient inequality is \(C<c(u)T^{u/(1+u)}G^{1/(1+u)}\), where \(G=3^{31/108}>137/100\) and \(c(u)=\sqrt{\mathrm e}(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}\). The eighth power of the right side is \(\mathrm e^4\,3^9G^2/16\), above \((17/4)^8\) even with \(\mathrm e,G\) replaced by \(8/3,137/100\). For each reported \(v\) use the present algorithm at \(h=v/\alpha\); its \(t=\operatorname{GM}(v)/g\) is at most \(17/4\), inside the two-variable range. Reprice and check (5). Whenever a minimizing word belongs to this sector, the least returned word is a true minimum. [Acquiring positive values from the original Gram](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md#recovering-an-unknown-positive-hermitian-value)

The full-ball theorem through \((5/2)g\) also has a branch for lower geometric means. That branch needs independent phase and real-line acquisitions, and the older named-value completion already covered their common cap. Consequently the larger norm threshold prices the new sector (5) and other acquired values. A uniform full ball through \(17g/4\) would also need to acquire the omitted low-mean sector. [Two branches in the full-ball theorem](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md#completing-every-unary-word)
