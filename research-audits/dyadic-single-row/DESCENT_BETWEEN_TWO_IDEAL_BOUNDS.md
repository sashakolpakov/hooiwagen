# Recovering a scalar extension between two ideal bounds

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), with a specified standard subfield \(E\supseteq\mathbb Q(i)\) of degree \(b\). The inputs are fractional ideals \(P\subseteq V\) and a totally positive weight \(\alpha\) defining \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\). We seek a witness to
\[
 P\subseteq c A O_K\subseteq V,\qquad c\in K^\times,\quad A\text{ a fractional }O_E\text{-ideal},\quad \alpha c\bar c\in E.       \tag{1}
\]
Fix rational \(1<T<2\,3^{8/27}\). If \([V:P]\le T^{2n}\), a bounded-error quantum algorithm decides (1) and returns a verifiable witness on positive instances in \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\) time for total input bit length \(\beta\). There is no restriction on the primes in \(P/V\). The interpolation generalizes the coefficient ideals from the four-place construction; the local division at three and the first-term evaluation test are inherited. [Four-place proof](FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md) · [Frobenius chain](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md#a-fixed-chain-raises-the-phase-radius) · [Canonical evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## A polynomial for each quadratic step

At a node in a standard field \(K'\) of degree \(t>b\) write \(P',V',\alpha'\) for the bounds and metric. Let \(\tau(\zeta_{2t})=-\zeta_{2t}\). A true scalar \(c'\) at the node gives \(a=c'/\tau c'\) with
\[
 a\tau a=1,\quad a\bar a=h=\tau\alpha'/\alpha',\qquad
 P_a=P'/\tau V'\subseteq(a)\subseteq V_a=V'/\tau P'.                   \tag{2}
\]
Set \(w=t^{-1}\log[V_a:P_a]\), initially twice the normalized log width of the node. Both \(|Na|\) and the geometric mean of \(h\) equal one.

For \(t\ge8\) use \(\sigma(\zeta_{2t})=\zeta_{2t}^3\) and an odd reading prime \(\ell\equiv3\bmod 2t\) specified below. The involution fixes the unique dyadic prime and each prime above \(3,\ell\), because \(\sigma^{t/4}=\tau\). At those primes impose order zero on both endpoints, rejecting an interval excluding zero. Equation (2) forces that order. This tightening preserves \(P_a=(\tau V_a)^{-1}\), hence \((NV_a)^{-1/t}=\exp(w/2)\) with the reduced width. Only the three specified rational prime fibers need local arithmetic. Try both possible residues of \(a\) modulo 2, namely 1 and \(\pi/\tau\pi\) with \(\pi=1-\zeta_{2t}\). Indeed \(\tau\) fixes units modulo 2 and \((\pi/\tau\pi)^2\equiv1\bmod2\). At three we have \(\sigma a\equiv a^3\) by Frobenius.

Take even \(k\), let \(J=P_a/V_a\), and give the unshifted monomial of degree \(i\) coefficient ideal
\[
 L_i=V_a^{-i}J^{-\min(i,k/2)},\qquad i=0,\ldots,k.                       \tag{3}
\]
Write \(l=v_Q(V_a), u=v_Q(P_a), v=v_Q(a)\) at a prime. Its contribution to a monomial's evaluation order is at least \(i(v-l)-\min(i,k/2)(u-l)\). The minimum occurs at \(i=k/2\) and is \((k/2)(v-u)\). At the ordinary determinant use the mean coefficient order over the indices. Multiply by log prime norms and sum. Since \(\log|Na|=0\), the mean coefficient order sum minus the minimum evaluation order sum equals
\[
 \left(\frac k2-\frac1{k+1}\sum_{i=0}^k\min(i,k/2)\right)tw
          =\frac{k(k+2)}{8(k+1)}tw .                                     \tag{4}
\]
This also holds with overlapping prime supports.

Use a fixed chain of \(s\) variables for \(a,\sigma a,\ldots,\sigma^{s-1}a\). For a monomial of multi-index \(i\) multiply the corresponding conjugates of (3). Sum the slotwise evaluation lower bounds. Give its coefficient squared weight \(N\prod_{j=0}^{s-1}(\sigma^j h)^{i_j}\) under the normalized trace, with \(N=(k+1)^s\). Evaluation contracts by Cauchy–Schwarz at each embedding, and all weights beyond the common factor have geometric mean one.

At 2 enlarge by the tensor of shifted bases \(2^{-i_j}(X_j-\sigma^jr)^{i_j}\) for the matching residue \(r\). At 3 replace the monomial by the product of \(X_j^{i_j-3h_j}\) and edge factors \(((X_j^3-X_{j+1})/3)^{h_j}\), where \(h_j=\min(\lfloor i_j/3\rfloor,k-i_{j+1})\) and the last \(h_j=0\). All evaluations are integral there. The greatest exponent in slot \(j\) is at most \(i_j+h_{j-1}\le k\). Before the divisions the basis changes by a triangular matrix of diagonal one. Use HNF for the two primary enlargements, preserving (3) elsewhere. Writing \(S_k=\sum_{i,j=0}^k\min(\lfloor i/3\rfloor,k-j)\), the squared normalized determinant divided by the lower bound on a nonzero evaluation image is at most
\[
 N\exp\left\{s\frac{k(k+2)}{4(k+1)}w-sk\log2-2(s-1)\frac{S_k}{(k+1)^2}\log3\right\}.    \tag{5}
\]
The index contribution per edge has the same two-variable marginal over the box. Integration on the unit square gives \(S_k/(k+1)^2=4k/27+O(1)\). Choose fixed \(s\) so that \(T<2\,3^{8(s-1)/(27s)}\), then fixed even \(k\) making (5) below one at \(w=4\log T\). These finite choices can be made by integer powering. The first canonical semistable term gives a common nonzero vanishing polynomial: a nonzero evaluated subideal would have scale exceeding that of this semistable source, while the map contracts from its quotient norm. [Local changes of basis and evaluation proof](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

## Reading the quotient and descending

Choose \(\ell>\max(k,T^4,16)\). An auxiliary prime \(\ell\equiv3\bmod 2t\) above this constant has polynomial numerical size in \(t\) by the effective least-prime bound: enlarge the power-of-two modulus and prescribe a sufficiently large coprime residue as in the four-place construction. At one prime \(\mathfrak l\mid\ell\) of degree \(t/2\), divide by a coefficient of least order, reduce, and substitute \(X_j=X^{\ell^j}\). Distinct box monomials give distinct exponents. The nonzero polynomial has degree at most \(k\sum_{j<s}\ell^j\). Factor and test every linear root. CRT gives \(r'\in V_a\) with each trial's residues at \(2,\mathfrak l\). Consider
\[
       O_{K'}+(2\mathfrak l V_a)^{-1}(X-r')
\]
with squared weights \(2,2h\) on unshifted coefficients. Every matching evaluation is integral. Its squared determinant scale is \((NV_a)^{-1/t}/\sqrt\ell=\exp(w/2)/\sqrt\ell<1\). Evaluation contracts, so a first-term linear polynomial gives the exact field root, or a nonzero constant rejects. Check (2) and \(a\tau a=1\). For \(t\le4\) use exact CVP in every class of \(V_a\) modulo a fixed integer \(s' V_a\), \(s'>2T^2\). Every nonzero vector has squared grade at least \((NV_a)^{2/t}\ge T^{-4}\) in the metric \(h^{-1}\), by AM–GM. This lists every candidate of required squared grade one with constant work outside polynomial bit arithmetic in these fixed dimensions. [Auxiliary prime and affine root recovery](FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md#a-single-split-into-modular-residues)

For each candidate solve \(z'=a\tau z'\) by rational linear algebra. Discard a zero solution space. Otherwise the solutions form one line over the half field. Multiply by the current frame to obtain a subspace in the original \(K\), then refresh its frame as below. For any current subspace \(zK'\) recover its endpoints directly from the original inputs,
\[
 V'=(V/z)\cap K',\qquad P'=\big((P/z)^{-1}\cap K'\big)^{-1},\qquad \alpha'=\alpha z\bar z.
\]
Discard if \(P'\not\subseteq V'\) or \(\alpha'\notin K'\). At a prime \(q\) of \(K'\) the allowable valuation interval has endpoints
\[
 \max_{Q\mid q}\Big\lceil v_Q(V/z)/e(Q/q)\Big\rceil,\qquad
 \min_{Q\mid q}\Big\lfloor v_Q(P/z)/e(Q/q)\Big\rfloor .
\]
Its length times each \(e(Q/q)\) is bounded by the width of the original interval at \(Q\). Weight by residue degrees, sum and use \(\sum_{Q\mid q} e(Q/q) f(Q/q)=[K:K']\). Thus \(t^{-1}\log[V':P']\le n^{-1}\log[V:P]\) at every node with nonempty interval. At a true node a corresponding next quotient lies on a listed line. At the final \(zE\) take \(A=V'\) and verify both containments and the weight condition in the original input. The resulting ideal need not be the only witness.

The following original-coordinate height bound applies at every level. Let \(C=c A O_K\) be any true witness. Write \(g\) for the Gram determinant to the power reciprocal to the ordinary rank. In standard dyadic coefficient normalization,
\[
      g(A,\alpha c\bar c)=g(C,\alpha)\le g(P,\alpha).
\]
Extension raises ideal norms to the relative degree and preserves the geometric mean of a base weight. Minkowski's bound in dimension \(b\) supplies \(0\ne y\in c A\subseteq V\) with \(q(y)\le b g(P,\alpha)\). Every \(y\zeta_{2t}^i\) has the same grade and belongs to the true intermediate subspace \(c K'\). Choose an integer \(D_0\) clearing the denominators of \(V\) in \(O_K\), and a rational upper bound
\[
 B_0\ge\max\big(1,D_0\sqrt{b g(P,\alpha)/\min_\sigma\sigma(\alpha)}\big)
\]
of polynomial bit length. Determinant bounds for the rational Gram and an eigenvalue lower bound for multiplication by \(\alpha\) suffice. The integral vectors \(D_0y\zeta_{2t}^i\), for \(0\le i<t\), are independent and have ordinary coefficient lengths at most \(B_0\). Thus the covolume of the intersection of a true subspace with \(O_K\) is at most \(B_0^t\). Compute the saturated intersection, discard larger covolumes, and choose a nonzero LLL vector as the refreshed \(z\). Its original bit length is polynomial in \(n,\beta\) on every retained branch. Any nonzero vector generates the same one-dimensional \(K'\)-space. Recompute endpoints and weight from this original-coordinate frame so that the height dependence does not compound at successive levels.

There are \(O(\log n)\) levels and \(\operatorname{poly}_T(n)\) children per node. Local rings, rational linear solves, and all false trials have polynomial bit cost outside the fixed-rank filtration calls. Amplifying over the entire bounded search gives the claimed strict quasipolynomial time. Each returned witness has an exact verification; completeness and negative decisions have the stated success probability.

## Consequence for original-metric shortest vectors

In a written unary chart take a specified binomial-tower multiplier \(F\), set \(J_0=I/F\), and apply (1) with \(P=\bar d J_0,\ V=J_0/d\) for a specified integral \(d\ne0\). Here \([V:P]=|Nd|^2\), so \(|Nd|^{1/n}\le T\) suffices for witness recovery. This permits dyadic factors, repeated or overlapping conjugate factors, and arbitrary residue degrees. Any successful witness gives \(L=Fc A O_K\) with \(dL\subseteq I\subseteq\bar d^{-1}L\). For a fixed house bound \(D\ge\max_\sigma|\sigma(d)|\), one has \(\mu(I)\le D^2\mu(L)\). Every shortest \(x\in I\) gives \(\bar d x\in L\) through \(D^4\mu(L)\). For the verified \((3+\zeta)\)-towers and \(b=O(\log^2 n)\), the complete reference list at this cap costs \(2^{O_D(b+\log(2n))}\operatorname{poly}(\beta)\). Divide by \(\bar d\), test membership in \(I\) and minimize the original grade to recover every tie. A quasipolynomial bank of written factors, fields or guards can be searched with all failures charged. [Original-metric tower list](RECOVERING_HIDDEN_TOWERS_FROM_IDEAL_BOUNDS.md#complete-the-search-in-the-original-metric) · [Tower certificate in a marked chart](VISIBLE_SIGNED_DEFECTS_IN_A_HIDDEN_TOWER.md)

For example \(d=1+2\zeta\) has house at most three and norm \(2^n+1\); the rational guard \(d=2\) is allowed as well. The direct four-place calculation for \(2-\zeta\) additionally recovers the two original allocating ideals from the true quotient. Here it suffices to find any verified reference tower. An unrestricted SVP algorithm using this approach would still need to find affordable reference data retaining a shortest word on every input.

The guard can also be unknown. For a promised fixed house bound \(D\), every possible integral \(d\) satisfies \(\sum_i d_i^2=\operatorname{av}_\sigma|\sigma(d)|^2\le D^2\) in the ordinary cyclotomic power basis. Enumerating its integer coefficients costs \(n^{O_D(1)}\), including all failures. One can avoid exact house comparisons by using the certified bound \(\sum_i|d_i|\le\sum_i d_i^2\le D^2\) for every nonzero enumerated word. The resulting reference ball still has a fixed radius ratio. Test the norm inequality before performing the interval descent. Likewise any implementation admitting a fixed coefficient-norm bound per factor at each of \(O(\log n)\) levels has only \(2^{O(\log^2 n)}\) candidate products. Its final metric must still satisfy the verified split recurrence for the reference list; that test and every unsuccessful product are part of the cost. [Verified split and list bound](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md#a-verified-split)

An independent degree-eight computation takes exhaustive ratio balls in place of the fixed-rank interpolation calls. With dyadic guard 2 the input interval has index 65,536 and yields four verified witnesses. A mixed fractional chart with guard \(1+\zeta-\zeta^3\) has index 289 and yields eight. In each case exactly one returned line agrees with the hidden fixture. The singleton interval \(P=V=O_K\), weight \(3+\zeta+\bar\zeta\), yields none. Indeed the Gaussian base is principal, so a witness would make this weight rational after multiplication by the norm of a unit. Its absolute field norm is \(47^2\), which is not a rational eighth power. [PARI/GP replay](check_ideal_interval_descent.gp)

## How narrow an interval can contain the original class?

For almost every canonical unitary class, a source-containing interval cannot give the constant-width input of (1), even if its endpoints are chosen using the full Gram. More precisely, outside a proportion \(\exp(-\Omega(n))\) of those classes, every interval \(P\subseteq I,C\subseteq V\) containing a representative \(I\) and an ideal \(C\) extended up to scalar from any proper subfield satisfies
\[
                  \frac{\log[V:P]}n\ge\tfrac18\log n-O(1).
\]
This statement includes principal rescalings of \(I\), in particular the trial \(I/F\). Write \(I/C=U/W\) with coprime integral ideals. Coordinatewise the valuation difference is bounded by the local width, hence \(N(UW)\le[V:P]\). Some involution \(\tau\) fixes the bottom subfield, so \((1-\tau)[C]=0\) and the pair \((U,W)\) determines \((1-\tau)[I]\). There are at most \(X^s\zeta_K(s)^2\le X\exp(O(n))\) integral pairs of product norm at most \(X\le n^{n/2}\), taking \(s=1+1/\log n\). On the canonical unitary subgroup the image of each of the three involution differences has size at least \(n^{n/8}\exp(-O(n))\). Every image class has equally many preimages. Take \(X=n^{n/8}\exp(-an)\) at a sufficiently large absolute \(a\) and sum over the three involutions. This applies regardless of the metric condition on the proposed \(C\). It leaves open a search on intervals excluding the source ideal with a separate minimum-preserving transfer. [Class counts and Euler-product bound](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)
