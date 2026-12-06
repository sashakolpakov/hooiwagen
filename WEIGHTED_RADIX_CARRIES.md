# Count wide-carry trajectories by ordered digit intervals

Let \(p\) be the original odd prime and let source \(j\) be an independent family of physical records. Each record has a centered integer discrepancy \(d_j\) at multiplier \(a_j\). Take \(a_{j+1}=k_j a_j\bmod p\) for positive integer radices \(k_j\). Suppose the written exterior caps are \(|d_j|\le M_j\) and \(k_jM_j+M_{j+1}<p/2\). Then imposing a centered carry bound \(E_j\) on \(d_{j+1}-k_jd_j\bmod p\) gives the literal equation
\[
                 d_{j+1}=k_jd_j+e_j,\qquad |e_j|\le E_j.
\]
Here \(2E_j<k_j\), so a terminal score fixes all its predecessors by nearest-integer division, rejecting a remainder outside the bound. No physical shared parent is required. Write \(K_j=\prod_{i=0}^j k_i\), with \(j=0,\ldots,r-2\) for \(r\) sources. If
\[
                 \frac{M_{r-1}}{K_{r-2}}+\sum_{j=0}^{r-2}\frac{E_j}{K_j}<1
\]
then every passing first record has \(d_0=0\), by telescoping and integrality. A nonzero first physical record is therefore native. The other records may all be foreign.

## The arithmetic loss can be small

For a common radix \(k\ge8\), let \(E=\lfloor(k-1)/4\rfloor\), use the common exterior cap \(M\ge1\), and put \(t=\lfloor\log_k M\rfloor\). With at least \(t+1\) digit positions, at least
\[
                        \frac{2M+1}{24\cdot 3^t}
\]
integers in \([-M,M]\) have a valid signed-digit trajectory starting at zero. Use \(t\) arbitrary low digits from \([-E,E]\). Their combined magnitude is less than \(k^t/4\). Put \(x=M/k^t\) and choose the next digit of magnitude at most \(\min(E,\lfloor x\rfloor-1)\), with remaining high digits zero. There are at least \(x/8\) choices for that digit. Also \(2E+1\ge k/3\), so there are at least \(M/(8\cdot 3^t)\) distinct terminal scores. Earlier scores stay through \(M\) by backward division. This lower bound concerns arithmetic scores under a uniform terminal interval. Actual source availability on those scores is a separate measurable condition.

## A one-dimensional order for all source intervals

Start at \(d_0=0\). Use the ordinary mixed-radix rank \(D\) of the digit tuple \(e_0,\ldots,e_{r-2}\) in lexicographic order, with alphabet sizes \(2E_j+1\). Every short score \(d_j(D)\) is nondecreasing in that same rank. To see this, compare first differing digits and bound the sum of the later signed differences by less than the earlier radix product, using \(2E_i<k_i\). The values are strictly increasing on the prefix of digits that the score uses. In particular an integer interval on any ancestor score pulls back to a single interval on \(D\), computed by binary search independently of numerical width.

Suppose the exact multiplicity \(c_j(d)\) of the physical source at score \(d\) is given by a sum of finitely many written pieces. A piece is a polynomial \(P(d)\) on an integer interval and one progression \(d=o\bmod g\), with \(g>0\). The combined multiplicity is nonnegative and integral on the actual scores. Pull back just the interval endpoints of all pieces, and sort them. On each resulting rank block the active piece lists stay fixed. Split a rank interval into \(O(r)\) lexicographic boxes. Descend only through its two boundary prefixes and emit the consecutive full child digits between them as one box. This yields boxes with an ordinary interval of allowed values for each digit, without listing full prefixes.

## Exact weighted counts with residual residue states

For each block start with period \(P_{r-1}=1\), and compute backwards
\[
 L_j=\operatorname{lcm}\bigl(P_{j+1},\, \{g:\ g\text{ is an active stride at }j+1\}\bigr),
 \qquad P_j=L_j/\gcd(L_j,k_j).
\]
On each digit box the suffix count is a univariate polynomial in \(d_j=x\) for each class \(x\bmod P_j\). Start at the terminal score with suffix value 1, before multiplying its own multiplicity. To step backwards, combine an active progression at \(j+1\) with a class modulo \(P_{j+1}\) by generalized CRT. A successful combination gives one congruence \(k_jx+e_j=o'\bmod g'\), \(g'\mid L_j\). At a fixed class modulo \(P_j\), this puts \(e_j\) in one ordinary progression inside its allowed digit interval. Sum the corresponding univariate polynomial at \(k_jx+e_j\) by the binomial theorem and exact integer power sums. Add the independent contributions of the pieces. The dependence on \(x\bmod P_j\) is sufficient because \(k_j P_j\) is divisible by \(L_j\). Evaluate the result at zero and multiply by \(c_0(0)\).

The maximum polynomial degree is the sum of the maximal degrees across source stages. The transfer uses polynomially many bit operations in the written data, that degree, and the largest numeric residual period, with no scan of any interval width or full stride. If every active stride at \(j+1\) divides \(k_j\), all periods are 1. A large stride with only a small factor left after the radix absorbs its other factors can also be cheap. The periods are computed before the weighted summation, so a high residue-state cost is visible.

The same procedure prices any rank prefix, so one uniform rank in the total history mass gives an exact trajectory by binary search. The residual index within that trajectory splits in the mixed bases \(c_j(d_j)\). Independent named unranking retrieves the physical records without constructing a product graph. If only terminal physical mass is desired, use Boolean donor-availability profiles and use the actual multiplicity at the terminal source. The procedure needs actual profile counts or availability, rather than an upper congruence profile alone. In particular it does not acquire the original first-source count \(c_0(0)\) when that price is unavailable.

## Fixed-copy counting with unrestricted strides

At a **fixed number of sources**, weighted lattice-point counting gives a second backend with bit complexity polynomial in the written strides, their bit lengths and the numerical degrees, with no dependence on any numerical residue period. Expand the product of the independent counts into tuples of progression-polynomial pieces. In one tuple write \(d_j=b_j+h_j z_j\) at each source. The interval and link inequalities cut out a bounded rational polytope in the \(r\) integer variables \(z_j\). The weight is the product of the corresponding univariate polynomials evaluated at \(b_j+h_jz_j\). Sum this polynomial on the lattice points by the fixed-dimensional weighted generating-function theorem and add the signed contributions of all tuples. Its monomial expansion at fixed \(r\) is polynomial in the total numerical degree. Thus \(s\) pieces per source cost at most \(s^r\) such sums. Extra bounds on named scores or lexicographic prefixes use the same construction, allowing exact sampling of tuples from nonnegative total counts. Rank selection uses disjoint partitions of the scores with their *summed* counts, even if the underlying representation uses signed pieces. The dimension is constant on the dense root in the full-metric radix construction. [Polynomial-weighted lattice-point sums](https://arxiv.org/abs/math/0410111) · [Number of copies at the dense root](FULL_METRIC_RADIX_WINDOWS.md)

The multipliers of the independent sources can also be fixed **before** choosing their link radices. For any nonzero \(a_j\), set \(d_j\) equal to the centered \(a_j\)-multiple of that source's residue discrepancy. Enforce the inequalities on \(k_j d_j-d_{j+1}\) itself. Telescoping to \(d_0=0\) uses the caps and these scalar inequalities. The all-zero trajectory from covered true records survives for every allowed choice of radices, since each discrepancy vanishes on its own source. For a modular implementation keep the stated no-wrap inequalities. One can therefore select radices after inspecting all the independent donor profiles. The affine-window coverage proof still requires its original placement and multiplier laws for each core. This change addresses the cost of composing already priced profiles. The separate price at the exact first-source score and at any requested physical pins remains part of the input cost.

## Learn and check a short interval profile from additive prices

Suppose a source offers the exact moments \(\mu_j=\sum_d d^j c(d)\) and the evaluation \(\sum_d c(d)z^{d+H}\) at a specified finite-field unit \(z\), with the score range known to be \([-H,H]\). An additive path graph supports both operations by transporting binomial moments and by multiplicative edge weights. Other source models must price them separately.

A degree-\(D\) interval-polynomial profile with \(s\) boundaries has a \((D+1)\)-fold unit difference supported on at most \(s(D+1)\) sites. Its signed moments are binomial combinations of the same raw moments, with no query at a large integer score. If \(K\) bounds the difference support, the first \(2K\) moments recover a candidate by ordinary Prony elimination over the rationals. At the true order its leading Hankel block is a square Vandermonde sandwich with nonzero signed diagonal. Factor its annihilating polynomial, require distinct integral sites and solve for the weights. Integrating a candidate difference back from zero adds one shifted truncated binomial polynomial per recovered site, yielding a written interval profile. Failure of a truncated moment fit can be reported before any full histogram is materialized.

To certify a proposal, evaluate the actual and proposed shifted generating polynomials at fresh random field units. The proposed pieces are summed by geometric power sums, using binary splitting in their lengths. Clear written rational denominators and use a characteristic exceeding the coefficient bounds and the shifted score degree by the desired inverse error factor. Different integer profiles then collide with probability at most degree divided by the number of sampled units. Independent repetitions reduce this error; this is a bounded-error global identity test. Where the independent collision count \(\sum_d c(d)^2\) is affordable, it instead gives an exact test. Price \(\sum_d c(d)\widehat c(d)\) using the corresponding interval moments and sum \(\widehat c(d)^2\) by ordinary power sums. The resulting squared discrepancy vanishes precisely for a correct proposal. This includes injective physical score charts, where the collision count equals the total count. These are additional measured ways of acquiring a short profile. They do not imply that a dense raw source has one.

## Verified controls

Run the following from the project root.

    python3 experiments/weighted_radix_carries.py

The replay compares exact weighted counts, subinterval counts and unranking against 250 literal mixed-radix controls. A separate 239-bit terminal-height control has strides \(3\cdot 2^{42},3\cdot 2^{53},3\cdot 2^{61}\) and a residual period of three. It counts a 553-bit weighted population and unpacks its middle rank. A direct independent sum-of-squares formula checks the count.

At \(n=16,p=1153,\omega=194,B=4\), three actual half-tape sources use \(M=50,k=9,E=2\). Both later sources explicitly exclude discrepancy zero. Their exact finite histograms yield 16,128 independent record tuples in the wide-carry band. The middle rank gives scores \((0,1,9)\). The three independent named queries find an original native word of energy four followed by two genuinely foreign parents. The setup uses 480 half records, 1,350 placements and 1,696 finite tile-pair tests to audit the source profiles. The final three named queries make six endpoint lookups and four compatible-pair tests. An independent physical audit verifies the first minimum. This replay charges the profile acquisition explicitly. Uniform acquisition on broad dense inputs remains open.
