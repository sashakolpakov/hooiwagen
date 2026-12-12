# Reading shared half-ball keys by diagonal-subtracted variance

Let \(\sigma(x)=\sum_i x_i\omega^i\bmod p\), where \(p\) is the odd native prime. Use the ordinary squared coefficient cost \(q\), and let \(B\) be a positive integer trial energy. Draw two words \(x,y\) from separately priced light sources, with known nonnegative rational physical weights. The standard source consists of the integer half-balls through \(\lceil B/2\rceil\), optionally with each individual grade pinned. The output word is \(d=x-y\). This method makes no query that asks whether a named original-prime fiber has a physical member.

## A signed test using only marginal tables

Take an integer row \(A(x)=\sum_i h_i x_i\) with \(h_i=\operatorname{center}_p(t\omega^i)\) for any nonzero scalar \(t\). For a named carry \(j\), write \(\Delta=A(x)-A(y)-jp\). If \(q(d)\le B\), the possible native carries have \(|j|\le\lfloor B/2\rfloor\) because \(\|d\|_1\le q(d)\). Try every such carry. The extra parameter \(t\) can be one or range over an input-priced menu.

For an auxiliary modulus \(m\) and a coarse key \(a\), retain the cell

\[
 A(x)\equiv a\pmod m,\qquad A(y)\equiv a-jp\pmod m.
\]

Its integer mismatch is \(z=\Delta/m\). Remove the identical pairs \(x=y\). The guard

\[
             g(x,y)=B+1-q(x-y)-Bz^2
\]

is positive only for a verified nonzero native word of cost at most \(B\). On a false mismatch \(|z|\ge1\), the guard is at most \(1-q(d)\le0\). A zero mismatch with cost greater than \(B\) also gives nonpositive guard.

For any written polynomials or other priced real features \(\phi_a\) on this pair source, form the exact signed Gram \(C=\sum_{x\ne y}w_xw'_y g\phi\phi^{\mathsf T}\). Positive inertia gives a rational direction \(v\) with \(v^{\mathsf T}Cv>0\). Its pair weights \(g\,(v^{\mathsf T}\phi)^2\) are signed, so pin the next digit on either arm to a child of positive sum. Keep \(v\) and all window choices fixed throughout the descent. The final pair gives the original difference and verifies both energy and membership. A negative semidefinite Gram certifies failure for the entire chosen feature span. It does not certify the absence of a good pair. Every positive direction remains sound at a trial not already known to satisfy \(B\le\mu\).

No energy counter for \(q(x-y)\) is needed. Use

\[
 q(x-y)=q(x)+q(y)-2\sum_i x_i y_i .
\]

Each raw power of \(\Delta\) expands by the binomial theorem into a sum of a left and right raw power product. The term \(x_i y_i\) adds one coordinate mark to each marginal. Take the same grades and coarse residues in every term. Ordinary coefficient grade transfers with the specified small counters compute the raw power and coordinate-marked moments at any physical prefix. Each digit adds to the raw score by an integer shift and updates all moment powers by the binomial theorem. The diagonal contribution can be computed by one word transfer under the intersection of the two pins, with pointwise product weight \(w_xw'_x\) and \(z=-jp/m\). If the two exact grades differ or the two required residues disagree, the diagonal is already empty. This makes the calculation a genuine off-diagonal physical variance even when there are many singleton coarse keys.

An alternative feature is a difference of word signs \(s(x)-s(y)\). This vanishes on the diagonal before summation. The single-site Walsh marks \(s_i(x)=(-1)^{x_i}\) suffice to cover every minimum across such tests, since an all-even native minimum would divide by two in the same lattice. This does not assert one sign mark attains useful native mass. The signs factor on the two arms and cost independent marginal transfers.

## Several windows without their full product modulus

Let the bank contain different small moduli \(m_a\ge L\ge1\), all using the same named raw carry. Feature \(\phi_a\) can be a raw polynomial, a separately priced signed child mark, or a Walsh mark on the coarse key, multiplied by the indicated congruence at \(m_a\). The full Walsh table on one padded alphabet spans the separate indicators of all its shared keys. A separate basis entry may instead pin its coarse key literally. On the support of any linear combination \(v^{\mathsf T}\phi\), a nonzero \(\Delta\) is divisible by at least one of the bank moduli. Thus \(|\Delta|\ge L\). Replace \(z^2\) in the guard by \((\Delta/L)^2\) and form the Gram on the union of these directions. Each entry needs only the masks for *its two features*. The product of the entire bank does not occur in the counter size. Exact finite costs include the numerical sizes of these one or two auxiliary moduli, grade bounds, raw moment degrees, feature dimensions and prefixes. Original \(p\) contributes only through integer bit length and the named carry. The assertions apply to polynomial numerical grade caps or to separately supplied affordable marginal transfers at larger caps.

On a failed proposed pair with \(\Delta_*\ne0\), any new modulus not dividing \(\Delta_*\) gives a direction rejecting that concrete bad record while preserving the raw match. The expanded bank can be tested anew without imposing the intersection of every previous arm. An indefinite result provides the original witness. A negative semidefinite result excludes every direction in the new finite span, with no assertion about other spans. Linear combinations can only improve the best measured Rayleigh ratio. The procedure does not prove that arbitrary failures force repeated progress at a bounded total cost.

### Acquiring a translation before the original match

Allow an input-written affine family of integer translations \(c=c_0+Uz\), equipped with the congruence \(A(c)\equiv b\pmod m\). Keep a coarse pair cell where \(A(x)-A(y)\equiv b+jp\pmod m\). Let the output be \(s-c\) for \(s=x-y\), and replace the mismatch by \(A(s)-A(c)-jp\). These tests remain sound after excluding \(s=c\). A fixed transverse coordinate can exclude it for the entire family. If \(jp\not\equiv0\pmod m\), the coarse congruence itself excludes it uniformly. No separate diagonal correction for many unknown shifts is needed in either case.

Fix a previously priced amplitude and form its positive squared law on this *coarse* pair cell. Let \(\bar s\) be its raw physical mean, known from the same marginal moments. The translation maximizing the expected signed guard minimizes

\[
 \|c-\bar s\|^2+\frac{B}{m^2}\bigl(A(c)-A(\bar s)+jp\bigr)^2
\]

over the entire affine congruence family. This follows by centering the two squared terms at their ordinary means. The centered variances do not depend on \(c\). HNF handles the congruence in \(z\), and an exact closest-vector call in the resulting translation rank computes the best \(c\). A directly priced low-rank family permits this optimization without listing its shifts. Use the selected \(c\) in the same signed prefix descent. The optimization is for the selected amplitude and coarse cell. It makes no claim about choosing a family or jointly optimizing both the coefficients and the translation.

## Measured nonnegative failure budget at the first shell

When \(B\le\mu\), put

\[
   F(x,y)=q(x-y)-B+B(\Delta/L)^2 .
\]

On off-diagonal mask-supported pairs, \(F\) is zero exactly on the verified pairs through \(B\) and otherwise at least one. For native pairs this follows from \(q(d)\ge\mu\), and for raw misses it follows from \(|\Delta|\ge L\). For the single-modulus chart take \(L=m\). The exact moment calculation yields both \(G=\sum w_xw'_y\phi\phi^{\mathsf T}\) and the nonnegative defect Gram \(J=\sum w_xw'_yF\phi\phi^{\mathsf T}\); thus \(C=G-J\). For any \(v\) with nonzero squared mass, the normalized law proportional to \(w_xw'_y(v^{\mathsf T}\phi)^2\) has verified probability at least

\[
                 1-\frac{v^{\mathsf T}Jv}{v^{\mathsf T}Gv}.
\]

Its unnormalized foreign mass is at most \(v^{\mathsf T}Jv\). A nonzero amplitude in the kernel of \(J\) gives a zero-failure physical proposal. To price conditional squared weights for preparation, take sums of the same positive squared amplitude on each prefix, with no original equality test. If \(C\) has positive inertia \(r\), the actual good feature rows span dimension at least \(r\), since bad pairs add nonpositive terms to \(C\). After finding a verified row, take directions orthogonal to it and repeat to extract independent verified rows. This gives independent physical directions if the output features are the original displacement coordinates.

With unit weights and a direction equal to one on the full good subset of the tested chart, a small absolute defect also prices the exact good counts. Use nearest-integer rounding on prefixes where \(v^{\mathsf T}J_\pi v<1/2\); at other prefixes split until a direct physical leaf check. At each depth there are at most \(2v^{\mathsf T}Jv\) split prefixes since \(F\) is pointwise nonnegative. This counts pairs with their actual multiplicities. It does not assume a single encoding for each difference. For witness extraction no such constant amplitude or absolute bound is needed.

This is a way to turn a priced diagonal-subtracted variance into a deterministic short difference. It needs neither a heavy **true** residue supplied in advance nor full native equality in the marginal tables. It does require that a written bank, a coarse cell, or a fitted polynomial direction have positive guard. An unrestricted half-ball with exponentially many physical words can still have exponentially small useful mass in every tried window. [Separate divisor-agreement guards](DIVISOR_AGREEMENT_SEARCH.md)

## Finite native check

Use \((n,p,\omega)=(8,113,35)\), exact child grades \((2,3)\), trial \(B=5\), and the auxiliary modulus 41. With \(t=1\), test all five possible raw carries and all 41 shared coarse keys using the separate degree-six marginal moment tables. Four cells have positive degree-two inertia. The first is raw target \(-113\), key 11. This cell contains seven physical pairs, two genuine and five false. Its constant signed guard is \(-198\), and the full degree-one Gram is negative semidefinite. On the same cell the direction \(P(z)=8-6z+z^2\) has signed sum \(92\). A direction found by rational symmetric elimination and 26 conditional prefix transfers emits \((1,0,-1,-1,0,-1,-1,0)\) at energy five. An independent full native audit finds exactly 32 minima and no lower solution. The solver only tests the original field equation on the extracted difference. This finite cell is small enough for direct enumeration as well. [Replay](../code/experiments/half_ball_variance_guard.py)
