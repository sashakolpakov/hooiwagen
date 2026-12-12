# A native row pool that covers a minimum after one donor rotation

On the degree-64 input \((p,\omega)=(110849,1416)\), adding \(X\) times the first longer full-basis row to a pool of 141 longer rows raises the maximum number of correct odd-lag crossings from 17 to 18. Eighteen is the sufficient threshold for listing physical conductor lines that include this minimum's line at energy five. The enlarged pool attains it at lag one, using independent scales on the two embedding cycles. With both scales fixed to one, its best odd lag has four correct crossings. [Conductor-line recovery theorem](SCALED_CONDUCTOR_PRODUCT_READINGS.md)

## Inputs and audit target

Let \(X=\zeta_{128}\), \(Y=X^2\), and write a physical word as \(a(Y)+Xb(Y)\). Reduce the native kernel basis using the last site as pivot, FLINT LLL with \(\delta=0.75,\eta=0.51\), and exact Gram arithmetic. The ordinary full basis has least squared coefficient norm \(B=5\). Its 45 strictly longer rows form the **full** pool. For each \(e=4,8,16\) and odd \(1\le j\le 64/(2e)\), reduce the basis on the two residue classes \(0,j\bmod 64/e\) by the same rule. The 96 strictly longer rows in these bases form the **restricted** pool. The first longer row in full-basis order is \(g=X^2-X^3+X^6-X^8+X^{11}+X^{13}\), of energy six. All donor rotations use ordinary multiplication by \(X\) in the negacyclic ring. [Original basis construction and input selection](LOWER_FIELD_QUOTIENT_MOVES.md)

The pool construction uses the native input and ordinary LLL incumbent. To **measure coverage retrospectively**, the replay uses the previously identified word
\[
                    f=X^4-X^{19}-X^{24}+X^{25}-X^{33}.
\]
It verifies \(f(\omega)=0\) and \(q(f)=5\). It also compares all 8,193 signed half-words on at most two distinct sites. Equal residues on disjoint supports would give a shorter signed-unit word, and every signed-unit word of energy at most four admits such a partition. The sole remaining form at this cap is a single double digit, whose residue is nonzero. The check thus certifies the target's minimality independently of the agreement test. The ordinary full basis already attains energy five. [Executable audit](../code/experiments/scaled_conductor_pool_audit.py)

## Local distortion and crossing count

The split sites of \(\mathbb Q(Y)\) are \(\theta=\omega^{2s}\) with \(s\) odd modulo 64. Put \(i_\theta=\theta^{16}\), \(a_+=a(\theta)\), \(a_-=a(-\theta)\), and define \(b_+,b_-\) similarly. The readings of a word at this site are
\[
 U=a_+a_-+i_\theta\theta b_+b_-,\qquad
 V=\frac{a_+b_-+b_+a_-}{2}+
          i_\theta\frac{a_+b_--b_+a_-}{2}.
\]
The replay verifies \(w(x)w(i_\theta x)=U+(1+i_\theta)xV\) at both square roots \(x\) of every \(\theta\), for every donor and the target. The target has \(UV\ne0\) at all 32 sites. The single-donor table contains the distinct nonzero ratios \(U(g)/V(g)\). The mixed table chooses numerator and denominator donors independently and contains the distinct nonzero ratios \(U(g)/V(h)\). Entries with a zero numerator or denominator are omitted. Since \((U(Xg),V(Xg))=i_\theta\theta(U(g),V(g))\), adjoining a rotated donor can change the mixed table even when the single-donor table stays identical.

Index the two cycles by \(s=5^j,3\cdot5^j\bmod64\), respectively, with \(0\le j<16\). A site matches when its list contains \(\lambda_c U(f)/V(f)\), where the nonzero distortion \(\lambda_c\) is constant on cycle \(c\). Donor choices may vary by site. For lag \(d\), count every start \(j\) for which both \(j\) and \(j+d\bmod16\) match. Maximize each cycle's crossing count over its own scale, then add those maxima at the **same lag**. The replay tests \(d=1,3,5,7\). Reversing a lag gives the same count. For the supplied target every scale with at least one match equals a listed entry divided by the nonzero target at that site. Grouping those ratios by scale computes the exact optimum.

An agreeing crossing provides a local projective equation for \((U\sigma^d V,V\sigma^d U)\) because the scale cancels. The determinant condition from the theorem is \(p^T>B^{4m}\), where \(m=[\mathbb Q(Y):\mathbb Q]=32\). Direct integer comparison gives \(110849^{17}\le5^{128}<110849^{18}\). Every odd lag fixes a field of degree two. [Determinant bound and physical-line price](SCALED_CONDUCTOR_PRODUCT_READINGS.md)

## Exact coverage

The vectors of crossing totals below follow lag order \((1,3,5,7)\). The width range counts distinct nonzero symbols per site in the mixed table. The single-donor column gives the maximum over all odd lags and both independent scales. Its unscaled crossing count is zero throughout.

| Donors | Rows | Single-donor max | Mixed width range | Mixed scaled crossings | Mixed unscaled crossings |
| --- | ---: | ---: | ---: | --- | --- |
| Full | 45 | 1 | 1,867–1,963 | 4, 4, 5, 4 | 0, 0, 0, 0 |
| Restricted | 96 | 1 | 3,026–8,140 | 8, 10, 10, 10 | 0, 3, 3, 0 |
| Combined | 141 | 2 | 10,262–17,508 | 17, 14, 15, 15 | 1, 3, 4, 1 |
| Combined plus \(Xg\) for the first longer full row | 142 | 2 | 10,455–17,751 | **18**, 17, 16, 16 | 1, 3, 4, 1 |
| Restricted plus \(Xg\) for each restricted donor | 192 | 1 | 8,823–22,859 | **18**, 17, 16, 16 | 2, 4, 4, 1 |
| Combined plus \(Xg\) for each donor | 282 | 2 | 27,962–44,877 | **26**, **26**, **26**, **25** | 5, 7, 8, 3 |

For the 142-row pool, lag one and list-to-target scales \((105182,79015)\) give nine correct starts on each cycle. Numbered from zero, the starts are \((4,5,6,7,8,9,13,14,15)\) and \((0,1,7,8,9,10,11,12,15)\). Thus one concrete input-generated menu meets the crossing hypothesis on this fixture. The change of menu was tested after examining the unrotated pool. Coverage on other inputs or other minimum orbits is open.

The audit runs the local arithmetic and the crossing search with the known target. Recovering an unknown target by the theorem also charges the start subsets, list entries and subsequent lattice calls. With list width \(\ell\), its general trial bound is \(16\binom{32}{18}\ell^{36}\) on this input. These calls were not executed here. Run the finite audit with `python3 experiments/scaled_conductor_pool_audit.py` in the repository's Python environment. [Local replay](../code/experiments/scaled_conductor_pool_audit.py)
