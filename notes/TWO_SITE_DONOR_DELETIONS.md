# Two off-native readings from unequal deletions

Work in $\mathbb Z[X]/(X^n+1)$ at dyadic degree $n\ge4$. Let $\omega\bmod p$ have order $2n$. After a fixed physical deletion the unknown remainder has a named residue $y(\omega)=t$ and a squared-length cap $B$. The observations to acquire are $Y=y(-\omega)$ and $Z=y(\omega^{-1})$.

Use an even donor with evaluations $b,d$ at $\omega,\omega^{-1}$ and an odd donor with evaluations $a,c$ there. Both donors are actual written polynomials, which may be drawn independently from input rows. For $u$ in a written subgroup $H\subseteq\mathbb F_p^\times$ use the three-site direction

$$
              (b+au,\ b-au,\ d+c/u).
$$

At $H=\langle\omega^2\rangle$, this is the evaluation of the even donor plus a single even rotation of the odd donor. The full $H=\mathbb F_p^\times$ is also a valid local model. Each direction has an arbitrary common scalar for its three entries. The algorithm uses $abc\ne0$, a nonzero scalar, and a nonzero first entry. Other strata would need separate treatment.

Try one common signed even monomial deletion with value $e$ at $\omega$ and two distinct signed odd monomial deletions with values $x,x'$ there. The deleted pairs are $\{e,x\}$ and $\{e,x'\}$, and their controls $u,u'$ may differ. To cover a physical $y$ both local triples after deletion must fit the same donor pair at these three sites. The controls, scalars and physical residual beyond the deletions are unknown. Signed monomial evaluations at $\omega^{-1}$ are the inverses of their evaluations at $\omega$.

## Elimination of both controls

Set $o=(t-Y)/2$, $E=t-o-e$, $\alpha=d/b$, and $\beta=ac/b^2$. The scalar needed by either deletion is $E/b$ because taking the half-sum at $\pm\omega$ removes the odd lane. The odd reading remaining after the first deletion is $o-x$, so the control is $u=(o-x)b/(aE)$. The prediction for $Z$ is therefore

$$
           e^{-1}+x^{-1}+\alpha E+\frac{\beta E^2}{o-x}.
$$

Equate this with the expression for $x'$. Since $x\ne x'$, this leaves one quadratic in the single unknown $o$:

$$
       (o-x)(o-x')=\beta x x'(t-o-e)^2 .
$$

The polynomial is nonzero. Vanishing leading coefficient would give $\beta xx'=1$. Comparing linear and constant coefficients would then force $x+x'=2(t-e)$ and $xx'=(t-e)^2$, contradicting distinctness. Factor the polynomial over $\mathbb F_p$, including a possible degree drop, and verify the nonvanishing assumptions and all three readings. Recover both controls and test their subgroup membership. For a supplied subgroup of order $h$ this last test uses exponentiation by $h$. Thus the algebraic trial costs one degree-at-most-two finite-field solve and at most two keys, also when the control order grows exponentially in $n$.

At a root the shared third reading simplifies to

$$
 Z=e^{-1}+\alpha E+\frac{o}{xx'} .
$$

This last equality is an affine congruence on the original word with the odd donor entirely eliminated. For a known even donor it requires only $e$ and the product $xx'$ as indices, each a signed root of unity. Two such affine congruences with distinct slopes determine both readings even if their odd donors are unknown. One can also set $K=Z-\alpha(t-o)$ and use three cohorts with a shared unknown $\alpha$ to solve the linear equations $K=e_i^{-1}-\alpha e_i+o/(x_i x_i')$ when their coefficient matrix has rank three. Neither extension supplies a coverage theorem.

When the fourth site $-\omega^{-1}$ also follows the same directed donor model, its prediction is $2(e^{-1}+\alpha E)-Z$. This is an agreement of the two predictions. Three-site agreement does not imply equality to the actual word at the fourth site. The replay below only uses three split-site congruences.

## Cost of recovering a physical word

For $r$ donor pairs and $h_e$ eligible odd deletions at even slot $e$, there are $r\sum_e\binom{h_e}{2}$ scalar solves. This bound charges the failures. The two off-native readings added to the native reading give an affine translate of the ideal of index $p^3$, by CRT. In the ordinary coefficient metric its minimum normalized determinant is $p^{3/n}$, by scalar-rotation invariance and irreducibility of the signed rotation. Thus when $p^{3/n}>3\sqrt B$, the released radius decoder at parameter three gives one complete physical check for each distinct key. Its constant list bound is one in this regime. At larger $B$ this determinant condition can fail. Additional accurately predicted split sites can increase the index, with the cost of selecting those sites charged separately. [Decoder statement and conventions](PUBLISHED_BOUNDARY.md)

## When several local matches force a field equation

Let $F=\mathbb Q(X^2)$, let $F^+$ be its real subfield, and let the bar denote complex conjugation. Write $y=A+C$ with $A$ even and $C$ odd. Fix the signed even monomial $e$, the signed even product $Q=xx'$ of the two odd deletions, and the nonzero even donor polynomial $D$. The odd donor, the split-site controls and the individual factors of $Q$ can all vary between sites. At every regular site where both deleted triples fit, the simplified third reading above gives the vanishing, at that site, of the same algebraic integer
$$
 W=D\bar y-D\bar e-\bar D(A-e)-DC/Q .
$$
The monomial $Q$ is a unit. For $U=\bar y-\bar e-C/Q$ and $V=A-e$, each embedding satisfies $|W|\le |D|(|U|+|V|)$. Apply geometric-mean versus quadratic-mean and the triangle inequality in the normalized embedding metric. Since $q(A)+q(C)=q(y)\le B$, this gives
$$
 |N_K(W)|^{1/n}\le |N_K(D)|^{1/n}\big((1+\sqrt2)\sqrt B+2\big).
$$
Thus $T$ distinct matching split sites force $W=0$ as soon as $p^T$ strictly exceeds the $n$th power of the right-hand side. On splitting even and odd parts, the resulting equations are
$$
             (A-e)/D\in F^+,\qquad C=Q\bar C .
$$
They give one real affine line in each lane from the known templates. For $Q=X^h$ the signed coefficients of $C$ at $j$ and $h-j$ are equal, so a pinned coefficient determines another at its reflected site.

The exchanged calculation, with common odd deletion $e'$, odd donor $D'$ and product $Q'$ of the two even deletions, gives $(C-e')/D'\in F^+$ and $A=Q'\bar A$. The original formulas apply with the parity lanes exchanged because the sign change under $X\mapsto-X$ still separates the two slots. Equivalently rotate by $X$ to make the common deletion even, then undo the rotation, including the factor $X^2$ on the deletion product. When $D/\bar D\ne Q'$ and $D'/\bar D'\ne Q$, each lane is uniquely determined. For instance $A=e+Ds$ gives $s=(Q'\bar e-e)/(D-Q'\bar D)$; check $s\in F^+$, apply the same calculation in the odd lane, and test the resulting word in the original affine problem. Parallel lines can be disjoint or coincide.

The procedure can try every $e,Q,D$ and exchanged triple directly. For each written donor, there are at most $(2n)^2$ monomial choices for its deletion and product. This search needs no list of which split sites matched. Its guarantee requires enough regular matches for both orientations, with transversality in both lanes. The three-site experiment below tests a single native site and uses the local quadratic; it does not establish this stronger hypothesis.

## A genuine mixed residual from native LLL halves

For $n=16$, $p=99713$, $\omega=43978$, the input pin $f_0=1$ leaves $y=f-1$ of known residue $-1$ and $y_0=0$. At the grade-eight trial the residual cap is seven. Reduce the systematic native basis by exact-Gram LLL with $\delta=0.99,\eta=0.51$, using the row order in the replay. Its 16 output energies are ten through twelve. Take the even donor to be $X$ times the odd part of the first LLL row. In turn take the odd donor to be $X$ times the even part of each of the 16 rows. These initial parity shifts place both donors in their specified lanes. The controls include the full even rotation group.

Try all one-even, one-odd deletions in a signed-circle window of span at most five, avoiding physical site zero. There are 14 signed even sites and 84 possible deletions. The selector tests every unordered pair of different odd deletions for a given even site, for each donor. The 3,360 scalar quadratics yield 3,368 roots before deduplication.

| Allowed controls | Distinct three-site keys | Keys with multiplicities | Physical half pairs tested | Verified pinned words |
|---|---:|---:|---:|---:|
| The 16 even rotations | 1 | 1 | 1 | 1 |
| All 99,712 nonzero field elements | 3,136 | 3,368 | 17 | 1 |

Here the physical implementation precomputes the two eight-dimensional half tables through grade seven, each with 12,369 records, and removes the nonzero constant digits on the even side, leaving 5,449 there. Each proposed $Y$ gives the exact two half residues $(t+Y)/2,(t-Y)/2$. For each joint key the replay performs the two corresponding dictionary lookups and tests all the listed pairs for their combined cost, reciprocal evaluation, physical pins and genuine signed deletions. Both residuals after the later deletions are required to have a nonzero even and odd part. The theoretical radius test also holds on this input.

The winning key is $(87011,8230)$, independently obtained in both control groups. The shared deletion is $-X^{10}$. The two odd deletions are $-X^5$ and $-X^9$. Both use the odd donor formed from the even part of row 13, and the even donor formed from the odd part of row zero, with scale 50025 and distinct controls 55877 and 55120. The resulting native word is

$$
                f=1-X^2-X^5-X^7-X^8-X^9-X^{10}-X^{14}.
$$

The separate integer shell check counts 21,697 physical words per eight-dimensional half through grade eight, and performs 40,165 exact residue lookups. The lower nonzero grades are empty, and all 32 grade-eight words are rotations of this output. The source and span cutoffs were chosen after exploring this previously studied fixture. No general bound forces two such unequal deletion matches at the minimum. [Reproduce the complete search](../code/experiments/two_site_donor_deletions.py)
