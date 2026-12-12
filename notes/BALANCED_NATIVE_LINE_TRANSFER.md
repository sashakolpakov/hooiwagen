# Exact child transfer for two nonmonomial native halves

At $n=64,p=92801,\omega=77597$, a bare rank-two binary form can reach a genuine minimum whose two halves both have squared energy two. No auxiliary prime or generator of a half ideal is supplied. The initial metric comes from a finite family of radial polynomials. Once a line is reached, its actual determinant pays for the rest of the tower. The coarse child estimates for unfiltered unitary phases require a monomial on one side and miss this case. [Parent and child determinant bounds](DIAGONAL_HALF_IDEALS.md)

## The native index on a winning line

Let $F=\mathbb Q(Y)$ of power-of-two degree $m$ and $Y^m=-1$. For $f=(a,b)$ write the original word $a(X^2)+Xb(X^2)$ and impose $a(\theta)+\omega b(\theta)=0$, with $\theta=\omega^2\bmod p$. For integral ideals $A,C\subseteq O_F$ containing the two components, define $J_0=\{s\in F:sa\in A,\ sb\in C\}$, and let $J\subseteq J_0$ also impose the native equation on $(sa,sb)$.

If $f$ is a mixed shortest word in the original physical coefficient metric, both component residues are nonzero. If one vanished, the other would vanish too and either pure word would be nonzero native of smaller original energy. Thus $a,b$ are units locally at the specified lower prime, and all $s\in J_0$ are integral there. The equation for $f$ is preserved by every such $s$. Consequently **$J=J_0$ on every winning mixed line**. In particular, computing index $p$ on a candidate line rules it out for this purpose. It cannot be counted as an inherited index gain.

For bare ideals put $I=(a,b)$. Then $J=I^{-1}$. If the invariant auxiliary metric is the mean of a field-valued Hermitian form $h$, its exact line determinant and target ratio are
$$
 g(M\cap Ff)=\frac{N(h(f,f))^{1/m}}{(NI)^{2/m}},\qquad
 \frac{Q(f)}{g(M\cap Ff)}
 = (NI)^{2/m}
    \frac{\operatorname{mean}_\sigma h_\sigma(f,f)}
         {\big(\prod_\sigma h_\sigma(f,f)\big)^{1/m}} .
$$
For any already acquired line, HNF gives its actual lattice and weighted Gram, with no need for an affordable basis word. One integral scalar projection also realizes its exact determinant: choose any nonzero written direction $z$, take $\ell(x)=d\,h(z,x)$ with $h$ linear in its second input, and clear coefficient denominators by $d$. For $x=sz$, pointwise Cauchy–Schwarz is an equality. The image of the actual parameter ideal is $d\,h(z,z)J_z$. Endowing that image with embedding weight $1/(d^2h_\sigma(z,z))$ makes the projection isometric on the line.

During the algorithm, first use threshold $c g(M)$ for the root form, with fixed rational $c<\sqrt e$. At each line returned by factoring, use the smaller of the root threshold and $c g(M\cap V)$ as the new weighted budget, with consistent integer scaling/flooring. Rank-one semistability pays all its descendants. Minimize original energy at the terminal lattices. Every attempted line is priced, including failures. Thus an expensive first cut cannot be repaired by a later projection, while a false coarse child bound can be replaced by the line determinant once that first cut succeeds. [Binary form and rank-one recursion](BINARY_FORM_DESCENT.md)

## Generating the metrics

For $1\le t,j<m$ odd set $P_t(Z)=(1-Z)(1+Z^t)/(1+Z)$. This is an integral polynomial. Start with $P_t(Y)$ divided by its coefficient $\ell_1$ norm. Its absolute value at each embedding is at most one. Iterate $u\mapsto u(3-u\bar u)/2$ to bring its embedding magnitudes toward one, retaining their phases. To keep a fixed bit bound in this calculation, take $K=2^{21}$ and replace each exact coefficient $x$ by $\operatorname{trunc}(Kx)/(K+m)$ initially and after each of 24 steps. Truncation changes the unscaled embedded sum by less than $m/K$ before multiplication by $K/(K+m)$. The exact cubic maps the complex unit disk into itself, so the rounded output has absolute value at most one in every embedding. Signed coefficient permutations commute with this rounding. For the written rounded result $u_t$ try
$$
        D=Y^k\sigma_j(u_t),\qquad \sigma_j(Y)=Y^j,\quad 0\le k<2m .
$$
Every metric is generated from this same family with no word or matching pair as input. The family was found by studying reciprocal polynomials on this previously examined instance; it was then run in full. Its numerical choices do not imply general native coverage.

Take $c=206/125$ and
$$
 h_D(a,b)=a\bar a+b\bar b-\tfrac45(\bar a D b+a\bar D\bar b),\qquad
 Q_D(a,b)=m^{-1}\operatorname{Tr}h_D(a,b).
$$
The trace correlation is the constant coefficient of $\bar a D b$. Since $|D_\sigma|\le1$, the embedding determinants $1-(4/5)^2|D_\sigma|^2$ are at least $9/25$, so the bare parent has $g(M)\ge(3/5)p^{1/m}$. This certified lower bound suffices for all root tests here. Also $Q_D\ge q(a-(4/5)Db)+(9/25)q(b)$.

## A complete finite price

In the first genuinely balanced grade $q(a)=q(b)=2$. Every right binomial is equivalent by common signed rotation to $b=1+Y^l$, $1\le l<m$. The code tries all $m-1$ choices, the entire radial menu and all $2m$ relative rotations. For an unrotated multiplier $u$ and fixed $b$, put $v=ub$. A left binomial with sites $i<h$ is in the root threshold iff its signed sum of $v_i,v_h$ exceeds or equals the threshold obtained from
$$
             4-\tfrac85\langle a,v\rangle\le c\,\tfrac35p^{1/m}.
$$
The threshold exceeds $\sqrt2$ on this input, while every $|v_i|\le\sqrt2$, so both signs are forced. All comparisons use integer powers and the common denominator of $v$. A relative lag rotates every qualifying left binomial. The code looks up the required $\theta^k$ from the actual native check **after** the word passes this energy test. This prices all lags at once and bypasses a table of $p$ residues.

The full run evaluated 256 radial directions, 7,936 unrotated balls and 3,936,256 two-site choices. The root energy test admitted 640 before native compatibility was checked. Four native matches occurred, and the actual weighted determinant certified all four. They give two distinct normalized physical minima. The first match in the written order is
$$
 (t,j,k,l)=(7,29,44,11),\qquad f=X+X^{23}-X^{40}+X^{52}.
$$
Here $a=-Y^{20}+Y^{26}$ and $b=1+Y^{11}$. Both residues are units at the native prime. The norm of the common ideal is two: both binomials vanish at the unique dyadic prime, with norms four and two respectively. Because binomial exponents are powers-of-two conductors, no odd primes divide either norm. The weighted energy is exactly $921549/655370$; the parent lower bound is $0.8578024274\ldots$. An integer resultant computing $N(h_D(f,f))$ gives actual child $g=1.1314995951\ldots$. The code verifies both strict/compliant threshold comparisons by exact powers. The child ratio is approximately $1.243$. An independent full native-shell audit excludes all 341,504 nonzero physical words below grade four and finds 128 minima at four, each split $2+2$.

The classical replay prices every chart on this complete grade and certifies the physical outputs without any known candidate pair. The theoretical binary-form method uses the same acquired metrics on the full native lattice, charging every line returned by the root form; that quantum subroutine was not run in the finite replay. Grade four is sparse even though both components are nonmonomial. No coverage result for linear-energy native minima follows. [Full radial search, exact resultants and independent shell audit](../code/experiments/balanced_native_line.py)

## A held-out miss and one more conductor level

After fixing the degree-64 family above, we chose the next four primes $p\equiv1\bmod128$ above 92801 and the least positive primitive 128th root for each. Every independent shell audit excluded the same 341,504 nonzero words through grade three. At level zero each input had 640 affordable signed pairs; none matched its native check.

| Prime | Root | All grade-four words | Balanced grade-four words | Level-zero native matches |
|---:|---:|---:|---:|---:|
| 94849 | 287 | 384 | 128 | 0 |
| 95233 | 2498 | 384 | 0 | 0 |
| 95617 | 387 | 128 | 0 | 0 |
| 95873 | 4647 | 0 | 0 | 0 |

The first of those inputs is a genuine miss on a nonempty balanced shortest shell. Examining its binomial gaps motivated the extension
$$
 R_{s,t}(Z)=\frac{(1-Z^{2^s})(1+Z^t)}{1+Z^{2^s}},
       \qquad 0\le s<\log_2m,\quad Z=Y^j,\quad t,j\ {\rm odd}.
$$
Level $s=0$ is the original family. With $u=Z^{2^s}$, the identity
$$
 R_{s,t}(Z)=u^{-1}\frac{(1-u^2)(1+Z^t)}{|1+u|^2}
$$
shows that, up to a signed root shift and a totally positive factor, its phase is the phase of a product of two binomials. The first gap changes from $2j$ to $2^{s+1}j$ as the conductor parameter increases; the other exponent $tj$ stays odd. This identity explains a change of phases in the known menu without requiring the two physical words as inputs. The actual rounding and both determinant thresholds are still checked. For $2^s<m$, the finite alternating series $\sum_{i=0}^{m/2^s-1}(-Z^{2^s})^i$ is exactly $2/(1+Z^{2^s})$. It gives a polynomial-size integral numerator for the same radial algorithm.

On $p=94849,\omega=287$, the complete $s=1$ search examined the same 256 directions, 7,936 unrotated balls, and 3,936,256 signed two-site comparisons as level zero. This time 512 pairs passed the root energy threshold, eight passed the native check, and all eight passed the exact saturated-line comparison. They yielded two distinct normalized minima. The first was
$$
 (t,j,k,l)=(5,29,15,17),\qquad f=X-X^{12}+X^{35}-X^{52}.
$$
Its auxiliary energy is exactly $910359/655370$. Its parent determinant lower bound is $0.8583877753\ldots$, its actual mixed-line determinant is $1.0788978940\ldots$, and its common ideal has norm two. The code verifies both inequalities by integer powers and compares the recovered words to the independently enumerated shell. This second result is a recovery developed after seeing the held-out failure. It does not establish that trying every level reaches a minimum on every input. [Six full chart searches and shell controls](../code/experiments/balanced_native_line.py)

## What averaging determinant certificates can pay

Let the original lattice have integer dimension \(D\) and Gram \(G\). For each positive proxy form \(Q_i\) on its rational space let \(\overline Q_i\) denote the average of its rotated forms under a finite group of original isometries. Suppose \(w_i\ge0\) and \(\sum_i w_i\overline Q_i\preceq G\). For full-rank search sublattices \(M_i\subseteq L\) of index \(d_i\), their squared normalized determinants satisfy
\[
    \sum_i w_i d_i^{-2/D} g_{Q_i}(M_i)\le g_G(L).
\]
Indeed, in an original integral basis the summand before weighting, divided by \(g_G(L)\), is \(\det(G^{-1} Q_i)^{1/D}\). This is at most \(\operatorname{tr}(G^{-1}Q_i)/D\) by arithmetic–geometric mean. The trace is unchanged on rotation. The weighted PSD inequality finishes the proof.

Consequently a coverage certificate of the form \(\mu(L)\le c\sum_i w_i g_{Q_i}(M_i)\) needs some \(d_i\ge[\mu(L)/(c g_G(L))]^{D/2}\). This necessity holds even if target membership in the sublattices is supplied for free. At ratio proportional to \(D\) it requires \(\exp((D/2)\log D-O(D))\) index. An actual child's larger determinant can pay for recursion after that line is reached. This full-dimensional averaging rule therefore supplies no uniform root guarantee on the dense native family. A rule using exact proxy minima or a target-specific bound on an orbit has a different hypothesis. [Algebraically selected lines and completion of a named partial word](PROJECTIVE_CM_PHASE_CUTS.md)
