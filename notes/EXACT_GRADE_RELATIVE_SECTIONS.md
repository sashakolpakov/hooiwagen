# What the relative moment section retains at an exact grade

There are native first-shell inputs on which the integral relative-power module has **no proper canonical prefix at the energy threshold**, yet an independent pair of physical child words has exponentially small probability of meeting the native target. The construction below works at fixed child grades and with separate small residue filters. It uses signed *integer combinations* to compute what the section contains. Those combinations are not sampling probabilities. [Relative-power section and canonical test](RELATIVE_TARGET_FORMS.md) · [Exact signed-measure replay](../code/experiments/exact_grade_relative_sections.py)

## The state and the result

Write \(n=2m\), \(F=\mathbb Q(\eta)\) with \(\eta=\zeta^2\), \(O=\mathbb Z[\eta]\), and \(x=a+\zeta b\). Here \(n\) is dyadic and \(m\ge2\). Let \(h_i\) be the centered lift of \(\omega^i\bmod p\) for a primitive \(2n\)-th root, and \(h(x)=\sum h_i x_i\). Fix exact child grades \(E,F_0\), attainable left and right raw-score classes modulo \(k\ge1\), and an integer target \(T\) compatible with the two classes. The domain consists of the Cartesian product of the two graded, residue-restricted children. Use the integral rows
\[
 \big((h(x)-T)(a^i b^j)_{i+j\le d},\,u_d(a,b)\big),\qquad
 u_d(a,b)=(b^d,ab^{d-1},\ldots,a^d).
\]
Let \(M_d\subseteq O^{d+1}\) be the \(O\)-closure of the payloads in the integral zero-residual section. The theorem uses exactly these residuals and unmodified centered coefficients.

The construction needs \(d\) disjoint four-site groups of the kind described below. Without a residue filter it suffices that \(E\ge2d+1,\ F_0\ge2d\), with four spare locations in each half for filling the grades. With a filter, convenient sufficient bounds are
\[
 m\ge100(k^3+d+10),\qquad
 \min(E,F_0)\ge k^7+2dk^2+3k^4 .
\]
For the groups obtained, let \(I_j\) be the integer index computed below. If \(B=E+F_0\), the largest normalized determinant in the canonical filtration, with coordinate weights \(\binom di\), satisfies
\[
 \lambda_{\rm last}(M_d)\ \le\
 C_0(4k)^d d!\ \Big(\prod_{j=1}^d I_j\Big)^{1/m}.                 \tag{1}
\]
One can use \(C_0=2\) without a residue filter and \(C_0=4k^2\) for the general construction. In particular the filtration through \(B^{d/2}\) retains the entire module whenever (1) is at most that threshold.

## Four physical sites and a finite index

In a group, use consecutive coefficient positions from the even child and consecutive positions from the odd child. Their images in \(F^2\) are \(u e_1,\eta u e_1,v e_2,\eta v e_2\), with \(u,v\) units. Denote the corresponding nonzero integer scores by \(h_1,h_2,h_3,h_4\), and require \(h_2/h_1\ne h_4/h_3\). Divide the four \(h_i\) by their common gcd, obtaining \(g_i\). Let \(V\) be the image in \(F^2\) of the integer kernel of this four-entry row. The quotient \(O^2/OV\) is cyclic as an \(O\)-module. Indeed, a Bézout combination of the four physical columns with score 1 gives a generator \(t\), and their four images in the quotient are \(g_i t\). The first and third physical columns already generate \(O^2\) over \(O\).

Write \(J=\operatorname{Ann}_O(t)\). In \(O/J\) one has \(g_1\eta=g_2\) and \(g_3\eta=g_4\), so the nonzero integer \(\Delta=g_1g_4-g_2g_3\) vanishes there. Put \(v_0=\gcd(g_1,g_3)\). All four \(g_i\) are multiples of \(v_0\) in this finite ring, so the integer Bézout combination for 1 makes \(v_0\) invertible. Its inverse lies in the prime subring because \(v_0\) is coprime to the characteristic. A Bézout combination of the two equations shows \(v_0\eta\) is in the prime subring as well. Therefore \(O/J\) is generated additively by 1. This proves
\[
       J O^2\subseteq OV,\qquad
       I=[O^2:OV]=N J\mid |\Delta|\le 2((p-1)/2)^2 .
\]
The unit quotient case has \(I=1\). All indices can be computed by ordinary HNF.

## Exact-grade polarization

First take \(k=1\). On the four sites of each group put independent signs, each with magnitude one. Given any integer direction \(v\) of zero score on those four sites, take a signed integer measure of total mass zero on the sign cube with first moment \(4v\) and all second moments zero. For the \(i\)-th unit direction take a sign vector \(s\) whose \(i\)-th entry is \(+1\), and let \(s'\) flip that entry. The measure
\[
    \delta_s-\delta_{-s}-\delta_{s'}+\delta_{-s'}
\]
has the asserted moments for that direction. Take integer linear combinations for general \(v\). Reserve physical site 0, whose score is 1, outside the groups. Four squares on unused sites of each half fill the remaining energy after spending \(2d+1\) on the left and \(2d\) on the right. Keep the fillers fixed. On the reserved signs \(+1,-1\) use the weights \(1+T-h_{\rm fill},1-T+h_{\rm fill}\). This background measure has total mass 2 and first score moment \(2T\).

For \(k>1\), first choose a small base on each half in its given raw-score class and with energy congruent to the given grade modulo \(k^2\). Each attainable state has a representative on fewer than \(k^3\) sites of energy at most \(k^7\). To see this, reduce the digits of any representative modulo \(k^2\) to absolute value at most \(k^2\). Their contributions live in the abelian group \(\mathbb Z/k\times\mathbb Z/k^2\). Among \(k^3\) or more remaining terms, two partial sums coincide, so a nonempty subsequence can be deleted. Iterate. An input-only dynamic program over those group states can instead store one least-support representative with least energy among ties, using the bounded digit alphabet.

Choose the groups off both base supports and off site 0. Put magnitude \(k\) on each exchange site, making its score zero modulo \(k\) and its energy zero modulo \(k^2\). At site 0, which may already occur in the base, replace its value \(u_0\) by \(u_0\pm k^2\). These variants preserve its two modular contributions. Its energy increases by at most \(3k^4\). Fill the remaining nonnegative multiples of \(k^2\) by four squares times \(k\) on unused sites in each half. For each variant average both global signs of its fillers with equal integer weight, so their first moments vanish. Write \(h_0\) for the raw score of the original two bases. Weight the two variants by \(k^2+(T-h_0)\) and \(k^2-(T-h_0)\), respectively. Including both filler signs gives background mass \(C_0=4k^2\) and first score moment \(C_0 T\). Every record is in the stated grades and residue classes. Repeated records simply add their coefficients.

Take the product of this background and one signed measure on each group, whose physical first moment is now \(4k v_j\). In a field monomial expansion, every group must receive at least one linear factor for a term to survive. If a group receives two, its second moments kill the term. Every residual has at most \(d+1\) linear factors. A score factor assigned to a group as its only factor vanishes since \(h(v_j)=0\). In the remaining possibility there is exactly one physical factor per group and the score is on the background, where the mean of \(h-T\) is zero. Thus the residual vanishes identically. In the degree-\(d\) payload precisely one factor per group survives. Its value is \(C_0(4k)^d\) times the mixed \(d\)-th derivative of \(u_d\) along \(v_1,\ldots,v_d\), using the convention that the derivative of \(z^d\) is \(d!\).

This derivative is separately \(O\)-linear in its arguments. In the \(O\)-closed section all arguments can therefore range independently over their \(OV_j\). Put \(i\) arguments on the first coordinate axis and \(d-i\) on the second. Only payload coordinate \(i\) survives, giving the coordinate ideal
\[
      C_0(4k)^d i!(d-i)!\prod_j J_j .
\]
Their orthogonal direct sum is a full sublattice of \(M_d\). Each ideal in the normalized trace metric is semistable by irreducibility of the scalar rotation. In the weighted metric its scalar slope is multiplied by \(\sqrt{\binom di}\). The resulting factorial factor is \(d!/\sqrt{\binom di}\le d!\). The largest slope of a full overlattice is no larger than that of its sublattice: project the sublattice into the last canonical quotient and compare the covolumes of the two full lattices there. This proves (1). For diagonal weights \(\binom di s^i t^{d-i}\), multiply (1) by \(\max(s,t)^{d/2}\) and compare to \((sE+tF_0)^{d/2}\). Conditioning on an additional correlation profile can remove rows used in the proof.

## Obtaining the groups and handling failure

For fixed \(c>0\), take primitive roots at primes \(p\equiv1\bmod 2n\) in \([Q,2Q)\), with \(Q=2^{cn}\). Except for \(O(Q^{2/5}\operatorname{poly}(n))\) primes, every rational lift \(A/D\equiv\omega^2\bmod p\) in lowest terms has height greater than \(p^{1/5}\). There are \(O(Q^{2/5})\) smaller candidates over the whole interval. Each has \(p\mid N(A-D\eta)\ne0\), and its norm has \(O(n^2)\) bits. There are \(\gg Q/n^2\) primes in the progression for fixed \(c\). [Prime-counting estimate](RAMIFIED_BLOCK_TRANSFER.md#the-remaining-large-quotient)

Along either half, all consecutive score ratios lift \(\omega^2\). A run of \(L\) consecutive occurrences of the same rational \(A/D\) forces both \(|A|^L\) and \(|D|^L\) to be at most \((p-1)/2\), by cancelling coprime factors at the endpoints. On the stated primes a given ratio cannot occupy five consecutive edges. At least \(\lfloor(m-1)/5\rfloor\) edges in the odd path therefore differ from any specified ratio. Mark the two base supports, site 0, and four filler sites per half unavailable. Greedily choose an unused even edge and an unused odd edge of different ratio, removing their sites. Each unavailable site bars at most two edges. The displayed size bound on \(m\) leaves enough choices for all \(d\) groups.

Their indices satisfy \(I_j^{1/m}\le 2^{4c+O(1/m)}\). For \(d,k=\operatorname{polylog}(n)\) and \(B=\Theta(n)\), the right side of (1) is smaller than \(B^{d/2}\) for large \(n\). In particular the true-target section has full canonical prefix whenever the selected child grades meet the bounds above. The signed measures are an algebraic inclusion certificate. Their support sizes are at most a constant to the power \(d\), and direction syzygies and coefficients have polynomial bit length in the input and \(d,\log k\).

On individual inputs one can simply run the edge selection. If the procedure stops for lack of an unfamiliar odd ratio while \(m\gg k^3+d+1\), only \(O(k^3+d+1)\) odd edges are blocked, and all other odd edges have one ratio. This supplies an actual run of length \(L=\Omega(m/(k^3+d+1))\). Its reduced ratio gives the native word \(D X^2-A\) of energy at most \(2p^{2/L}\). When this bound is polylogarithmic, exhaustive search up to it prices the true minimum in quasipolynomial time. A small child energy \(e\) separately permits listing all its words in \((2n+1)^{O(e)}\) time, giving explicit complementary affine targets. The cost of solving those targets is additional.

## Physical mass on the first shell

Put \(B=\mu\), the true positive minimum. For a fixed magnitude profile \((|x_i|)_i\), at most two sign assignments are native. Otherwise for two assignments \(f,g\) differing on a nonempty proper subset of their common support, \((f-g)/2\) is an integral native vector of positive squared length below \(\mu\). Division by two in the congruence is valid because \(p\) is odd.

On a native sign assignment with support \(s\), group its nonzero sites by half and by **signed** contribution \(h_i f_i\bmod k\). There are at most \(2k\) classes. Form disjoint batches of size \(2k\) inside each class, dropping fewer than \(4k^2\) sites. Flipping exactly \(k\) signs in any batch preserves the two raw classes and grades. Each batch supplies at least \(2^k\) distinct choices. Thus every contributing magnitude profile supplies at least \(2^{(s-4k^2)/2}\) physical words in the same marginal state and at most two native sign words. Zero sites generate no sign choices. The profiles are disjoint. For the uniform distribution over the product of the two fixed-grade, residue-restricted **physical word** sets, the probability of the given nonzero native match, including a specified raw multiple \(T\) of \(p\), is at most \(2^{1-(s_{\min}-4k^2)/2}\). Here \(s_{\min}\) is the smallest support of a native contributor. This is the probability before testing the exact raw equality. It does not describe a distribution already conditioned on that equality or a sampler uniform on distinct scores.

For the manuscript's interval \(c=1/4\), almost every prime has \(\mu=\Theta(n)\) and every minimum has total support at least \(\delta n\) for some absolute \(\delta>0\). The latter follows by counting all sparse words at the known cap \(B\le n/4+1\) and excluding the prime divisors of their nonzero field norms. More explicitly, on any given \(j\) sites and at cap \(Cn\) for fixed \(C\), exponential weighting at \(\lambda=j/(Cn)\) bounds the count by \([e(1+\sqrt{\pi Cn/j})]^j\); multiply by \(\binom nj\) and sum through \(j\le\delta n\). The exponent divided by \(n\) tends to zero with \(\delta\). This gives exponential rarity on every occupied first-shell state with polylogarithmic \(k\). Bound (1) on that interval still needs its assumptions on the individual child grades.

There are also native inputs on which every shortest word has **both** child grades large. For example take \(c=8\). The \(\{0,\ldots,256\}^n\) coefficient cube has more than \(p\) points for large \(n\), so a collision gives \(\mu\le Cn\) with \(C=2^{16}\). In one full half the number of points through \(Cn\) is at most
\[
       e^{n/4}\big(1+\sqrt{4\pi C}\big)^{n/2}<2^{5.5n}
\]
by exponential weighting at \(1/(4C)\). On the other half the preceding sparse-support estimate gives at most \(2^n\) words if \(\delta>0\) is sufficiently small. Each nonzero word excludes only \(O(\log n)\) test primes by its field norm bound \((Cn)^{n/2}\). Counting both orientations excludes \(o(Q/n^2)\) primes. At every other prime and every primitive root, every nonzero native word through \(Cn\) has at least \(\delta n\) sites in each half. In particular \(\mu=\Theta(n)\), and all occupied exact first-shell states satisfy both the full-filtration and exponential-rarity conclusions for polylogarithmic \(k,d\). The construction concerns the stated moment section and marginal sampling rule. It gives no complexity lower bound for target selection by other methods.

## Polynomial weights on the same physical grade and residue classes

Fix an occupied magnitude profile and a sign word \(x\) in its specified child residue classes. Write \(\mathcal C\) for **all** sign words of that profile in those classes, and \(s\) for its support size. For any complex polynomial \(P\) in the physical digits of total degree at most \(L\), consider
\[
                  |P(x)|^2\ \le\ \kappa\sum_{y\in\mathcal C}|P(y)|^2.       \tag{2}
\]
The coefficients may depend on the prime, the target, the profile and the chosen field embedding. The estimates below hold at every \(x\in\mathcal C\). In particular they apply to every scalar projection of a fitted polynomial response; the degree includes any score factor.

Put \(k'=k/\gcd(k,2)\). Within either half, flipping a subset of signs preserves its score modulo \(k\) whenever the signed contributions on that subset sum to zero modulo \(k'\). Among any \(k'\) nonzero sites a nonempty subsequence has this property by partial sums in \(\mathbb Z/k'\). Repeated removal supplies \(b\ge\lfloor s_{\rm left}/k'\rfloor+\lfloor s_{\rm right}/k'\rfloor\) disjoint nonempty blocks. Flipping these blocks independently gives \(2^b\) distinct words through \(x\) in \(\mathcal C\). Each physical digit is affine in its one block sign or constant. The restriction of \(P\) has Walsh degree at most \(L\), so Parseval and Cauchy–Schwarz give (2) with \(\kappa=2^{-b}\sum_{j=0}^{\min(L,b)}\binom bj\).

**A synchronized slice bound.** Group the sites by half and by their signed contribution \(h_i x_i\bmod k'\), giving at most \(2k'\) classes. Partition each class into blocks of size \(M=8k'(L+1)\) and leave the remaining sites fixed. If there are \(h\) blocks, \(hM\ge(s-2k'M)_+\). For an integer \(0\le t\le M\), flip a uniformly chosen \(t\)-subset of each block, independently across blocks, and call the expected value \(Q(t)\). This is the restriction of a single polynomial in \(t\) of degree at most \(L\). Indeed each digit is affine in its flip indicator. Multilinearize using that the indicators are binary. A monomial asking for \(r\) distinct flips in one block has expectation \((t)_r/(M)_r\), with falling factorials. Expectations multiply across blocks and the total degree is at most \(L\). In particular \(Q(0)=P(x)\).

For \(j=0,\ldots,L\) take \(t_j=k'[3(L+1)+j]\). Each slice lies entirely in \(\mathcal C\), since each block flips a multiple of \(k'\) equal contributions. It has \(\binom M{t_j}^{h}\ge 2^{3hM/8}\) equally likely words: \(3M/8\le t_j\le M/2\) and choosing one site from each of \(t_j\) disjoint pairs gives \(2^{t_j}\) subsets. For \(L\ge1\) the sum of the absolute Lagrange interpolation coefficients at zero is at most
\[
       (4L+3)^L\sum_{j=0}^L\frac1{j!(L-j)!}
          \le (14e)^L<40^L .
\]
Here the node spacing \(k'\) cancels and \(L!\ge(L/e)^L\). Jensen's inequality bounds \(|Q(t_j)|^2\) by the squared mass of \(P\) on \(\mathcal C\) divided by the slice size. Interpolating \(Q(0)\) proves (2) with
\[
         \kappa\ \le\ \min\!\left(1,\,
          40^{2L}\,2^{-\frac38(s-16k'^2(L+1))_+}\right).
\]
The same expression applies for \(L=0\) using the single node. No independence between the different interpolation slices is required.

A refinement uses all \(g\le2k'\) classes directly. For their sizes \(m_i\), choose an integer \(R\ge1\) and set \(a_i=k'\lfloor m_i/[2k'(R+L)]\rfloor\). At \(t=R,\ldots,R+L\), flip exactly \(a_i t\) sites in class \(i\). The same polynomial-expectation proof applies with \((a_it)_r/(m_i)_r\). Its value at zero is again \(P(x)\). Every slice has at least
\[
       \prod_i\frac{2^{2a_i t}}{m_i+1}
       \ \ge\ \frac{2^{sR/(R+L)-2g k'R}}{(s+1)^g}
\]
words, since \(a_it\le m_i/2\) and the largest coefficient of \((1+X)^{2a_it}\) is at least \(2^{2a_it}/(2a_it+1)\). The interpolation coefficients have absolute sum at most \([2(R+L)]^L/L!\). This proves (2) with
\[
       \kappa\ \le\ \min\!\left(1,\,
           \left(\frac{[2(R+L)]^L}{L!}\right)^2
           (s+1)^g\,2^{-sR/(R+L)+2g k'R}\right).
\]
For \(L\ge1\), taking \(R=\lceil\sqrt{sL}/(2k')\rceil\) gives
\(\log_2\kappa\le-s+O(k'\sqrt{sL}+k'^2+(k'+L)\log(s+L+2))\). At linear support with polylogarithmic \(k,L\), the result is \(2^{-s+o(s)}\).

**Consequences at the first shell.** For a profile containing a native minimum, at most two sign words are native. Its squared-polynomial-weighted native fraction is at most \(2\kappa\), whenever its total weight is positive. Sum over profiles using the largest bound among contributors. Positive mixtures of these polynomial weights obey the same estimate.

There is also an inverse-metric consequence. At one embedding let \(G\) be the Gram of a polynomial payload after least-squares subtraction of features vanishing at the target. For each choice of scalar payload coefficients \(\ell\) and residual coefficients, (2) bounds the squared target reading \(|\ell^\dagger u(x)|^2\) by \(\kappa\) times the total squared error over the marginal domain containing \(\mathcal C\). Minimizing over the residual coefficients gives \(u(x)u(x)^\dagger\preceq\kappa G\). Hence the inverse-metric squared length is at most \(\kappa\) at every embedding where the Gram is positive definite. This gives an explicit target radius for the canonical test. Obtaining a proper section still depends on the computed module and metric. A desired lower support bound \(s_0\) can be enforced by separately checking all supports smaller than \(s_0\) at cost \((n(2\lfloor\sqrt B\rfloor+1))^{O(s_0)}\operatorname{poly}(\log p)\).

At \(B=\mu\) the estimate survives some deletions. In a true magnitude profile any two different sign words of equal score modulo \(p\) differ on every support site, since otherwise their half-difference would be a shorter nonzero native word. They must therefore be antipodes, and their common residue must be zero. Removing rows at \(C\) distinct residues of the original prime removes at most \(C+1\) words in this profile, or at most \(C\) if zero is excluded. Apply (2) separately to each removed word. For every \(P\), the surviving squared mass is at least \(1-(C+1)\kappa\) times the original profile mass. When this is positive and the target survives, (2) and the refitted Gram test hold with \(\kappa/[1-(C+1)\kappa]\). This counts distinct prime residues occupied by the deletions. An interval specified by two endpoints may occupy many such residues. Conditioning on the exact raw target or on arbitrary extra correlations can remove the interpolation slices and requires a separate bound.

## Finite check

The replay uses \(n=32,\ p=193,\ \omega=11\), raw target \(193\), exact grades \(45,28\), and left/right classes \(1,0\bmod 2\). The two four-site groups have normalized determinants 1,737 and 3,281. Independent integer HNF gives quotient index 193 in both groups. All 400 signed records have the required two grades and residue classes. Their sum cancels every residual for \(d=2\), and its nonzero payload agrees in every coefficient with the predicted polarized vector. This fixture checks the exact signed identity and group indices. The first-shell rarity and slope comparisons above are asymptotic statements. [Executable check](../code/experiments/exact_grade_relative_sections.py)
