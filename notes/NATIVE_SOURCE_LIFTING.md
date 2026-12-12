# Lifting a nonlinear family of native angular suppliers

For $P=(p,X-\omega)\subset\mathbb Z[X]/(X^n+1)$ with the coefficient norm and $n\ge16$ dyadic, the native input row $X^5-(\omega^5\bmod p)$ gives an explicit finite parameter over a field of degree $n/8$. A specified parameter decodes to at most one affordable word. When $p\le 2^{n/4+1}$ and $n$ is sufficiently large, **setting one entire coordinate to zero retains a shortest vector**. At most 25 joint values suffice for the first two coordinates, and one rotation satisfies the energy restrictions at every later tower level. The joint list cost proved here is $\exp(O(t))$ for $t$ coordinates at a linear energy cap. The total cost of finding the best original-lattice point in the retained classes is open. [Deterministic construction and winning coordinates](#selecting-full-coordinates-of-a-winning-parameter)

A native supplier can be formed from an unknown integral combination of written dense rows. The first half of an angular phase reading imposes a simultaneous dyadic test on those coefficients. After lifting only the parameters passing that test, **every remaining source choice in each surviving ball gives an exact affine supplier at the full angular precision**. The angular orbit and original-lattice algorithms can then price the entire ball together. An input matrix gives the maximum branching of the lifting procedure. A stronger Smith-form test can replace part or all of that tree by contraction.

Use the split prime $P$, physical involutions $\tau,\bar{\phantom{x}}$, first signed odd cycle $J$, operator ring $O$, its adjoint $*$, and tag $x(f)=G+D y(f)$ from the [native angular construction](NATIVE_ANGULAR_FILTERS.md). Write $d=n/4$, $D=2^s$, $k=2s+1$, $W=1-Z$, and keep its known odd compensation $q_0$. Assume $n\ge8$. All tests below retain the physical energy bound $B$ and the original prime condition on a returned word.

## The actual source map

Take written rows $v_0,v_1,\dots,v_r\in P$, arbitrary integer coefficients $z_i$, and a source scale $t\ge2$. Set $v(z)=v_0+\sum z_i v_i$, $s_v=p+2^t v$, $a_v=s_v/\bar s_v$ and $h_v=a_v/\tau(a_v)$. The dyadic denominators are units. At every stable depth $m\ge\max(k+1,t+1)$ the compensated normalized reading of $h_v^{2^{m-t-1}}$ equals the following function in $O/2^kO$:
$$
 b(z)=q_0 J\!\left(\sum_{l\ge1}\frac{(-1)^{l+1}2^{t(l-1)}}l
    \left[(v(z)/p)^l-(\bar v(z)/p)^l\right]\right).                         \tag{1}
$$
Indeed $(1-\tau)(1-\bar{\phantom{x}})\log(1+2^t v/p)=\log h_v$. The first operator doubles the odd part and kills the even part. After multiplication by $2^{m-t-1}$, exponentiating the resulting logarithm and dividing its increment by $2^m$ keeps the linear term modulo $2^k$, since $m-1\ge k$. The full normalized reading is odd and antisymmetric. Evaluation of (1) modulo $2^k$ needs only $l\le k$: $t(l-1)-v_2(l)\ge l-1$.

Use the single-supplier construction for all $z$ with $b(z)\not\equiv0\pmod2$. This is exactly the nonzero leading-vector condition for this source scale. Its possible eligible readings are the **odd scalar multiples** of $b(z)$: even multiples have $W$-valuation at least $d$, whereas a genuine normalized target has valuation $u<d$. The leading condition is decided at the first binary level and stays fixed on subsequent balls. At the matched depths $m=2c+k+1$, any $m<t+1$ makes every normalized supplier divisible by two and cannot hit. At all later depths the normalized group is stable. The positive-period lift of an angular hit can be taken large enough to meet both lower bounds on $m$. This theorem prices the indicated primitive single-supplier choices; it does not silently renormalize rows with a vanishing leading vector at a different depth.

Write $L_i=q_0J((v_i-\bar v_i)/p)$ for $0\le i\le r$. Formula (1) has the shape
$$
 b(z)=L_0+\sum z_i L_i+2^{t-1}R(z),
$$
where $R$ is a convergent series with dyadically integral coefficients, hence is 1-Lipschitz in the coefficientwise dyadic metric. For any $h\ge0$ the error of its affine Taylor expansion on $z_0+2^h w$ has valuation at least $2h$; the error in $b$ has valuation at least $2h+t-1$. This follows by the binomial expansion, including for several parameters. The exact derivative columns of $b$ at $z_0$ are
$$
 q_0J\left(\frac{v_i}{p+2^t v(z_0)}
       -\frac{\bar v_i}{p+2^t\bar v(z_0)}\right).
$$
These formulas use finite ring arithmetic with odd-unit inversion at the requested precision.

## Filtering the first half of the reading

If an eligible reading $b$ has valuation $u$, then $b/W^u=A x(f)$ modulo $W^{dk-u}$, where $A/A^*$ is a signed root. Since $x(f)\equiv G\bmod D$, it follows that
$$
 b-\lambda b^*\equiv0\pmod{W^{ds+u}},\qquad
 \lambda\in\{Z^l G/G^*:0\le l<2d\}.
$$
Here the factor $(W/W^*)^u=(-Z)^u$ has been absorbed in the signed root. An odd rational supplier multiple cancels in this test. Consequently the weaker guard $H_\lambda(b):=b-\lambda b^*\equiv0\pmod{2^s}$ suffices for pruning at **every** $u$. The stronger guard and full residual angular tests are enforced by the subsequent price. No division of a nonunit is used in the preliminary guard.

For each root, let $M_\lambda$ be the $d$ by $r$ matrix with columns $H_\lambda(L_i)$ for $1\le i\le r$, in the coefficient basis of $O$. Set $\nu_\lambda=r-\operatorname{rk}_{\mathbb F_2}(M_\lambda\bmod2)$. At a feasible residue $z\bmod2^j$ solve a binary linear system for its children $z+2^j w\bmod2^{j+1}$. Its matrix is always $M_\lambda\bmod2$, including the first level because the nonlinear coefficients are even. The right side is obtained by evaluating the actual guard. Each parent has zero or $2^{\nu_\lambda}$ feasible children. Lift through $j=s$, discarding nonprimitive source rows once their leading digit is known. Per signed root there are at most $O(1+s2^{s\nu_\lambda})$ nodes and at most $2^{s\nu_\lambda}$ surviving balls. This also works when the parameter rows have dependencies.

If $z_0$ is a surviving residue, write $b_0=b(z_0)$ and $A_0=Db(z_0)$. The Taylor bound gives the following **equality of sets** modulo $2^k$, because $2s+t-1\ge k=2s+1$:
$$
 \{\gamma b(z_0+D h): h\in\mathbb Z^r,\ \gamma\text{ odd}\}
    = b_0+2\mathbb Z b_0+D\operatorname{im} A_0.                              \tag{2}
$$
Indeed multiplication by an odd $\gamma$ permutes the possible $h$ modulo $2^k$. Conversely from a right-side representation with scalar $\gamma=1+2j$ and derivative coefficients $h'$ one may take $h\equiv\gamma^{-1}h'\pmod{2^k}$. This recovers an actual source $p+2^t v(z_0+D h)$ when a certificate requires one. Unrestricted integer coefficients are part of the hypothesis; a bounded parameter box would need its own check.

Price (2) as an affine supplier, at each possible valuation, by the [supplier orbit or inverse-congruence algorithm](ANGULAR_SUPPLIER_ORBITS.md). The exact path uses angular membership through $W^{dk-u}$ and verifies the original native vector. An affine reading accepted at a high depth has an actual source parameter by (2); that source has the stated stable group. Conversely every qualifying source passes some preliminary guard, lies in one of the retained balls, and contributes its reading there. For a nonempty angular menu the earlier-to-later lift therefore gives the same existence statement as in the angular construction. For the empty menu, test the identity composition and its actual full reading directly.

The total cost is the sum of the lifting costs and the computed prices of the surviving affine panels. Original-lattice enumeration in an inverse congruence is charged separately. A small lifting tree alone does not control the final cost. The operations are polynomial in $n,r,k,t$ and the written row, prime and metric bit lengths per node, before the stated output and panel prices. At native $B$ one has $k=O(\log(B+1))$. Residue representatives for an unrestricted parameter and an actual required row can be taken with polynomial bit length. If only the stable modular image is wanted, all $t\ge k+1$ give the linear polynomial (1) modulo $2^k$; explicitly writing a row $p+2^t v$ costs its actual bit length.

## A Smith test that skips singular low digits

One may use an odd common denominator to clear the rational dyadic matrix $M_\lambda$ and its entire guard. Integer Smith form, column changes on the parameters, and row changes on the guard give pivot entries $2^{a_i}$ times odd units. Choose $p_0\ge1$ of these pivot positions with
$$
 e=\max_{i\le p_0}a_i<s,\qquad t\ge2e+2,
$$
placing them first. Unit factors can be divided out over $\mathbb Z_2$. All changes are integral dyadic isomorphisms, and preserve the Lipschitz and Taylor divisibilities. Set $h=s-e$. Enumerate only the $r-p_0$ other parameter coordinates modulo $2^h$. For each such choice, the pivot equations have the form
$$
 2^{a_i}z_i+c_i+2^{t-1}R_i(z)\equiv0\pmod{2^s},\qquad i\le p_0 .
$$
Here $c_i$ includes the transformed affine constant; $R_i$ includes its nonlinear part. Reject a failure of $2^{a_i}\mid c_i$. After division the necessary pivot equations modulo $2^h$ express each $z_i$ as a constant minus $2^{t-1-a_i}R_i(z)$. For the fixed other coordinates this map is a strict dyadic contraction, determining the only possible pivot tuple modulo $2^h$ by at most $h$ iterations from zero. Knowing the other coordinates to that same precision suffices by the Lipschitz property. This computes a covering ball for each free tuple. The remaining rows and discarded high bits of the pivot equations can safely be tested at the panel pricing step; an invalid guard is never needed for final acceptance.

On such a ball, $2h+t-1\ge 2s+1=k$. Consequently (2) holds with $2^h$ in place of $D$ on both sides. Every reading of this slightly larger ball still comes from an actual source, whether or not it passed the particular preliminary root guess. If needed intersect with the desired root guard on the resulting affine panel. Retain only balls with a nonzero leading source vector. Per root the bound is now $2^{(r-p_0)(s-e)}$ affine panels and polynomial arithmetic per panel before its orbit or native-lattice price. In particular full column rank with the displayed Smith-exponent condition gives **one** panel even if the rank modulo two was deficient. One may choose the source scale from these input exponents in advance. The construction can still be nonlinear at full precision when $2e+2\le t<k$. When the test fails, the binary procedure remains available.

## A full subfield scalar already supplies every native tag

Put $F=K^{\langle\tau,\bar{\phantom{x}}\rangle}=\mathbb Q(X^2+X^{-2})$, of degree $d$, and $\Delta=X-X^{-1}$. The integral odd antisymmetric module is exactly $\Delta O_F$. Indeed its basis $X^{2j+1}-X^{-(2j+1)}$ for $0\le j<d$ becomes, upon division by $\Delta$, monic polynomials of degrees $j$ in $X^2+X^{-2}$. This follows from the recurrence for successive odd powers, with initial quotients $1$ and $1+X^2+X^{-2}$. Thus $J$ identifies this additive lattice with the $d$ coefficient coordinates of $O$ integrally.

Take $v=v_0+\alpha v_1$ with $v_0,v_1\in P$ and unrestricted $\alpha\in O_F$. If
$$
       \xi=\operatorname{odd}(v_1-\bar v_1)/\Delta
$$
is a dyadic unit of $O_F$, the map $\alpha\mapsto b(v_0+\alpha v_1)$ is a bijection from $O_F/2^kO_F$ to $O/2^kO$ for **every** $t\ge2$, with the full nonlinear logarithm in (1). Its linear part on increments is the odd rational scalar $q_0/p$ times $J(\Delta\xi\alpha)$, which is an integral dyadic isomorphism. The nonlinear part gains an extra factor of two in every difference. Therefore every target has a unique preimage modulo two and a unique lift at every further binary level. Such a row can be selected from any integral basis of $P$: its reduction spans $R/2R$, and the map onto $O_F/2O_F$ sending $v$ to $\operatorname{odd}(v-\bar v)/\Delta$ is surjective by the displayed basis. Composition with the binary residue-field functional on $O_F$ is nonzero on at least one of the input rows.

This gives an input-only high-dimensional source family that covers every affordable word. In any nonempty angular menu choose a sufficiently late multiple of one angle giving $u=0$; the normalized first-cycle reading of a given word is then a unit. The bijection supplies a primitive parameter producing exactly that reading. Pricing this whole family for a native word is therefore equivalent to the original bounded native search. Its coarse phase guard can in fact retain very many parameters. At the root $\lambda=G/G^*$ it contains all $G a$ with $a\in O^+=\mathbb Z_2[Z+Z^{-1}]$ modulo $D$. This real subring has $d/2$ integral coefficient-basis directions that stay independent modulo two. At least $(1-2^{-d/2})D^{d/2}$ distinct guard readings have nonzero reduction modulo two, and each is attained by a distinct source parameter modulo $D$. This count concerns source parameters and the stated guard, not the number of native minima.

For parameters from a proper subfield, a supplied integral submodule, or several dense starting rows, expand their integral basis into the $v_i$ above. The binary and Smith tests measure the surviving directions in those coordinates. The index-two construction below obtains coverage on every native input. Its original-energy optimization cost remains open.

## Choosing a proper-subfield direction with inexpensive preliminary guards

For any proper subfield $F'\subset F$, one can actually construct a native row $v_1$ for which **all** preliminary guard trees above cost quasipolynomial time at the native cap, even when $[F':\mathbb Q]$ grows linearly with $n$. Write $b=[F:F']\ge2$ and $e=[F':\mathbb Q]=d/b$. Use all $e$ integral parameters in $v_0+\alpha v_1$, $\alpha\in O_{F'}$. This statement pays for acquiring the affine panels; their final orbit or physical prices and coverage of a minimum are separate.

The additive map $a\mapsto J(\Delta a)$ from the completed physical ring $O_{F,2}$ to the completed operator ring $O_2$ preserves every dyadic uniformizer valuation. To see this, let $\mathfrak m_F$ be the physical maximal ideal. The image of $\Delta\mathfrak m_F^h$ is a $\mathbb Z_2$-lattice stable under $Z$, since $\sigma$ preserves $\mathfrak m_F$ and $\sigma(\Delta)/\Delta$ is a dyadic unit of $F$. The latter follows from $\Delta=X^{-1}(X^2-1)$ and preservation of the unique dyadic valuation. Thus the image is an ideal of $O_2=\mathbb Z_2[Z]$. Its index is $2^h$ by the preceding integral basis isomorphism, so it is exactly $W^hO_2$.

Draw $\xi$ uniformly among the units of $O_F/2O_F$ and use binary linear algebra on the basis of $P$ to lift it to the desired row $v_1$, as above. In calculating the binary guard kernel, the known odd scalar $q_0/p$ disappears and $G/G^*\equiv1\pmod2$. For a fixed nonzero parameter increment $\alpha\bmod 2O_{F'}$ with valuation $j<e$ in $F'$, the product $\xi\alpha$ is uniform on the physical valuation-$bj$ stratum modulo two. Total ramification gives the factor $b$, and multiplication by the units is transitive with equal-size fibers on that stratum. Therefore $J(\Delta\xi\alpha)$ is uniform on the corresponding operator stratum.

Set $N=d-bj$. Removing $W^{bj}$ leaves a uniform unit of the binary ring $\mathbb F_2[W]/W^N$. The zero guard test on this element has the form $v=Z^l v^*$, with the power $l$ adjusted by the adjoint of $W^{bj}$. The kernel of this binary-linear test has dimension at most $\lfloor N/2\rfloor+1$. Indeed $(1+Z^l *)(W^a)=W^a(1+Z^{l-a})$ has leading degree exactly $a+1$ whenever $0\le a\le N-2$ and $l-a$ is odd; these distinct leading degrees give at least $\lfloor(N-1)/2\rfloor$ independent images. The probability of satisfying the guard is at most $2^{2-\lceil N/2\rceil}$, using the $2^{N-1}$ units in the truncated binary ring.

There are $2^{e-j-1}$ parameter increments of valuation $j$. Including zero, the expected cardinality $2^{\nu_l}$ of one binary guard kernel therefore obeys
$$
 \mathbb E\,2^{\nu_l}\le 1+2\sum_{i=1}^{e}2^{-(b/2-1)i}.
$$
This is at most $1+2e$ for index two and at most three for index at least four. By Markov's inequality and a union bound, with probability at least one half **all** $2d$ root guards have $2^{\nu_l}\le4d(1+2e)$. Check the ranks exactly and retry as needed. The expected number of trials is at most two. The resulting written row has $\nu_l=O(\log n)$ simultaneously, giving $2^{O(s\log n)}$ lifting cost per guard even for the nonlinear supplier map. This acquisition result holds for every given native prime and root without a target word.

## Finite checks

On $n=16,p=65537,\omega=2$, the replay computes the single-supplier phase directly as a quotient of four physical ring elements, raises it to its prescribed power, and compares the resulting reading with (1). All 1,024 coefficient pairs of one affine two-row family modulo 32 agreed. For all eight signed roots, the binary correction tree gave precisely the prefixes found by direct enumeration: eight distinct balls modulo four and twelve modulo eight across the roots. Replacing (1) by its linear part changed twenty root–prefix decisions modulo eight. On every surviving ball modulo four, the replay also compared the entire set of direct odd supplier multiples modulo 32 with (2). A separate one-pivot Smith control with exponent one contracted to $z=3\bmod4$; the two exact coarse survivors were $3,7\bmod8$, and direct enumeration agreed with the predicted affine reading throughout the larger contracted ball.

For the full physical scalar at this degree, all 256 sources modulo four gave distinct direct readings. A separate planted control starts from the native word $X^5(X-2)$, of squared length five, and its genuine angular target of valuation one. The binary solver recovered all four unknown scalar coefficients at 69-bit precision. Direct supplier powering at two stable depths agreed with the target and the angular decoder recovered the original word. The target was given to this full-scalar test; it verifies inversion rather than discovery of an unknown minimum.

On $n=32,p=641,\omega=2$, the replay checked valuation preservation on every one of the 256 binary real scalars. For each of the 128 unit directions, every binary increment from the index-two and index-four subfields was tested against all sixteen root guards. The largest mean kernel cardinality over roots was $5$ at index two and $7/4$ at index four; the largest individual kernels had sizes eight and four respectively. These checks concern the cost of acquiring affine panels. Run with Python and python-flint using the [nonlinear native-source replay](../code/experiments/native_source_lifting.py).

## Covering a minimum with random affine offsets at index two

Take $[F:F']=2$, $e=[F':\mathbb Q]=d/2$, and fix **one** direction $v_1$ from the rank-certified construction. Let $\nu$ be the binary nullity of its guard for $G/G^*$, so $\nu=O(\log n)$. Use a fresh uniform $\beta\in O_F/2^kO_F$ for each offset, represented by $d$ independent uniform $k$-bit coefficients in an integral basis. Use the native family
$$
                    v=(\beta+\alpha)v_1,\qquad \alpha\in O_{F'}/2^kO_{F'} .
$$
Integral lifts of both scalars give actual rows in $P$ since $P$ is an ideal. The distribution of $\beta$ is independent of the direction and of all other offsets. The previously tested direction can be reused for every offset.

Fix **any** affordable physical word $f$ independently of the offset and its unit tag $x=G+D y(f)$. For the counting argument let $O_2^+=\mathbb Z_2[Z+Z^{-1}]$ inside $O_2$, of degree $e$. Count the parameters $\alpha$ satisfying
$$
                   b((\beta+\alpha)v_1)\in x\,(O_2^+/2^kO_2^+)^\times
                   \quad\bmod 2^k O.                                           \tag{3}
$$
For each fixed $\alpha$, the sum $\beta+\alpha$ is uniform in the full physical scalar ring. The full-scalar bijection therefore makes its reading uniform in the whole operator ring modulo $2^k$, also for the nonlinear source (1). The real subring embeds modulo $2^k$ and its unit group has $2^{ke-1}$ elements. There are $2^{ke}$ choices of $\alpha$ and $2^{kd}$ ambient readings. Thus the expected count in (3) is exactly $1/2$, without any assertion of independence between the readings at different parameters.

For **every** fixed offset this count is at most $2^{k\nu}$. Any parameter in (3) satisfies $b-\lambda_x b^*=0\bmod2^k$, where $\lambda_x=x/x^*$. Apply the binary lifting bound all the way to precision $k$ for this fixed test. Its binary matrix agrees with that of the known coarse test $G/G^*$ since $x\equiv G\bmod D$, and is independent of the affine offset. The unknown $\lambda_x$ is used only to prove the bound. Consequently (3) has a solution with probability at least $2^{-k\nu-1}$ on one random offset.

This is a guarantee for **paired Galois suppliers**, which have more admissible readings than a single source line. For a parameter satisfying (3), the reading $b=x a$ has $a\in(O_2^+/2^kO_2^+)^\times$ and is a unit. The native paired-translate construction for that very row has as its actual stabilized supplier $b O_2^+\bmod2^k$. It therefore contains $x$. For any nonempty menu of angles, a positive period of one angle can be repeated so that $u=0$, the normalized odd operator is the identity modulo $2^k$, and the depth is at least $\max(k,t+1)$. For example use an exponent divisible by $d|(O/2^kO)^\times|$ and sufficiently large. Even components then vanish. Thus a native $f$ satisfying (3) is covered by a genuine angular composition and actual native paired source rows. The argument does not require $b$ itself to be a normalized angular image of $x$, and gives no such coverage claim for the one-row program. [Real paired suppliers and compact angular periods](NATIVE_ANGULAR_FILTERS.md)

For a general source scale $t$, the paired CRT lift can be taken at modulus $2^{m_0+k}$, $m_0=\max(k+1,t+1)$. Match the product of the two conjugate source numerators divided by $p$ modulo that power and impose membership in $P$ at the odd prime. The result is $p\bmod2^t$; subtracting $p$ and dividing by $2^t$ yields a native row. This precision determines the normalized reading at depth $m_0$, and stabilization preserves it thereafter.

Taking $\lceil 2^{k\nu+1}(\log(1/\delta)+1)\rceil$ independent offsets gives coverage probability at least $1-\delta$ for any fixed minimum. Adding $n\log(2\lfloor\sqrt B\rfloor+1)$ inside the parentheses gives simultaneous coverage at that confidence for all affordable words by a union bound. At the native cap $k=O(\log(B+1))$, these budgets and the number of acquired coarse panels are quasipolynomial. Sampling costs $dk$ random bits per offset and all integral representatives have polynomial bit descriptions in the written native data and $k$. The preliminary lifting uses only the known root $G/G^*$ for this guarantee.

The degree-16 replay exhausts (3) at reduced precision $k=3$. It uses the native word $X^5(X-2)$ and the local tag $x=(2+I)+2y(f)=(2,2,1,0)\bmod8$ in operator coordinates. This precision tests coverage independently of whole-word decoding. Of all 4,096 physical offsets, 2,048 admitted a hit among their 64 index-two parameters. Each of those offsets had exactly one parameter in the real-unit orbit, giving exact mean $1/2$ and hit probability $1/2$. The binary guard nullity was one, so the theorem gives the lower bound $1/16$. The complete phase guard admitted at most two parameters per offset. [Exhaustive offset replay](../code/experiments/native_source_lifting.py)

### What remains to price after coverage

There is one congruence on the original word per retained ball for a sufficient readout test. Use the binary method through precision $s$, retaining unit $b_0=b(z_0)$ with $b_0/b_0^*\equiv G/G^*\bmod D$. Write $A_0=Db(z_0)$ and
$$
 \epsilon=\frac{(b_0/b_0^*)/(G/G^*)-1}{D}\pmod D.
$$
At precision $D^2$, the phase of some source in this ball equals that of $x(f)$ if and only if, for some integral $h$,
$$
 \frac{I(Td_y-c_y)}{T^2+1}
   \equiv \epsilon+\frac{A_0 h}{b_0}
                    -\left(\frac{A_0 h}{b_0}\right)^*
                    \pmod{D O}.                                                \tag{4}
$$
Here $y=y(f)$, $I,T,c_y,d_y$ are the angular encoding parameters. This is the square-zero expansion of the phases at $b_0$ and $G$. Formula (2) supplies the source's full Taylor image, and odd rational multiples do not change its phase. All terms in (4) except the constant are linear in $f,h$. Integer normal forms eliminate $h$, intersect with $P$, and return either an empty set or a single affine lattice of original words. Every paired-covered word obtained from (3) is included. A word found from (4) must be checked for original integrality, prime membership, nonvanishing and energy. This suffices to optimize on the coverage event; (4) alone does not certify a particular exact supplier or angular exponent tuple.

Each nonempty affine lattice in (4) has a difference lattice of index at most $D^\nu$ in $P$. Indeed the linear high-digit image on the right is in the reduction of the saturated rank-$e$ integral anti-invariant lattice $O_2^-$. Its binary rank is $e-\nu$: modulo two, multiplication by the unit $b_0$ identifies this matrix with $H_{G/G^*}L$ since $b_0/b_0^*=G/G^*\bmod2$. Hence at least $e-\nu$ of its Smith pivots are odd and the index in $O_2^-/D O_2^-$ is at most $D^\nu$. The left side is also in that anti-invariant lattice. Its preimage on the native lattice has index at most the same bound whenever the affine condition is nonempty.

Thus a quasipolynomial number of input-generated native affine windows suffices for **coverage**, with the charged probability above. The remaining expense is deciding or minimizing the original energy in their actual cosets. The index bound is an upper bound: a window may leave most of the original search intact. In particular, the coverage argument applies even to affordable physical words before their prime checks; scanning every such word would discard the main arithmetic restriction.

## An exact disjoint partition from input-selected offsets

For the native split prime one can remove random offset sampling altogether. Assume $n\ge16$, take the index-two physical subfield $F'$ above, and fix source scale $t=2$. Write $O=O_2$, $H=O_{F',2}$, $e=d/2$, and $Q=2D^2$. Choose a native direction $v_1$ with unit $\xi$ and measured nullity $\nu=O(\log n)$ for the single guard $G/G^*\bmod 2$. The preceding sampling and rank check take at most two trials in expectation. Everything after a passing direction is deterministic.

Use the physical tag
$$
                       x'=G+2D y(f)\pmod Q .
$$
Replace $Df$ by $2Df$ in the physical translate $C+L(s_0+Df)$. The multiplier $2$ is invertible at the native prime, so the translate retains exactly the original membership check. Work only at a positive angular period with residual valuation $u=0$ and normalized operator equal to the identity modulo $Q$. Such a period exists in every nonempty angle menu as above. At this period the tag has full precision. Dividing the phase increment by $2D$ leaves the old modulus $D$, sufficient for physical coefficient readout. The construction uses the actual paired Galois subgroup $bO^+\pmod Q$. [Native translate, readout and paired suppliers](NATIVE_ANGULAR_FILTERS.md)

Write $b(\beta)$ for the reading of $\beta v_1$, with $\beta$ in the full physical scalar ring $O_{F,2}$. Its bijection at every precision is constructive: solve the initial binary system and then its successive binary lifts. Choose $\beta_*$ with $b(\beta_*)=G\bmod Q$. Let $A:H\to O$ be the derivative there restricted to subfield increments. Let $\pi:O\to V=O/O^+$ be the additive quotient. It is free of rank $e$: the basis of $O^+$ consists of the constant and the disjoint coefficient pairs described above. Form the finite abelian group
$$
          C_0= V\,/\,\bigl(\pi(AH/G)+2D V\bigr).
$$
Here division by $G$ is multiplication by a known dyadic unit. The binary rank of $\pi A/G$ is at least $e-\nu$. Indeed a zero under that projection modulo two implies that $Ah/G$ is real modulo two, hence fixed by the adjoint there. Thus $Ah-(G/G^*)(Ah)^*=0\bmod2$, and the binary derivative is the matrix in the known guard. Smith form gives $C_0$ at exponent dividing $2D$ with at most $\nu$ generators. In particular $|2C_0|\le D^\nu$.

Take one $\rho\in O$ for each value $2[\pi(\rho)]\in2C_0$, using Smith representatives. Solve
$$
              b(\beta_\rho)=G(1+2D\rho)\pmod Q .
$$
The full-scalar bijection modulo $2D$ gives $\beta_\rho=\beta_*\bmod 2D$, so the integral derivative agrees with $A\bmod 2D$ at every offset. Use precisely the source parameters $\beta_\rho+Dh$, $h\in H$. The gain in the nonlinear Taylor remainder at $t=2$ gives
$$
 b(\beta_\rho+Dh)=G(1+2D\rho)+D A h\pmod{2D^2}.
$$
Dividing by $x'$, the cross term vanishes at this full modulus. The quotient belongs to $O^+\bmod Q$ exactly when
$$
              2\pi\bigl(y(f)/G-\rho\bigr)=\pi(Ah/G)\pmod{2D V}.
$$
The quotient is a unit whenever it is real, since it reduces to $1\bmod 2$. Its inverse is a real unit as well. Thus this calculation is an equivalence for the actual membership $x'\in b(\beta_\rho+Dh)O^+\bmod Q$. It uses the integral quotient by $O^+$, including the middle coefficient, so fixed points of the adjoint present only after reduction introduce no additional phases. A solution $h$ is recovered by the same Smith system and lifted to written integral subfield coordinates. It produces the native source and its paired-supplier witness.

The key of a physical word is consequently the additive value
$$
                     2[\pi(y(f)/G)]\in 2C_0.
$$
Every word matches exactly one representative. Each class is attained even after imposing the native prime if energy is unrestricted. In fact $P\to R/(2D)$ is onto by the odd index, $U$ is a unit modulo $2D$, and $w\mapsto J(w-\bar w)$ is onto by using only the first odd cycle of $w$. It follows that every native fiber is a single affine lattice of index exactly $|2C_0|$ in $P$. All offsets, class representatives, and physical congruences can be written in $\mathrm{poly}(n,\log p,\log D)D^\nu$ operations of polynomial bit cost. At the native energy cap this is quasipolynomial. For any specified physical word the key and its angular witness require only polynomial work after the direction is known.

This partitions the actual optimization problem. It proves neither that a specified key has a short native representative nor that the least energy over the partition can be computed in quasipolynomial total time. The group may be trivial. Its order does pay for using the full key in a physical-word transfer, which is one way to try a further original-energy cut. [Counting and pricing cuts within a class](FREQUENT_ORBIT_CUTS.md)

At reduced precision $D=4$, degree 16 and $p=65537$, the native direction $X-2$ gave $|C_0|=4$ and $|2C_0|=2$. The replay tested all 256 tags against all parameter residues in both classes. The predicted parameter sets agreed with every one of the 32,768 direct multiplicative tests. Discarding the highest bit admitted 3,072 additional pairs. [Disjoint-cover replay](../code/experiments/native_source_lifting.py)

### One explicit direction with unique subfield parameters

There is a deterministic input choice in every degree $n\ge16$. It gives one chart with a unique subfield parameter for each word, and permits a chosen proper class split. Take $v_1=X^5-c$, where $c=\omega^5\bmod p$. Its odd antisymmetric part is $X^5-X^{-5}$; dividing by $\Delta$ gives a dyadic unit (its residue is $5\bmod2$). The full-scalar inverse for $\beta_*$ is available with this written native row.

Identify the binary first-cycle sites with $i=5^j\bmod n$, the residue classes $1\bmod4$. In characteristic two the signed wrap disappears. For the subfield take the integral basis $1,X^{4a}+X^{-4a}$, $1\le a<e=n/8$, from the monic recurrence in $X^4+X^{-4}$. Multiplying the first basis element by $X^5-X^{-5}$ gives the singleton at $i=5$. Each other element gives the pair at $5+4a,5-4a$. Thus the entire binary derivative image consists of vectors invariant under $R(i)=10-i$ with prescribed zero at $i=5+n/2$. Its other fixed site, $i=5$, is free. The adjoint acts by $S(i)=i^{-1}$, and the desired binary guard is invariance under $S$, since $G/G^*=1\bmod2$.

Put $i=1+4z$, $z\bmod d$. The product $R S$ acts by $T(z)=2+z/(1+4z)$. Its displacement is $2\bmod4$. The formula for its differences gives $T(z+h)-T(z)=h\bmod 4h$ over the dyadic integers, and the same holds for all iterates. If $h=T^{2^j}(z)-z$, the next displacement is $2h\bmod4h$. Induction gives valuation $j+1$. Consequently the even and odd $z$ form exactly two cycles modulo $d$; both $R$ and $S$ preserve parity. The prescribed zero has $z=1+n/8$ odd. The sole nonzero invariant satisfying the guard is therefore the indicator of the even cycle. In particular $\nu=1$ for this root in every such degree.

That indicator is nonzero at $i=1$, the constant coefficient of its operator word. Dividing by $G=Z^e\bmod2$ moves this coefficient to $Z^e$, which vanishes on every reduction of $O^+$. Hence the indicator fails the integral real-subring test. The square linear map of free modules $H\to V,\ h\mapsto \pi(Ah/G)$ has zero binary kernel, so its determinant is odd. Here $C_0=0$ and only the offset $\beta_*$ is needed. For every physical word $f$ the unique $h\bmod 2D$ solves
$$
                 \pi(Ah/G)=2\pi(y(f)/G)\pmod{2D V}.
$$
In particular $h=2h'$, with $h'\bmod D$ **an additive function of the original coefficients**. Conversely a given $h'$ produces the paired supplier. Its phase decodes at most one affordable physical word, by the unit-period readout. Check the recovered word against the exact equations, the original prime and the energy cap.

This also gives explicit proper cuts. In any integral basis of $H$, restricting one coordinate of $h'$ modulo $2^a\mid D$ partitions the native lattice into $2^a$ equal-index affine branches. All residues occur before the energy cutoff by the native surjectivity above. Any number of such coordinates can be imposed, charging the product of their moduli when enumerating the branches. This is a constructive passage to degree $n/8$ at a finite modulus. The unresolved selection cost is finding a parameter whose decoded word is nonzero, satisfies the odd-prime check and attains the requested energy. Enumerating the whole parameter box would cost $D^{n/8}$.

### Selecting full coordinates of a winning parameter

The binary direction replay checks every dyadic degree from 16 through 1024. A separate full-radix test at $n=16,p=65537,\omega=2$ used $v_1=X^5-32$ and $D=2^{34}$. For the supplied word $X-2$, the computed $h'=(12341572352,11758022802)$ recovered that word by direct normalized supplier powering and phase readout at 69 bits. Increasing the first parameter by one failed real-unit membership, and a word outside $P$ failed the original prime check. [Full-precision round trip](../code/experiments/native_source_lifting.py)

Use the explicit direction above, with $M=\pi A/G:H\to V$ invertible modulo $D$, $I=Z^e$, and $e=d/2=n/8$. For a native minimum $f$, the full parameter satisfies
$$
              (T^2+1)Mh'=\pi\big((T-I)y(f)\big)\pmod D.
$$
Take the coordinates of $V$ to be the middle coefficient at $e$ and the sums of the coefficients at $j,d-j$, $1\le j<e$. These annihilate the integral real subring and form quotient coordinates. Since $T^2+1$ is odd, any $t_0$ distinct such rows give a surjection onto $(\mathbb Z/D)^{t_0}$ from the parameter space. The map is also onto on unrestricted native words, by the native surjectivity proved above. Thus each specified tuple cuts out a physical coset of exact index $D^{t_0}$.

**One predetermined coordinate.** The middle row is
$$
                  \ell(h')=T y_e(f)-y_0(f)\pmod D.
$$
The signed physical coefficients used by $y_j$ lie at sites $\pm 5^j+1+h\bmod n$, $0\le h\le3$, by the formula for $U$. Here only the sites matter, so reducing signed indices modulo $n$ is sufficient. The congruence $5^{n/8}=1+n/2\bmod n$ follows from $v_2(5^{2^a}-1)=a+2$. Thus the middle row is supported on the six sites $0,\ldots,5$ and their translates by $n/2$. Each occupied physical coefficient meets this set in at most twelve of the $n$ rotations. If $12|\operatorname{supp}(f)|<n$, one rotation makes all these sites zero. Multiplication by that power of $X$ preserves membership and energy. Consequently the **specified** class $\ell=0\bmod D$ contains a minimum. The check $12B<n$ suffices when only an upper bound $B$ on its energy is known.

For the native prime range $p\le 2^{n/4+1}$ this check succeeds at the actual minimum in every sufficiently large degree. There is a finite, input-computable energy cap. Put $k_0=\lfloor n/28\rfloor$ and $N=\lceil 2^{k_0}\binom n{k_0}/p\rceil$. Some evaluation bucket contains $m\ge N$ distinct signed ternary words of weight $k_0$. For $N>1$, the mean squared distance over distinct ordered pairs there is
$$
 \frac{2m}{m-1}\left(k_0-\left\|\frac1m\sum_{u}u\right\|^2\right)
 \le \frac{2k_0N}{N-1}.
$$
Every such difference is a nonzero native word. Hence $B_*=\lfloor2k_0 N/(N-1)\rfloor$ is a certified cap without constructing the bucket. The binomial entropy estimate gives $H_2(1/28)+1/28=0.2579991\ldots>1/4$, so $N$ grows exponentially throughout this range and $B_*/n\le1/14+o(1)<1/12$. In smaller degrees one can test the displayed finite inequality directly or use another verified cap.

**Several full coordinates in one chart.** Select any $t_0$ of the displayed quotient coordinates. A row uses at most four coefficients of $y$, each on at most eight physical sites. Compute their union $S$, of size at most $32t_0$. For any minimum of energy at most $B$, the mean local energy on $S$ over the $n$ physical rotations is $|S|q(f)/n$. Generate all integral assignments to $S$ of energy at most $\lfloor |S|B/n\rfloor$, and evaluate the selected rows on those assignments. One of the resulting tuples belongs to a rotation of a minimum. If $B=O(n)$, the list and its generation have size and time $\exp(O(t_0))\operatorname{poly}(n,\log D)$. For example, the number of assignments in $m_0$ sites through energy $E$ is at most $2^E(\sum_{a\in\mathbb Z}2^{-a^2})^{m_0}$; recursive integer enumeration costs at most a polynomial factor more. This acquires a menu of full-modulus keys even when $D$ grows with $n$.

**Compatible choices throughout the tower.** For dyadic $m\mid d$, $2\le m\le n/8$, retain the middle coordinate and the quotient rows indexed by the subgroup $(d/m)\mathbb Z/d\mathbb Z$. Precisely $m/2$ coordinates survive the pairing of $j$ with $d-j$. Negation and the shift by $e$ preserve this subgroup, so only $y_j$ in it occur. Put $q_0'=n/m\ge8$. The subgroup generated by $5^{d/m}\bmod n$ has order $m$ and is precisely the $m$ residues $1\bmod q_0'$, by the dyadic valuation formula. Therefore the relevant physical sites all lie in
$$
              S_{q_0'}=\{i\bmod n : i\bmod q_0'\in\{0,1,2,3,4,5\}\},
              \qquad |S_{q_0'}|=6m.
$$
There is **one rotation** of a minimum that simultaneously has local energy at most $\lfloor6B/q_0'\rfloor$ on every $S_{q_0'}$, for $q_0'=8,16,\ldots,n/2$. To prove this, first average over the eight translates of $S_8$. Each site occurs six times. Upon doubling a modulus $q$, the translate $r+S_q$ is the disjoint union of $r+S_{2q}$ and $r+q+S_{2q}$. Select the lighter child. Its energy is at most half that of the parent and the residue specifying its translate still agrees with the parent modulo $q$. One final signed rotation makes all selected translates the displayed unshifted sets. The algorithm can therefore impose all of these necessary local budgets on the *same* candidate, without knowing the successive lighter children of the unknown minimum.

When $12B<n$ the $m=2$ block is zero. For $n\ge32$, the $m=4$ block has energy at most one; the twelve sites already present at $m=2$ are zero. The two selected full coordinates consequently require at most 25 candidate tuples, obtained by testing zero or one signed unit on the twelve new sites. Each tuple has exact index $D^2$, with the first coordinate fixed at zero. More generally, at $m=2t_0$ the largest set has only $12t_0$ sites and the earlier budgets can all be used while listing its physical assignments. For $t_0=\operatorname{polylog} n$ the acquisition cost is quasipolynomial. The largest scales can still require exponential enumeration. The bounds price the selected coordinate tuples; the minimum search inside a retained physical coset still has to be charged. [Explicit subfield direction and finite checks](../code/experiments/native_subfield_direction.py)

For a blind finite check, run `python3 experiments/native_subfield_direction.py --sparse-key`. At degree 64 the input $p=67073$, $\omega=1266$ gave 128 minima of energy four. A join of signed sums of at most two units independently certified all energies through four, since $\|f\|_1\le q(f)$ for integral words. With $D=2^{34}$, the 25 joint assignments for the first two coordinates gave 25 distinct keys. Of 64 rotations of the recovered minimum, 16 passed the three simultaneous local energy caps $3,1,0$ at periods $8,16,32$. Those rotations occupied 13 of the 25 keys. The finite join supplies the exact comparison shell in this check. The input-derived coordinate selection uses the cap and the local positions.

A single minimizing rotation also survives an iterated sequence of physical zero-block cuts. For two blocks with coupled residues, exact interval searches can recover their shared target, and disjoint affordable progressions give a normalized initial state. The total cost on unrestricted dense supports remains open. [Repeatable cuts](SIGNED_ROOT_TRANSVERSAL.md#iterating-zero-coordinates-with-one-common-rotation-at-the-native-prime) · [Input-selected interval](NATIVE_INTERVAL_INVERSE.md#selecting-one-interval-from-the-opposite-block) · [Joint price and state preparation](NATIVE_JOINT_INTERVAL_PRICE.md)
