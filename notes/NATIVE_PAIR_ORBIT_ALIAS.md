# Exact lane-pair marginals can hide the native orientation

Let $R=\mathbb Z[\zeta]$, where $\zeta^n=-1$ and $n$ is a power of two. The native lattice is $P=\{f:f(\omega)=0\bmod p\}$. The signed rotation orbit consists of the $2n$ words $\zeta^j f$. A conductor lane is a residue class of coefficient positions modulo $d$, for $d\mid n$. The physical tests below see full signed lane vectors, with their multiplicities.

## The pair ambiguity

Suppose $f$ has at most one signed monomial of the same fixed nonzero magnitude in each lane. Encode a negative sign by adding $n$ to the exponent, so an occupied lane $j$ has an address $r_j\in\mathbb Z/(2n)$ with $r_j\equiv j\pmod d$. A rotation adds the same exponent to every address. In the orbit distribution, the count for a fixed physical pair of lanes at displacement $k$ is determined by the multiset
\[
 \{ r_{j+k}-r_j : j\text{ and }j+k\text{ occupied}\}.
\]
Here the lane subscript is modulo $d$. For each eligible source lane $j$, the possible rotations taking it to the first observed lane make the first address uniform in that lane. The difference determines the other address. Singleton counts determine the remaining cases with one or both lanes empty.

Conjugation sends $r_j$ to $-r_{-j}$ wherever defined. At displacement $k$ the new differences are $r_{-j}-r_{-j-k}$, the same multiset via the substitution $u=-j-k$. Therefore the entire signed orbits of $f$ and $\bar f$ have identical singleton and pair marginal measures. If $f\in P$ and $\bar f\notin P$, one orbit is entirely native and the other entirely foreign. Every function of at most two complete observed lanes has the same average in the two measures. The claim for an individual grade profile applies directly when every lane has one signed monomial, since that profile is rotation invariant.

At $(n,p,\omega)=(16,641,160)$ and $d=4$, let
\[
g=-1-X^5-X^7+X^{10}.
\]
Its native residual is 174. Its conjugate belongs to $P$. A direct physical audit tests all 34,144 nonzero words through squared energy four and finds 96 native words, all at four. The grade profile $(1,1,1,1)$ consists of the 32 signed rotations of $\bar g$. Each allowed pair occurs exactly once in this genuine orbit, and exactly once in the foreign orbit of $g$. Even though every allowed pair has a unique native extension, the joint join of all six exact pair supports admits 96 full tuples. The 64 foreign tuples have mutually distinct nonzero native syndromes. Exact triple shadows reduce this finite join to the 32 native words. [Independent replay](../code/experiments/native_pair_orbit_alias.py)

## One fourth-order field mark determines a signed orbit

Write $\tau(\zeta)=\zeta^{-3}$ and let $r$ be its order. For a nonzero word $f$, put
\[
 C(f)= f^3\tau(f)\in R.
\]
Multiplying $f$ by $\zeta^j$ multiplies the two factors by $\zeta^{3j}$ and $\zeta^{-3j}$, so the mark is invariant under every signed rotation. It separates signed orbits. Indeed if $C(g)=C(f)$, then $u=g/f$ satisfies $\tau(u)=u^{-3}$. Applying this $r$ times gives $u^{1-(-3)^r}=1$. The roots of unity in this dyadic cyclotomic field are precisely the powers of $\zeta$.

Suppose an input-priced physical transfer can compute the exact normalized average of the mark on a nonempty accepted source supported on a single signed orbit. The measure may be nonuniform and need only include some of that orbit. The average gives $C(f)$ directly for the unknown representative. For a transfer that prices exact marked monomial averages, expand $C(f)$ as at most $n^4$ signed terms $f_a f_b f_c f_d\zeta^{a+b+c-3d}$. These are bounded statistic queries. The transfer must enforce genuine original membership and the chosen cap or grade, including all affine filters that define its source. Projection tests or pair consistency alone do not supply such a marked average. The field value may also be given explicitly by any other exact supplier.

## On the first shell each price needs at most three positions

For $n\ge2$, define the unsigned support reading $V(f)=\sum_j f_j^2\zeta^{-2j}$. A signed rotation by $\zeta^t$ sends $V$ to $\zeta^{-2t}V$. Consider the three exact averages on one signed orbit
\[
 H=\mathbb E[f\bar f],\qquad
 A_0=\mathbb E[f^2 V(f)],\qquad
 A_1=\mathbb E[\sigma_3(f)\bar f V(f)].
\]
All three expressions inside the averages are invariant. The first uses two positions. Each term of the last two has the form $f_a f_b f_c^2$ times a known power of $\zeta$. It needs at most three positions or three lane marginal tables, despite polynomial degree four. There are at most $n^2+2n^3$ marked terms in the complete expansion.

At the first shell, $V(f)\ne0$. Indeed $\zeta^{-2}$ has minimal polynomial $X^{n/2}+1$, so $V(f)=0$ implies $f_j^2=f_{j+n/2}^2$ for every $j<n/2$. With $i=\zeta^{n/2}$ write $f=a+ib$ for the two coefficient halves. Then $a\equiv b\pmod2$ coefficientwise and
\[
 f/(1+i)=\tfrac12(a+b+i(b-a))\in R.
\]
The divisor $1+i$ is nonzero at the odd native prime. Hence this is still a native word and its energy is half that of $f$, which contradicts minimality. More generally the same nonvanishing holds for any native word indivisible by $1+i$ in $R$.

The denominator $A_0$ is now nonzero, and direct cancellation gives
\[
 C(f)=H^2\,\overline{A_1/A_0}.
\]
Thus three-lane marked access suffices to recover a first-shell orbit even where all pair marginals are ambiguous. This still assumes exact moments on the genuine input source. No arithmetic property of unconditioned pair tables supplies the third marked price. In the finite replay the three averages contract only the audited singleton, pair and triple marginals. The result agrees with an independent direct fourth-order average from each of the two orbits. The replay supplies those exact marginals by the finite audit. It does not price them on an unrestricted native instance.

For a uniform full rotation orbit, all three readings can instead come from one weighted pair Gram. Fix site zero and give each word weight $f_0^2$. Write $G_{ab}=\sum_f f_0^2 f_a f_b$ and $m=\sum_f f_0^2$. Contracting $G$ against the three character pairs $(1,-1),(1,1),(3,-1)$ and dividing by $m$ gives, respectively, $H$ and two quantities with ratio $A_1/A_0$. For the last two, the $c$-th summand of $V$ is the pivot-zero summand after rotation by $-c$. Uniform rotation invariance thus makes $A_0$ and $A_1$ proportional to their respective weighted contractions with the same factor. The first contraction gives $H$ because $f\bar f$ is constant on the orbit. Only $O(n^2)$ terms are needed, all with one fixed additional position. For a nonuniform orbit measure the ratio still applies at any site $j$ with $\mathbb E[f_j^2 f^2]\ne0$. Some site works since the sum of these denominators weighted by $\zeta^{-2j}$ is $A_0$. On the fixture the pivot weight is simply the indicator that $f_0$ is nonzero. The replay checks that the eight true and eight foreign words retained by their respective pivot have conditioned pair moments yielding the two different marks.

## Exact inversion without expanding the large power

Iteration of $\tau(f)=C(f) f^{-3}$ gives
\[
 f^{1-(-3)^r}=\prod_{j=0}^{r-1} \tau^j(C)^{(-3)^{r-1-j}}.
\]
Change signs in the exponents on both sides if necessary, giving a positive power $L=|1-(-3)^r|$. Keep the right side as a compact product. All written exponents have $O(n)$ bits. Choose a split prime $\ell$ avoiding $L N(C)$. The number of excluded primes is at most the binary length of that integer. Choose a power of two $s$ larger than this bound. The $s$ classes $1+2nj$ modulo $2ns$ are all reduced. Linnik's theorem gives a prime bounded by a fixed power of $2ns$ in each class. At least one avoids the excluded set, so scanning the split primes has polynomial cost. [Linnik bound](https://arxiv.org/abs/0906.2749)

At a split root lift $\xi\bmod\ell^N$, evaluate the product with signed binary powering. Every base is a unit. Scan the $\ell-1$ nonzero residues for matching $L$-th powers and Hensel lift every matching simple root to precision $\ell^N$. The numerical loop is over the polynomial-size auxiliary prime. The exponent $L$ and modulus $\ell^N$ enter only by their bit lengths.

For each lifted candidate $u$, run ordinary integral LLL on the dimension-$(n+1)$ lattice
\[
 \{(x,t)\in R\oplus\mathbb Z:x(\xi)=tu\pmod {\ell^N}\}.
\]
On the branch of a true $f$ with $q(f)\le B$, this contains $(f,1)$. The first reduced vector has length at most $2^n\sqrt{B+1}$ using the usual fixed LLL parameters. Hence $x-tf$ has coefficient length at most $2^n(B+1)$. It vanishes at the selected place to precision $\ell^N$. A nonzero integral field element of coefficient length $H$ has absolute norm at most $H^n$ by Parseval and arithmetic–geometric mean. Choose $\ell^N>(2^{n+2}(B+1))^n$. Then $x-tf=0$, the nonzero lattice vector has $t\ne0$, and division recovers $f$. This uses polynomial bit precision. On every branch check integral division, the original prime, energy and the exact quartic mark. The argument recovers every bounded native word with that supplied mark, since each has its own correct lift. For the fixture, the first eligible auxiliary prime is 97, with 32 roots and precision $97^{50}$. The decoder recovers all 32 native orientations and rejects the foreign mark for the original prime. [Exact inversion replay](../code/experiments/native_pair_orbit_alias.py)

## A priced extension to a few orbits

If the actual marked source has nonnegative weights $W$, price the Hermitian moment matrix $G_{ij}=\sum_f W(f)\overline{C(f)}^{\,i} C(f)^j$ for $0\le i,j\le K$. Its rank equals the smaller of $K+1$ and the number of occupied signed orbits. The proof uses positivity after the physical complex embedding and injectivity of the mark on orbits. A nonzero kernel vector of least represented degree gives the monic polynomial with exactly the occupied marks as roots. If the rank is full, the same prices certify more than $K$ occupied orbits. If the rank is deficient, recover the roots over $\mathbb Q(\zeta)$ by exact field polynomial factorization, or lift roots at a small split prime avoiding the discriminant norm and recover their bounded integer coefficients by the same norm argument. Then use the one-mark decoder. The needed marked transfer has physical degree at most $8K$. No general cost bound is known for that transfer even at the first shell.

## An exact grade needs half the moment degree

Suppose every word in the source has the same positive, known energy $B$. Define
\[
 a=f^2,\quad b=\sigma_3(f)\bar f,\quad R(f)=b/a,\quad H(f)=f\bar f.
\]
The projective mark $R$ is invariant under signed rotation. It recovers $H$ by the linear equations over the real subfield
\[
   \sigma_3(H)=R\bar R H,\qquad \operatorname{Tr}_{\mathbb Q(\zeta)/\mathbb Q}(H)=nB,
\]
where the trace identity is the coefficient Parseval formula. Any two nonzero solutions of the first equation in the real subfield differ by a rational scalar. Indeed their ratio is fixed by $\sigma_3$, which generates the real Galois group. For $n\ge4$, powers of 3 omit $-1$ modulo 8, and $v_2(3^{2^m}-1)=m+2$ for $m\ge1$, so 3 generates after quotienting by $\{\pm1\}$ modulo $2n$. The degree-two field has rational real subfield. The trace equation fixes the scalar, since an actual $H$ has positive trace. Now $C=H^2\bar R$, with the same exact decoder. Thus distinct signed orbits on the **same grade** have distinct $R$ even if no separate moment of $H$ has been measured.

Use the Hermitian Gram of the $K+1$ projective coordinates $a^{K-j} b^j$, $0\le j\le K$, on the actual source. Its complex quadratic form on $c$ is
\[
  \sum_f W(f)|a(f)|^{2K}\left|\sum_{j=0}^K c_j R(f)^j\right|^2.
\]
All occupied weights are positive after dropping zero-weight words, and $a(f)\ne0$. Hence the same rank and least-degree kernel argument lists all occupied $R$ when their number is at most $K$, and otherwise detects overflow. The unreduced entries are polynomial in the original digits of degree $4K$. Expanding the written marks uses $n^{O(K)}$ monomial prices. For $K=\log^{O(1)} n$ this is quasipolynomial if the requisite exact genuine marked prices are available. No norm or power measurements at higher degree are required to convert the ratios into the original lifts.

For a direct field-root readout choose a small split auxiliary prime avoiding the written denominator and the discriminant norm of the monic kernel polynomial. The avoidance argument above applies. Every actual ratio is integral at all places over that auxiliary prime, as a root of the monic local polynomial. In the power basis its minimal common integer denominator is therefore prime to the auxiliary prime. This also follows from invertibility of the split evaluation matrix over the unramified local integers. Each residue root lifts uniquely. A ratio has an integer presentation $x/t$ of joint coefficient length at most $T=(2n(B+1))^{2n+2}$, by Cramer's rule for multiplication by $a$ and Hadamard's determinant inequality. At one lifted root $u\bmod\ell^N$ the pair $(x,t)$ belongs to the lattice of $y-zu=0$ at the lifted place. Ordinary LLL gives a nonzero pair $(y,z)$ of length at most $2^n T$. The integral field element $ty-zx$ then has length at most $2^{n+1}T^2$ and vanishes at this place to precision $\ell^N$. Take $\ell^N>(2^{n+2}T^2)^n$ to force $ty-zx=0$ by the norm. This recovers the ratio exactly. Test the candidate polynomial, the linear trace equation and the original native word as above.

At $(n,p,\omega)=(16,641,160)$ the full first shell has 96 words in three signed orbits, including the previously tested 32-word profile. Degree-eight projective moments certify more than two orbits. Degree-twelve moments return three ratios, and the trace-normalized lifts return all 96 native words. The replay supplies its exact moments from the independent finite audit of the grade. The cost of acquiring such moments before a word is known remains open on general inputs. [Exact-grade replay](../code/experiments/exact_grade_projective_moments.py)

A rounded native transfer can acquire the moments from the input when its live states stay affordable. A recognized cyclic arithmetic structure gives a different exact transfer, including at large primes. The number of requested field quantities can also be reduced to a linear number of exact, unnormalized ratio moments. [Rounded and scalar acquisition](EXACT_PROJECTIVE_MARK_ACQUISITION.md) · [Periodic moment acquisition](PERIODIC_NATIVE_MARK_TRANSFER.md) · [Linear moment inventory](AGGREGATED_PROJECTIVE_RATIO_MOMENTS.md)
