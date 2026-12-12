# Pricing native residue intervals with one integer displacement

Let $n$ be dyadic, $p$ prime, and $\omega$ of order $2n$ modulo $p$. On $s$ chosen physical sites $S$, write $E(u)=\sum_{i\in S}u_i\omega^i$. Given a center $g$, a nonzero scale $\kappa$, width $T\ge1$, and squared energy cap $R$, the query is
$$
 E(u)=g+\kappa t\pmod p,\qquad q(u)=\sum u_i^2\le R,\qquad |t|\le T .
$$
One exact reduction produces a certificate valid for every center. When it passes, each query recovers the sole pair or certifies emptiness in polynomial bit complexity. Only the digits $u_i$ contribute to the physical energy. The calibrated join below selects an interval directly from the opposite block.

## Exact reduction and the information in a failed test

Use the integer lattice with rows $(T e_i,[\omega^i/\kappa]_p)$ and $(0,p)$. Its points $(Tu,t)$ satisfy the homogeneous congruence. Translate by $(0,-[g/\kappa]_p)$ for a query. Every permissible pair has squared length at most $H=T^2(R+1)$. Perform exact $3/4$-LLL and compute the squared Gram–Schmidt lengths. If their minimum exceeds $4H$, nearest-plane rounding from the last coordinate fixes the sole possible lattice point in the enclosing ball, since at every step the coefficient interval has radius strictly below $1/2$. Check the separate digit-energy, displacement and prime conditions. Failure of these final checks certifies emptiness. A point query with $T=0$ uses scale one on $u$, bound $H=R$, and the check $t=0$.

If the Gram–Schmidt certificate fails, the first reduced vector gives an explicit nonzero homogeneous relation with
$$
 E(u)=\kappa t\pmod p,\qquad q(u)+t^2/T^2\le 2^{s+2}(R+1).
$$
The Lovász inequalities give this bound even if a late Gram–Schmidt length caused the failure. Record the unresolved query and retain the relation. Two such relations at the same $\kappa$, with nonzero displacements $t_1,t_2$, give the native candidate
$$
 a u_1+b u_2,\qquad a=t_2/\gcd(t_1,t_2),\quad b=-t_1/\gcd(t_1,t_2).
$$
Its energy on disjoint supports is $a^2q(u_1)+b^2q(u_2)$. Always check nonvanishing and the original energy. Equal or opposite displacements can be joined by a signed dictionary. When $\kappa=\omega^j$ and $j$ is outside both supports, $u_1-u_2-(t_1-t_2)X^j$ gives another exact native candidate, which can be inexpensive even for unequal displacements.

## Width on the split-prime test family

Take $2^{n/4}\le p<2^{1+n/4}$, $R\le n$, and $\kappa=\omega^j$ for $j\notin S$. Put $A=2^{s/2+1}\sqrt{R+1}$. A failed certificate produces the nonzero physical polynomial
$$
 F(X)=\sum_{i\in S}u_iX^i-tX^j,\quad |u_i|\le A,\quad |t|\le TA,\quad F(\omega)=0 .
$$
Its degree is less than $n$, so irreducibility gives $F(\zeta_{2n})\ne0$. Parseval and AM–GM give $|N F|\le q(F)^{n/2}$ with $q(F)\le A^2(s+T^2)$. Each exceptional prime divides this integer. Hence the number of primes for which any support, unused site or admissible root fails is at most
$$
 n{n\choose s}(2\lfloor A\rfloor+1)^s(2\lfloor TA\rfloor+1)
          \max\{1,2\log_2(A^2(s+T^2))\}.
$$
The large integer range $T$ is paid once. Outside this exceptional set the conclusion is simultaneous for all the stated choices, including choices made after inspecting the prime. There are $2^{n/4}/\operatorname{poly}(n)$ or more eligible split primes for large $n$. For $s=\lfloor c\sqrt n\rfloor$ and $T=\lfloor2^{\alpha n}\rfloor$ with fixed positive $c,\alpha$ and $\alpha+c^2/2<1/4$, the exceptional fraction is exponentially small. For $s=\lfloor n^{1/3}\rfloor$ one may take $\log_2 T=n/4-Cn^{2/3}+O(1)$ with fixed $C>1/2$, in which case the exceptional fraction is $2^{-\Omega(n^{2/3})}$. Every individual input can check its certificate directly. [Native split-prime count](RAMIFIED_BLOCK_TRANSFER.md#the-remaining-large-quotient)

## Joining two unknown residues

Take disjoint left and right physical supports, separate energy caps, and a fixed contribution from the remaining positions. To search the whole normalized residue circle at width $2T+1\le p$, visit $\lceil p/(2T+1)\rceil$ intervals. In each interval query the left inverse. A returned pair gives the actual left residue, so the total target fixes the right residue by subtraction. Use the right point inverse or another exact prescribed-residue solver, then check the assembled original word. A full-width final interval is safe if its wrapped duplicates are discarded. With certified inverses this decides the entire specified slice without either individual residue as input. If only a joint cap was given, try all nonnegative integer allocations of the variable energy. Charge support and scale acquisition, the reductions, all centers visited and opposite queries. Any extra class test from the tower can be checked on recovered words. [Minimum-preserving tower restrictions](NATIVE_SOURCE_LIFTING.md#selecting-full-coordinates-of-a-winning-parameter)

When uniqueness fails, the two intervals can also be priced jointly if sufficiently few directions remain. On each side round the consecutive suffix of Gram–Schmidt lengths exceeding twice the enclosing radius. Every permissible point then lies in one explicitly based affine lattice. Let $r_i$ be that unrounded prefix length. On the two sides use opposite centers, widths with $2T<p$, and subtract any fixed contribution in the right center. Matched displacements must sum to zero as integers. The number of checked physical words per side is at most $(2\lfloor\sqrt R\rfloor+1)^{r_i}$ at a common cap $R$: the physical projection of the affine span has dimension at most $r_i$. Select that many independent physical coordinate rows, enumerate their bounded integer values, and solve for the sole possible physical word in the projected span. Each such word determines at most one allowed displacement. Check the original affine-lattice membership and digit bounds, then hash matching displacements or solve the joint integer equation. All arithmetic has polynomial bit complexity per enumerated tuple. Thus even an uncertified interval has a complete price at small remaining rank. This bound does not provide a low-rank guarantee on general dense supports.

The standard-library replay compares 2,910 queries with exhaustive enumeration at degree eight, including 405 genuinely ambiguous cases which the certificate correctly leaves unresolved. Two searches at degree 64 use only the input $p=65537$, $\omega=13987$, the attempted caps and the enumerated supports and scales. A sweep chose $T=1024$ on a two-site chart and recovered $-1+X^6-X^{32}$ after 197 interval queries and 1,333 opposite point queries across the attempted charts. A second search joined two failed reductions with the same signed displacement 5,707 and recovered $-1+X^{32}-X^{38}$ after 347 reductions. Both words have squared length three. A word of length one cannot vanish and a length-two relation on different sites would require an exponent difference divisible by 64, by the order of $\omega$. The replay therefore certifies a global minimum on this input. It also checks unequal displacements on a separate prime. [Exact inverses, sweeps and failed-reduction joins](../code/experiments/native_interval_inverse.py)

## Selecting one interval from the opposite block

Let $U,V$ be disjoint nonempty supports, let $z$ be the fixed exterior word, and let $a=(\omega^i)_{i\in U}$, with $\ell=|U|$. Compute a nonzero integral row $w\equiv\lambda a\pmod p$ with $\lambda\ne0$. Such a row always exists. To seek a short one, reduce $p\mathbb Z^\ell+\mathbb Za$ by LLL. An explicit basis consists of the row $a/a_1\bmod p$ with first entry one, and $p e_2,\ldots,p e_\ell$. Its determinant is $p^{\ell-1}$. The first reduced vector has length at most $2^{(\ell-1)/4}p^{1-1/\ell}$, and any nonzero row of length strictly below $p$ has nonzero multiplier. The replay uses this last condition as its gate. One may otherwise use the initial row with first entry one. A larger row can make the next certificate fail.

For caps $R_U,R_V$, set
$$
 T=\left\lfloor\sqrt{R_U\|w\|^2}\right\rfloor,\qquad
 g=-E(z),\qquad \kappa=-\lambda^{-1}\pmod p .
$$
Every feasible pair $(u,v)$ satisfies the **same input-selected interval**
$$
 E(v)=g+\kappa t\pmod p,\qquad t=w\cdot u,\quad |t|\le T .
$$
This follows from the original prime check and Cauchy–Schwarz. A certified empty interval excludes the entire pair of supports at these caps. A unique affordable right pair $(v,t)$ leaves the exact integer equation $w\cdot u=t$. Conversely, every left solution of that equation within budget completes the original prime check. When testing a nonzero word, retain that requirement in the left search if $z=v=0$. Pinning a nonzero exterior coordinate ensures it automatically. A joint energy cap can be imposed on the completed pair by decreasing the left budget once $q(v)$ is known.

In one or two left coordinates this is polynomial time: test divisibility by the gcd, take a particular integral solution, and in two coordinates round along the primitive kernel vector to minimize its squared norm. In higher dimension compute the integer kernel and particular solution by normal form. Its exact real center is $t w/\|w\|^2$, leaving squared radius $R_U-t^2/\|w\|^2$ in the kernel. Nearest-plane suffix rounding and bounded physical pivots, as above, price the fiber when the remaining rank is small. Alternatively a certified point inverse at $E(u)=\lambda^{-1}t$ can settle the left side after checking the integer equality.

On the degree-64 input above, pin $+1$ at site zero and partition the remaining sites into consecutive pairs and a final singleton. Try ordered distinct blocks with cap one on each. For $U=(31,32)$ and $V=(37,38)$ reduction gave $w=(164,73)$, $\lambda=18688$, $T=179$ and $\kappa=52074$. The sole right pair yielded $t=-73$. The left equality then recovered $1-X^{32}+X^{38}$, again a proved global minimum. The ordered search made 483 block-pair queries using 16 calibrated left blocks. It returned 199 certified right exclusions, 23 further exclusions by the left equality, 260 unresolved queries, and the witness. The run used one interval per pair and reached the witness before the singleton fallback. The replay also checks the left equality solver against 1,008 exhaustive two-coordinate cases. [Calibrated join and exact replay](../code/experiments/native_interval_inverse.py)

## Lifting a failed calibrated query

A reduced basis row $w$ of length below $p$ is primitive even in $\mathbb Z^\ell$. A common divisor $d>1$ would be coprime to $p$ by the length bound. Then $w/d\bmod p$ is another multiple of $a$, so $w/d$ belongs to the carrier lattice, contradicting primitivity of its basis row. The initial row with first entry one is also primitive. Thus **every** integer displacement has a left lift.

Set $K=\{u\in\mathbb Z^\ell:w\cdot u=0\}$ and reduce a basis of $K$. Write $C_K=\tfrac14\sum_i\|b_i^*\|^2$, zero for the rank-zero kernel. A failed right reduction returns a nonzero homogeneous pair $(v,t)$ with $E(v)=-\lambda^{-1}t$. Find one integral solution of $w\cdot u=t$ by Bézout and round to the real point $t w/\|w\|^2$ within that affine lattice by nearest plane. Rounding contributes at most $C_K$ in squared distance along $K$. The resulting $(u,v)$ is a nonzero word of the original native lattice and satisfies
$$
 q(u)+q(v)\ \le\ q(v)+\frac{t^2}{\|w\|^2}+C_K .
$$
The obstruction is homogeneous even if the failed query had a nonzero center. Verify the new word against the global incumbent. It need not satisfy the failed query's pins. For a nonhomogeneous candidate one uses the same fiber with the specified exterior and includes its energy. When the left sites belong to a single degree-$m$ lower-field lane and $p^{1/m}\ge3\sqrt{R_U}$, the released prescribed-residue decoder can instead price its entire affordable left fiber in quasipolynomial time: undo the lane's known root multiplier in $\lambda^{-1}t$, decode the unique possible word, then check the unused sites and the integer equality. [Lower-field decoder and its radius](SPLIT_PRIME_DESCENT.md)

There is an explicit limitation on the uniqueness gate at the natural conductor split. If the left support contains the full set $j+dk$, $0\le k<m$, $dm=n$, put $\eta=\omega^d$. In $\mathbb Z[Y]/(Y^m+1)$ the nonzero polynomial with coefficients $w_{j+dk}$ vanishes modulo $p$ at each root of $Y^m+1$ except $\eta^{-1}$: its values there are geometric sums with ratio $\eta Y$. Its integral norm is divisible by $p^{m-1}$. Parseval and AM–GM imply $\|w\|\ge p^{1-1/m}$. Meanwhile the homogeneous right lattice always contains the nonzero vector $(0,p)$. A passing Gram–Schmidt gate forces every nonzero lattice vector to have length above $2T\sqrt{R_V+1}$. At $m=n/2$, $2^{n/4}\le p<2^{n/4+1}$ and $R_U,R_V\ge1$, the lower bound on $T=\lfloor\sqrt{R_U}\|w\|\rfloor$ contradicts this requirement for all sufficiently large $n$. Changing just the scalar multiplier cannot make the one-interval uniqueness gate solve that entire half split.

The repair replay first found $2+X^{44}$ of energy five on the same degree-64 input. It calibrated left sites $(0,j)$ and tested singleton right sites. Six left reductions and 341 right reductions sufficed. The 51 failed right reductions supplied 102 signed equations. At $j=6$, right site 32, the carrier was $(-1,255)$ and the right obstruction was $(v,t)=(-1,256)$. Minimizing on the left line gave $(-1,1)$. The assembled word $-1+X^6-X^{32}$ has energy three. [Failed-query repair replay](../code/experiments/native_interval_inverse.py)

## What a full lower-field lane lets us compute

Let $P_0\subset\mathbb Z^m$ be the complete lane's index-$p$ evaluation kernel and $D_0=pP_0^*=p\mathbb Z^m+\mathbb Za$. The signed rotation preserves both lattices and acts irreducibly, so their canonical determinant filtrations each have one slope. Their normalized determinants are $p^{1/m}$ and $p^{1-1/m}$. The released Theorem B(b) supplies independent $b_i\in P_0$ of lengths at most $M=16m p^{1/m}$ and independent rows $w_i\in D_0$ of lengths at most $M'=16m p^{1-1/m}$, at bounded-error quasipolynomial cost. Check their ranks, memberships and lengths. [Independent-vector theorem and its cost](PUBLISHED_BOUNDARY.md)

This gives a reusable exact price for every specified lane residue $r$ at radius $\sqrt R$ whenever $p^{1/m}>32m\sqrt R$. Write $w_i\equiv\lambda_i a\pmod p$ and put the independent rows in $W$. For an affordable word, $|(Wu)_i|<p/2$, so necessarily $u=W^{-1}(\operatorname{center}_p(\lambda_i r))_i$. Check integrality, cost and the original evaluation. After computing $W$ once, each residue thus costs polynomial bit time. Independence suffices for this inverse. An original lane multiplier $\omega^j$ is removed from the supplied residue first. In the stated native range one may choose a dyadic $m=\Theta(n/\log n)$ satisfying this stricter radius condition at $R\le n$ for sufficiently large $n$.

For other lane sizes one still obtains an energy bound for every exact integer displacement. If all the supplied $w_i$ have zero multiplier, reduce the original nonzero-multiplier row into their centered parallelepiped; the new row has length at most $mM'/2$ and retains its multiplier. Otherwise use a supplied row with nonzero multiplier. Divide its coordinates by their gcd, which is coprime to $p$. This gives a primitive carrier $w$ of length at most $\max(1,m/2)M'$. Form $c_i=w\cdot b_i/p\in\mathbb Z$, with $|c_i|\le C=\|w\|M/p=O(m^3)$. Some $c_j\ne0$. The $m-1$ independent vectors $c_j b_i-c_i b_j$ for $i\ne j$ belong to $\ker_{\mathbb Z}w$ and have lengths at most $2CM$. Starting from a Bézout lift and rounding with this sublattice gives squared excess at most $(m-1)C^2 M^2=O(m^9p^{2/m})$ over $t^2/\|w\|^2$, for every integer $t$.

The simultaneous width bound earlier uses $\kappa=\omega^j$ on an unused site. It gives no success guarantee for the calibrated scale. On dense supports one must still bound the cost of the surviving projected search or show that an obstruction yields a word below the incumbent. The number of support choices also enters a complete search.

When independent rows determine the affordable words on the blocks, one can price their joint modular rounding cells and prepare a state on the surviving targets. [Joint interval price and exact normalization](NATIVE_JOINT_INTERVAL_PRICE.md)
