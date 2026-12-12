# Selecting a native word from local real denominators

At degree 16, two different three-row supports in the real prime lattice recover a native minimum of squared length eight. Every common three-row support misses all 32 minima, even when the coefficients and scalar translations at the two auxiliary primes can be chosen independently. The selector obtains the two local readings from the input and checks the original native equation on each affordable physical word. [Replay](../code/experiments/tagged_real_denominators.py)

## Eliminating the unknown real translation

Let $n=2m\ge8$ be dyadic, $K=\mathbb Q(X)$ with $X^n=-1$ a primitive root, and $E=\mathbb Q(X+X^{-1})$. Write $T=\mathcal O_E$ and use the physical coefficient norm $q$ on $\mathbb Z[X]$. The native ideal $P$ is the kernel of evaluation at a root $\omega$ of order $2n$ modulo the odd prime $p$. Its real part $\mathfrak p=P\cap T$ has a computable integral basis. Put $i=X^m$, $U=X-X^{-1}$. Every integral word $F$ has a unique expression $a+Xb$ with $a,b\in T$, so $F-\bar F=Ub$. [Real affine coordinates](REAL_AFFINE_NORM_TARGET.md)

Choose an odd squarefree modulus $M$ coprime to $p$ and an integer $r$. Compute an integer $R$ by CRT so that
$$
 R\equiv r\pmod M,\qquad R\,i(\omega)\equiv1\pmod p .
$$
For $F=(1+iR)f$ the coefficient antisymmetric under conjugation, $D=F-\bar F$, satisfies $D(\omega)=2f(\omega)$. Thus $b\in\mathfrak p$ exactly when $f\in P$, since $U(\omega)\ne0$. All auxiliary calculations can use the small residue $r$ while physical energy is measured on $f$.

At each $\ell\mid M$, take a written list of lower-prime elements $d_\ell\in\mathfrak p$ whose residues are units in $T/\ell T$. The coverage condition on $f$ is that at every place at least one supplied denominator and some rational scalar $t_\ell\in\mathbb F_\ell$ satisfy
$$
                  (b+p t_\ell)d_\ell=p\pmod{\ell T}.             \tag{1}
$$
One can use different supports for $d_\ell$ at different places. CRT supplies a single integral scalar $t$ and a single lower-prime element $d$ with these residues.

Equation (1) is the difference of two translated slope readings. Indeed, set $u_0=-\omega$ using any integer lift. A free native real translation $pz$, $z\in T$, of $F+ptX$ can always be chosen so that $a+pz=u_0(b+pt)\pmod{MT}$. Translations differing by $p$ then give slopes $u_0$ and $u_0+d$ modulo $M$. Their representatives $u_0+X$ and $u_0+d+X$ are native. This proves that eliminating $z$ leaves precisely the denominator condition. The selector only needs to generate $d_\ell$. [Two translated slope equations](REAL_SLOPE_CUT_JOIN.md)

## Pricing all local choices on the physical coefficients

For a fixed $d_\ell$, compute $Y=pU/d_\ell$ modulo $\ell$. Condition (1) gives $D=Y-pt_\ell U$. In the physical basis $U=X+X^{n-1}$. The two equations at sites $1,n-1$ therefore have one free scalar, and the other antisymmetric coefficients are known. Store the key
$$
         (Y_m/2,\ Y_2,\ldots,Y_{m-1})\pmod\ell .
$$
The factor two is invertible at every auxiliary place. A matching physical key supplies $t_\ell=(Y_1-D_1)/p$. All other coefficients follow from antisymmetry, and $U$ is a unit modulo odd $\ell$ since its absolute norm is a power of two. This proves the converse to the key test. The combined key is obtained by applying CRT to each coordinate.

For the physical word $f$, the first combined digit is $F_m=f_m+r f_0\pmod M$. For $1\le j<m$ the paired digit is
$$
         F_j+F_{n-j}
          = f_j+f_{n-j}+r(f_{m-j}-f_{m+j})\pmod M.
$$
Digit $j=1$ is free. Partition the sites into $\{0,m\}$, $\{m/2,n-m/2\}$ and the four-site blocks $\{j,n-j,m-j,m+j\}$ for $1\le j<m/2$. A digit only uses its own block. Enumerate each block's integer assignments of squared energy at most $B$, grouping them by their retained digits and sorting each bucket by energy. The sum of the least energies in the addressed buckets is the exact minimum compatible physical energy before the native check. Above $B$ discard the key. Otherwise a traversal that adds the remaining minimum costs enumerates all its affordable words. Check nonvanishing and original evaluation at $\omega$ for each word. These steps find every native word through $B$ covered by (1).

For lower-basis supports of at most $k$ rows, each prime costs at most $\sum_{h=1}^k\binom mh(\ell-1)^h$ supplier trials and polynomial work per trial. With $L_\ell$ distinct local keys, the replay tests $\prod_\ell L_\ell$ combined keys. The initial block tables use at most $O(n(2\lfloor\sqrt B\rfloor+1)^4)$ assignments. Apart from table construction and polynomial arithmetic per key, the traversal costs polynomial work per affordable word. Every retained prefix has a completion by the suffix minimum test. The claimed coverage concerns the supplied lower-basis supports. A bound forcing a successful small support for arbitrary native inputs remains open.

## Strict improvement and independent control

Run `python3 experiments/tagged_real_denominators.py` with python-flint and NumPy. The fixture is $n=16$, $p=198241$, $\omega=88701$. Here $M=15$, $r=4$ and $R=2953129$. The value $i(\omega)=20486$ verifies the native CRT condition. Native LLL gives incumbent nine and determines the search bound $B=8$. The selector reduces the real prime basis, then enumerates all modular coefficients on at most three of its eight rows at each of $3,5$.

| Operation | Count |
| --- | ---: |
| Supplied unit denominators modulo 3 and 5 | 576 and 4,064 |
| Distinct normalized keys modulo 3 and 5 | 530 and 3,984 |
| Combined keys tested | 2,111,520 |
| Physical block assignments used to build the five tables | 1,925 |
| Combined keys with affordable physical words | 27,652 |
| Physical traversal nodes | 313,340 |
| Nonzero words checked at the native prime | 76,972 |
| Verified native hits | 2 |

The two hits are antipodes. The first is
$$
 (0,-1,0,-1,0,1,-1,0,1,0,1,0,1,1,0,0).
$$
For this word the supplier modulo three uses rows $3,4,8$ with coefficients $1,1,2$. The supplier modulo five uses rows $2,4,8$ with coefficients $3,4,1$. Their shared scalar can be taken as $t=5$. The replay verifies both products in (1) directly, including the actual native tag $R$.

Keeping only supports contained in a common three-row set leaves 1,844 affordable keys, 4,908 nonzero native checks and zero hits. Independent sphere enumeration excludes every nonzero energy through seven in 547 nodes. A second audit lists all 32 native minima in 1,039 nodes, then directly inverts $b+pt$ for every local scalar on every minimum and expresses each result in the real prime basis. The smallest union of a pair of successful supports has four rows. Both independent controls run after selection. [Portable verification](../code/experiments/tagged_real_denominators.py)

The fixture was selected retrospectively. It appeared as the 1,089th prime congruent to one modulo 32 in an exploratory scan above 1,000, using one primitive root per prime. The tag and support cap were subsequently tested on previously studied examples. The fixed replay derives the winning word and both support choices solely from its stated inputs.
