# Testing many Galois differences with one translated phase

One native translation packs a short word into a modular norm or phase reading. Its norm determines the word after an arbitrary unknown unitary group-ring operator. Its phase determines the word after an operator whose quotient by its adjoint is a signed root of unity. This second family includes compositions of Galois differences along arbitrarily many directions. One finite abelian group calculation checks whether any tuple of nonnegative angular exponents actually realizes a recovered candidate.

For a panel of $r$ independent native suppliers the time is $(B+1)^{O(r+1)}$ times a polynomial in degree and written input size. Trying all such subsets of an $n$-row basis adds at most $n^r$. Exact SVP follows when a covered word attains the original minimum.

## Encoding a bounded integer word

Let $n\ge8$ be dyadic, $d=n/4$, $R=\mathbb Z[X]/(X^n+1)$, and $P=(p,X-\omega)$ with $p$ an odd prime and $\omega$ of order $2n$. The physical cap $B\ge1$ bounds the sum of squares of the integer coefficients. Write $\bar X=X^{-1}$ and $\sigma X=X^5$. The odd physical indices form two disjoint signed cycles $e_h=\sigma^h X$ and $\bar e_h$ for $0\le h<d$, with $e_d=-e_0$. Write $J$ for the map reading the coefficients on the first signed cycle as the coefficients of $1,Z,\ldots,Z^{d-1}$ in $O=\mathbb Z[Z]/(Z^d+1)$. It discards the even coordinates. On odd conjugation-antisymmetric vectors the other cycle is determined. The map takes $\sigma$ to multiplication by $Z$. The adjoint $Z^*=Z^{-1}$ in $O$ acts on operator coordinates.

Take the least power of two $t>4\sqrt B$ and put

$$
 U=\sum_{h=0}^3(-t)^h X^{-1-h},\qquad y(f)=J(Uf-\overline{Uf}),\qquad
 Y=2\lfloor\sqrt B\rfloor(1+t+t^2+t^3).
$$

Each integer coefficient of $y(f)$ has absolute value at most $Y$. Center modulo $t$, subtract and divide by $-t$ four times to get its digits. At digit $h$ the first cycle gives the odd part of $X^{-1-h}f-X^{1+h}\bar f$ by antisymmetry. Each digit coefficient has absolute value at most $2\sqrt B<t/2$. At $h=0,2$ these full odd vectors give two linear equations in $f_{\rm even},\bar f_{\rm even}$ with determinant $X^{-2}-X^2\ne0$. The equations at $h=1,3$ give $f_{\rm odd},\bar f_{\rm odd}$ with the same determinant. This recovers $f$ by field arithmetic. The finite multiplier $U$ makes the bound on the integer $y(f)$ valid at every higher precision. [Odd cycle calculation](NATIVE_PHASE_DEPTHS.md)

## One operator norm or phase

Put $I=Z^{d/2}$, so $I^2=-1$ and $I^*=-I$. Take the least powers of two $T>4Y$ and $D=2^s>4(T+1)Y$. Define

$$
 G=T+I,\qquad x=G+D y(f),\qquad k=2s+1.
$$

Both $G$ and $x$ are dyadic units. For $c_y=y+y^*$ and $d_y=(y-y^*)/I$ the coefficient bounds are $2Y$. Modulo $D^2$ the two identities are

$$
 xx^*=T^2+1+D(Tc_y+d_y),\qquad
 \frac{x/x^*}{G/G^*}=1+D\frac{I(Td_y-c_y)}{T^2+1}.
$$

Test divisibility of the indicated difference by $D$ and divide. After removing the known unit in the second formula, center modulo $D$ to recover the packed integer vector since $2(T+1)Y<D/2$. Center its coefficients modulo $T$ to get the lower digit with its indicated sign, and divide out $T$ for the upper digit. Check all digit bounds. Then $y=(c_y+I d_y)/2$ and the physical readout above recovers $f$.

If a written unit $b=A x$ modulo $D^2$ has a unitary multiplier, $bb^*=xx^*$. Conversely equality after reconstructing $x$ gives the admissible multiplier $A=b/x$. For the projectively real condition $A/A^*\in\langle Z\rangle$, try the $2d$ root adjustments to $b/b^*$ for $x/x^*$. Signs are included since $Z^d=-1$. At most one passes $x/x^*\equiv G/G^*\pmod D$ since distinct roots differ by an element of $(1-Z)$-valuation at most $d$, and $4\mid D$. Recheck the reconstructed $x$ and original native word. A narrower family of operators needs its own acceptance test.

## One native center and the same suppliers at every depth

The physical multiplier $U$ reduces to $X^{-1}$ modulo two. Its nonzero absolute field norm $N_U$ is odd. Put $q_0=pN_U$ and $C=q_0/U\in pR$, integral by the adjugate formula. This fixed native center is a dyadic unit. Its bit height is polynomial since $\log N_U\le n\log(1+t+t^2+t^3)$. If $G=\sum g_h Z^h$, take $w=\sum g_h e_h$, so $J(w-\bar w)=G$. Compute $s_0\in P$ satisfying $Us_0\equiv w\pmod{2^kR}$ by modular inversion and a constant correction by a multiple of $2^k$ at the odd prime.

For any integer $c\ge0$ set

$$
 L=2^{c+k+1},\quad m=2c+k+1,\quad F=C+L(s_0+D f),\quad z=F/\bar F,\quad z_0=C/\bar C .
$$

Then $F\in P$ if and only if $f\in P$ since $C,s_0\in P$ and $LD$ is invertible at $p$. Work modulo $2^{m+k}=L^2/2$. Square-zero multiplication gives

$$
 z/z_0=1+Lq_0^{-1}\big(U(s_0+D f)-\overline{U(s_0+D f)}\big).
$$

The first-cycle reading of the parenthesis modulo $2^k$ is precisely $x$. Compensate $q_0^{-1}$ by multiplying every normalized supplier by the odd scalar $q_0$, which preserves every additive supplier subgroup. Using the relative phase accounts for the action of $\sigma$ on $z_0$.

A native panel can start with any integral basis $v_i$ of $P$. For $\tau X=-X$ form $a_i=(p+4v_i)/(p+4\bar v_i)$ and $h_i=a_i/\tau(a_i)$. Select $r$ suppliers whose vectors $(h_i-1)/8\bmod2$ are independent on the first odd cycle. Choices of every rank through $d$ exist because the basis spans $R/2R$. At $m\ge k+1$ the part of $H=\langle h_i\rangle$ congruent to one modulo $2^m$, normalized by subtracting one and dividing by $2^m$, is the same additive subgroup modulo $2^k$ at every $c$. Its even coordinates vanish and its odd vectors are conjugation-antisymmetric. Indeed independence gives common binary divisibility $v_2(\prod h_i^{l_i}-1)=3+\min_{l_i\ne0}v_2(l_i)$ for nonzero exponent tuples. Its deep part is generated by the $h_i^{2^{m-3}}$. Squaring replaces a normalized generator $b_m$ by $b_m+2^{m-1}b_m^2$, already identical modulo $2^k$. Writing $a_i^{2^{m-3}}=1+2^{m-1}A_i$ gives $b_m\equiv(A_i)_{\rm odd}$ and $\bar A_i\equiv-A_i\pmod{2^k}$. [Independent native suppliers](NATIVE_PHASE_DEPTHS.md)

Let $S\subset O/2^kO$ be this group's first-cycle readings multiplied by $q_0$. Compute it at $m=k+1$ once and enumerate its at most $2^{kr}$ elements. Another inventory having the same depth and support properties can be substituted. Those properties will be used to pass from early to late hits.

## Arbitrary nonnegative angular compositions

Choose a nonempty set of angles $1\le a<2d$ and put $\mathcal D_a(v)=v/\sigma^a(v)$. Given exponents $l_a\ge0$, apply the composition of the maps $\mathcal D_a^{l_a}$ to $z/z_0$. They commute. On square-zero increments the resulting additive operator is the product $\prod_a(1-\sigma^a)^{l_a}$. The angle range excludes $\sigma^a=1$, which would make a test vacuous after a single application.

Work in the dyadic completion of $O$ with uniformizer $W=1-Z$, binary residue field, and $(2)=(W^d)$. Define

$$
 v_a=2^{v_2(a)},\quad T_a=(1-Z^a)/W^{v_a},\quad V=W^d/2,\quad
 E=\sum_a v_al_a=cd+u,\quad 0\le u<d .
$$

Both $T_a$ and $V$ are units: $Z^a$ has order $2d/v_a$, hence $1-Z^a$ has valuation $v_a$, including $Z^a=-1$. For example, factor $1-Z^{2^b}$ into $1-Z$ and the factors $1+Z^{2^i}$ for $i<b$; alternatively use the total ramification of the smaller dyadic cyclotomic field generated by $Z^a$. On a shorter negative cycle of length $d'\le d/2$ each factor either vanishes or has uniformizer valuation $v_a$ in that cycle's ring, where $(2)=(1-Z)^{d'}$. If none vanish, the product on that cycle is divisible by $2^{\lfloor E/d'\rfloor}$. The fixed coordinates vanish when at least one difference is applied. For the empty composition $E=c=0$ and no scalar division is needed. [Lengths of all signed cycles](NATIVE_PHASE_DEPTHS.md)

Thus the increment of the physical relative phase after composition is divisible by $L2^c=2^m$ in every coordinate. After division by $2^m$ and compensation by $q_0$, its odd reading is

$$
             b=W^u V^c\prod_a T_a^{l_a}\,x\pmod {2^kO}.                     \tag{1}
$$

When $c\ge k$ every normalized even coordinate vanishes, since $\lfloor E/d'\rfloor\ge2c$ on the surviving shorter cycles. Membership of the full reading in the original source group then amounts exactly to $b\in S$.

For each enumerated $b\in S$ discard zero and valuations at least $d$. A true reading has valuation exactly $u$, since $x$ is a unit. Compute $b'=b/W^u$ **modulo $W^{dk-u}$**. This determines a unit modulo $2^{k-1}=D^2$ since $u<d$. The quotients of $V,T_a$ by their adjoints are signed roots: $(1-Z^a)/(1-Z^{-a})=-Z^a$, and dividing by a power of $W$ contributes another signed root. Thus the phase readout of $b'$ using the root adjustments supplies every possible $x\bmod D^2$ needed to recover $f$. Verify its integrality, nonzero status, prime congruence and physical cap. Recompute $x$ exactly from the recovered integer word before the remaining angular test.

## Exact acceptance and a compact depth witness

Use $U'=(O/W^{dk-u}O)^\times$ to test

$$
     \sum_a v_a l_a-dc=u,\qquad V^c\prod_a T_a^{l_a}=b'/x\quad\text{in }U'.               \tag{2}
$$

This uses the exact residual modulus and a shared carry $c$. A presentation of $U'$ uses $1+W^h$ for $1\le h<dk-u$. Successively divide by a generator to clear each leading binary digit. Expressing each squared generator in later digits gives triangular relations of determinant $2^{dk-u-1}=|U'|$, hence a complete presentation. Sift the units in (2) in this same basis. Smith or Hermite normal form solves the resulting integral system, including its first, exact integer equation, initially allowing all integer exponents.

Every integer solution gives a solution with all $l_a\ge0$ and $c\ge k$. Set $N=d|U'|$. Adding $N$ to one $l_a$ and $v_a N/d$ to $c$ preserves both equations. Add positive periods to each negative exponent separately, then to any allowed angle until the quotient is at least $k$. The period has polynomial bit length. At that depth the even components vanish, so the result satisfies the full test in $H$. Source exponents can also be represented compactly: express $q_0^{-1}b$ in the normalized supplier basis and multiply its coefficients symbolically by $2^{m-3}$. Verification uses (2) and the original coefficient word; it need not expand a depth-sized modulus.

**Projective supplier enumeration.** One can avoid scanning the odd rational multiples of a reading. Independence of the normalized suppliers modulo two makes the map from $(\mathbb Z/2^k)^r$ injective modulo $2^k$. A reading with valuation $u<d$ has at least one odd supplier coefficient. Normalize the first odd coordinate to one, ranging directly over the even preceding coordinates and all later coordinates. For $r\ge1$ this leaves exactly $(2^{kr}-2^{(k-1)r})/2^{k-1}$ representatives before the valuation test. The phase of $b'$ and the unique root adjustment remain the same throughout each class. In (2) allow the right side an additional factor $(-1)^h5^g$ with free integer exponents. These generate the odd rational units modulo $2^k$, since $v_2(5^{2^a}-1)=a+2$. The system now verifies that an actual odd multiple of $b$ works. Use that multiple in the compact source witness. With one supplier the procedure tests just one projective class at every angular composition combined and costs polynomial time in the bit length of $B$ for $n\ge8$. With no suppliers the normalized group contains only zero, which cannot equal (1).

Conversely a hit at any depth supplies an enumerated $b$ and an integer solution of (2), since (1) still holds on the odd sites at an early hit. Increasing that solution to a late depth retains this odd reading, kills any even coordinates, and uses the same $S$. Thus a hit exists at some depth if and only if a hit exists with $c\ge k$ for these sources. This includes a qualifying early identity composition. The full vectors at the two depths may differ. If there are no allowed angles, only the identity composition exists; check its full physical reading against $H$ directly at $c=0$.

Since $2^k=2D^2=(B+1)^{O(1)}$, the number of supplier readings gives the claimed running time. All finite group systems use $O(dk)$ uniformizer digits. For $n=4$ the operator cycle is scalar and its adjoint is the identity. Direct enumeration of the at most $(2\lfloor\sqrt B\rfloor+1)^4$ physical words gives the candidates in this fixed dimension. If angular membership there is desired use $G=1$ and a dyadic outer multiplier $D\ge2$, so $x$ is odd; equations (1) and (2) apply with $d=1$. On general inputs the procedure finds a least covered native word or certifies emptiness for the specified panel. Unrestricted quasipolynomial optimization still requires minimum coverage by an affordable panel.

## A high-rank panel from paired Galois translates

Choose one native supplier $h$ whose compensated stabilized odd reading $g$ is a unit in the dyadic completion $O_2$. Such a row is available in every integral basis: the binary first-cycle readings span $O/2O$ and evaluation at $Z=1$ is a nonzero binary functional. Form $h$ and the $d/2-1$ products $(\sigma^a h)(\sigma^{-a}h)$ for $1\le a<d/2$. Deep normalized readings add under multiplication and commute with $\sigma$. Thus their stabilized readings are $g$ and $(Z^a+Z^{-a})g$.

These products can also be realized by native rows of the original form. Write $s_1=p+4v$ for the source of $h$. For the product indexed by $a$, use CRT to choose $s'$ in $P$ with
$$
 s'\equiv (\sigma^a s_1)(\sigma^{-a}s_1)/p\pmod{2^{2k+1}R}.
$$
The denominator is odd. This gives $s'\equiv p\pmod{4R}$ and $v'=(s'-p)/4\in P$. The phase obtained from $p+4v'$ agrees with the product modulo $2^{2k+1}R$, since the real factor $p$ cancels. This precision determines its leading digit and its full normalized reading at $m=k+1$. Stabilization then gives the same reading at all required levels. The CRT step retains the original odd prime even though $\sigma$ can move $P$.

Put $O_2^+=\mathbb Z_2[Z+Z^{-1}]$. The elements $1$ and $Z^a+Z^{-a}$ for $1\le a<d/2$ form an integral basis of this real subring, by the monic recurrence in $Z+Z^{-1}$. Their reductions are independent inside $O/2O$: the paired terms occupy disjoint positions. Multiplication by $g$ preserves independence. The actual stabilized supplier is therefore the image of $gO_2^+$ in $O/2^kO$, of additive rank $d/2$.

There is only **one candidate word to decode** from that whole panel. The real uniformizer $\eta=2-Z-Z^{-1}=-Z^{-1}W^2$ has $W$-valuation two. Every eligible reading is $g\eta^v s'$ with a real local unit $s'$ and $0\le 2v<d$. After division by $W^{2v}$ its phase is the phase of $g$ times a signed root. All these adjustments are already in the one-tag phase test, and at most one passes the coarse tag guard. For exact acceptance, try each $u=2v$ in (2). Use $b'=g(-Z^{-1})^v$ and allow multiplication of the right side by arbitrary real units. Their image at residual precision $W^{dk-u}$ is generated by $1+\eta^j$ for $1\le j<\lceil(dk-u)/2\rceil$, by the binary digit filtration of the real ring. The extra columns in the same integer system account for all real unit multiples, and every accepted one gives an element of the stated supplier. The cost is polynomial in the written input and $\log(B+1)$ despite the panel's growing additive rank. Minimum coverage remains a condition on the selected source. More general additive panels have an input-computable number of unit orbits and an alternative cost based on congruences in the original lattice. [Counting supplier orbits](ANGULAR_SUPPLIER_ORBITS.md)

## Finite checks

At cap five the input-only single-supplier search returned no word on $n=16,p=65537,\omega=2$ or $n=32,p=641,\omega=2$, using angles three and four. It exhausted the projective classes of each eligible systematic or LLL row separately: eight systematic and fourteen LLL rows in degree 16, and twenty-one systematic and thirty-one LLL rows in degree 32. The word $X-2$ is native of squared length five in both cases. Thus these are actual coverage failures for the tested single-row panels. The paired-translate panel above has a different acceptance group.

In separate positive controls, $X-2$ and its rotation $X^{d+1}(X-2)$ supplied known native targets. In each degree ten direct physical phase computations recovered the planted words, including late-depth compositions, and two unitary norm readings returned their planted words. The exact exponent test rejected ten incompatible rational multipliers and eight perturbations in residual angular digits per degree. Degree 16 also checked all 256 residues of the degree-four operator ring modulo four against explicit forward angular states. These controls exercise reconstruction and acceptance; the positive readings were constructed from the targets. Run with Python and python-flint using the [native angular replay](../code/experiments/native_angular_filters.py). The [supplier orbit replay](../code/experiments/angular_supplier_orbits.py) separately compares the orbit traversal and angular windows with exhaustive finite-ring results.

An explicit native source now gives a parameter over the degree-$n/8$ subfield. On the split-prime test family, one full coordinate can be fixed at zero while retaining a minimum. Joint local energy bounds preserve the same rotation throughout the tower. [Source construction and target selection](NATIVE_SOURCE_LIFTING.md#selecting-full-coordinates-of-a-winning-parameter)
