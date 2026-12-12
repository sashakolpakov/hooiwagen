# Acquiring one native phase from an affine source family

A supplied affine source pencil can be searched without bounding its unknown parameter or enumerating its binary digits. The construction lists low-precision normalized logarithms, with possible extra candidates. Combining it with the odd-position decoder finds an original shortest word whenever a word of that length is covered by one source in the pencil. The same source may supply arbitrarily many written Galois filters; their coefficients remain coupled to that one source.

The result is conditional on this minimum coverage. Neither the acquisition theorem nor the finite replay proves that a small input-generated family covers a minimum on every native ideal.

## The source and its projective normalization

Let $n\ge8$ be dyadic,
$R=\mathbb Z[X]/(X^n+1)$,
$P=(p,X-\omega)$, and
$q(f)=\sum_i f_i^2$,
where $p$ is odd and $\omega$ has order $2n$ modulo $p$.
Write $R_2=R\otimes\mathbb Z_2$,
$\bar X=X^{-1}$,
$\tau X=-X$, and $\sigma X=X^5$.
Supply $v_0,v_1\in P$ and consider
$v(T)=v_0+Tv_1$, $T\in\mathbb Z_2$.
Every finite parameter residue has an integral representative giving a native row. More general written affine dyadic data can also be realized at any finite precision by CRT with the odd native check.

Set

$$
 h(v)=
 \frac{(p+4v)(p+4\tau\bar v)}
      {(p+4\bar v)(p+4\tau v)}
       =1+\frac{F(v)}{D(v)}.                                      \tag{1}
$$

Here $D=(p+4\bar v)(p+4\tau v)$ is a dyadic unit, and the physical coordinates of $F,D$ are polynomials of degree at most two in $T$. Expanding the difference of the two products shows $F\in8R_2$. Moreover $\bar h=\tau h=h^{-1}$. Therefore $\log h$ is exactly odd and conjugation-antisymmetric.

Ignore parameters with $F=0$, for which $h=1$. At any other parameter let
$c=\min_i v_2(F_i)\ge3$.
Since $D$ is a unit and the first logarithm term has smaller valuation than its tail,
$v_2(\log h)=c$.
Choose a physical coordinate $j$ with $v_2(F_j)=c$. The vector

$$
                         a=\frac{\log h}{F_j}                       \tag{2}
$$

is integral and rationally primitive: some coefficient is odd. It generates the same saturated $\mathbb Z_2$-line as $\log h$. Rational primitivity does not assert that $a$ is a unit at the ramified prime.

For any requested precision $b\ge1$ use the rational map

$$
 \Psi_j(T)=
 \sum_{\ell=1}^{b+1}
       \frac{(-1)^{\ell+1}F(T)^\ell}
            {\ell F_j(T)D(T)^\ell}.                                \tag{3}
$$

On the external parameter domain
$F_j\ne0$ and $v_2(F_j)=\min_i v_2(F_i)$,
every term is integral, and $\Psi_j\equiv a\bmod2^b$.
Indeed a normalized omitted term has valuation at least
$c(\ell-1)-v_2(\ell)\ge3(\ell-1)-v_2(\ell)$.
Thus the truncation is uniform even when $c$ is arbitrarily large.

Expand the field coordinates of (3) as rational functions over $\mathbb Q$. After a common denominator, their numerator and denominator degrees are
$\Delta=O(n(b+1))$.
For example, inversion of $D$ uses its adjugate and its field norm, of degrees at most $2(n-1)$ and $2n$ in the parameters. All coefficient heights have polynomial bit length in the written input, $n$ and $b$ before the digit indicators are expanded.

There are at most $n$ pivot charts; skip any identically zero $F_j$. The algorithm need not decide their parameter domains: it constructs a superset of their integral output residues. It subsequently discards directions that are not primitive, odd and conjugation-antisymmetric. Every genuine normalized direction survives.

## A DVR basis of actual prefix indicators

The following procedure applies to any rational map
$y_i(T)=P_i(T)/Q_i(T)$, $1\le i\le N$,
on an externally specified domain where the denominators are nonzero and all $y_i$ belong to $\mathbb Z_2$. The domain is not enumerated or queried by the procedure.

For $y\in\mathbb Z_2$, its binary digit at position $s$ is

$$
                         \binom{y}{2^s}\pmod2.                      \tag{4}
$$

For nonnegative integers this is Lucas' identity; continuity gives the identity on $\mathbb Z_2$. For a digit prescribed to be one use this binomial, and for zero use one minus this binomial. Their product over a prefix is integral on the external domain. Exactly one prefix indicator is odd at any admissible parameter.

Write every indicator at the same prefix length with a **common** integer-polynomial denominator. If $m=2^s$, the numerator for a one digit is
$\prod_{\ell=0}^{m-1}(P_i-\ell Q_i)$
and its denominator is $m!Q_i^m$; the zero digit uses denominator minus numerator. No separate cancellation for different prefixes is needed.

Start with the empty indicator. Extend each retained prefix by both digits and retain a basis, selected from these actual prefixes, of the numerator module over

$$
                 \mathbb Z_{(2)}=\{u/v\in\mathbb Q: v\text{ odd}\}.
$$

Such a basis has at most the dimension of the coefficient-vector space. To compute one, choose any rational row basis and an invertible coordinate minor. Express every candidate row in that basis. If a coefficient has negative $2$-valuation, replace the corresponding basis row by that candidate. The valuation of the nonzero integer basis minor strictly decreases. It is nonnegative and initially bounded by the written coefficient heights, so polynomially many exact rational operations suffice. At termination every candidate is a $\mathbb Z_{(2)}$-combination of the retained original rows.

This coefficient ring is essential. At an admissible parameter, divide the polynomial relation by the common denominator. All resulting indicator values are integral. If the actual prefix were discarded, its odd value would be a $\mathbb Z_2$-combination of even retained values, a contradiction. Induction proves that **every actual output word is retained**. Extra words can occur. An ordinary $\mathbb Q$-basis has no such parity guarantee.

Through $b$ bits of $N$ coordinates the common numerator degree is at most

$$
                   R_{\rm deg}=N\Delta(2^b-1).                      \tag{5}
$$

For one parameter, at most $R_{\rm deg}+1$ prefixes are retained. For $k$ affine source parameters the same proof uses multivariate coefficient vectors and at most

$$
                \binom{k+N\Delta(2^b-1)}{k}                         \tag{6}
$$

prefixes. Integer-polynomial multiplication, factorial coefficients and the determinant exchanges have polynomial bit cost in this bound, $2^b$, and the written input. Applied to (3), acquisition costs
$(n(b+1)2^b)^{O(k)}\operatorname{poly}(S)$.
At $b=O(\log(n(B+1)))$ this is $(n(B+1))^{O(k)}\operatorname{poly}(S)$.
There is no dependence on the height of the unknown parameters or on $c$.

The [DVR prefix replay](../code/experiments/dyadic_rational_prefix.py) checks the common-denominator evaluations independently. For
$(T,T(T-1)/2)\bmod8$, all 16 actual outputs occur among 22 retained words, with 15 DVR exchanges. A fixture with an 80-bit cancellation near a written pole retains all eight checked outputs among 15 candidates. The ordinary rational-basis control modulo four loses two of eight actual words, including $(2,3)$ at $T=6$. These are finite tests of the acquisition algorithm; they do not run a native phase search.

## All written filters of the same source

Put $d=n/4$ and
$O=\mathbb Z_2[Z]/(Z^d+1)$.
On the first odd signed cycle of $\sigma$, identify a conjugation-antisymmetric odd vector with its $d$ coefficients. This identifies $\sigma$ with multiplication by $Z$ and the whole sector with $O$. The polynomial $Z^d+1$ is irreducible over $\mathbb Q_2$, and $O$ is the totally ramified DVR with uniformizer $1-Z$ and $(2)=(1-Z)^d$.

Supply any written integer polynomials $D_1(Z),\ldots,D_s(Z)$, with coefficients in binary, and form the multiplicative sources
$h(v)^{D_i(\sigma)}$.
All of them use the **same** parameter. Their log span, after a common scalar normalization, is
$\sum_i\mathbb Z_2D_i(Z)a$.
Reduce the filters modulo $Z^d+1$ and compute

$$
 N_0=
 \bigl(\operatorname{span}_{\mathbb Q_2}\{D_i(Z)\}\bigr)\cap O,
 \qquad r=\operatorname{rank}_{\mathbb Z_2}N_0.                     \tag{7}
$$

This is ordinary saturation of a written integer matrix. Since $a\ne0$ in the field $O[1/2]$, the rank $r$ does not depend on the source parameter.

Only one extra source bit is needed for the saturated filtered panel. A rationally primitive $a\in O$ has uniformizer valuation below $d$, hence $2O\subseteq aO$. Consequently

$$
 \operatorname{Sat}_O(aN_0)
       =\frac12\bigl(aN_0\cap2O\bigr),\qquad
 \operatorname{Sat}_O(M)=\operatorname{span}_{\mathbb Q_2}(M)\cap O. \tag{8}
$$

For the nontrivial inclusion, let $x$ belong to the left side. Then
$a^{-1}x\in\operatorname{span}_{\mathbb Q_2}N_0$ and
$2a^{-1}x\in O$.
Saturation of $N_0$ gives $2a^{-1}x\in N_0$, so $2x\in aN_0$.
The reverse inclusion follows from integrality and equality of rational spans.

Thus acquire $a\bmod2^{b+1}$, multiply by a basis of $N_0$, intersect its finite image modulo $2^{b+1}$ with the even vectors, divide by two and reduce modulo $2^b$. This computes the exact reduction of the left side of (8). It handles a nonunit $a$, dependent filters and arbitrarily large Smith valuations in their raw columns. Their written bit lengths still enter the polynomial arithmetic cost. If every filter vanishes in $O$, the panel is zero.

The extra bit can be necessary: in $\mathbb Z_2[i]$, take $a=1+i$ and $N_0=\mathbb Z_2(1+i)$. Both factors are primitive, but $aN_0=2i\mathbb Z_2$ and its saturation is $i\mathbb Z_2$.

This argument is specific to the single anti-odd sector of (1). A general common base unit can have several active cyclotomic factors and needs the separate factor and saturation bounds in [the general common-base construction](ODD_PHASE_DIGIT_WINDOWS.md#multiplicative-panels-from-the-conjugates-of-one-input-word).

## Charging all derivative depths

Use the translated physical reading $z_f$ of the [odd-position decoder](ODD_PHASE_DIGIT_WINDOWS.md#a-single-odd-position-reading-determines-the-word). A sufficiently precise odd reading uniquely reconstructs every physical word through $B$. There is a computable
$b_0=O(\log(n(B+1)))$
with that property. On $O$ write $\delta=1-Z$ and $u=\delta^d/2$, a unit.
For depth $ld+j$, $0\le j<d$, the normalized odd reading is

$$
                         u^l\delta^j(z_f)_o.                       \tag{9}
$$

Use precision $b_j=b_0+\mathbf1_{j>0}$. Inverting $\delta^j$ loses at most the indicated one rational bit. The map $u^l\bmod2^{b_j}$ has period dividing $d2^{b_j}$. Therefore enumerate $j$ and one full period of $l$, rather than an unbounded depth interval. There is no source-valuation cutoff to discover after replacing the source group by (8).

Every actual multiplicative hit is included by this saturated odd test. Indeed logarithms send the original source group into its log lattice. Dividing by the known target power of two puts a normalized integral target in its rational span, hence in (8). At depth zero the logarithm has a top-bit square correction; its odd part vanishes because a square has even odd-position coefficients. At positive normalized depth the correction vanishes at the working precision. Discarding the other physical positions only enlarges the candidate search.

For each finite test, intersect with the derivative image, invert and reduce to $b_0$ bits. The resulting subgroup has at most $r$ generators. The bounded-pivot enumeration and four signed digits in the linked decoder list its affordable physical words in
$(n(B+1))^{O(r+1)}$
times polynomial bit work, counting failed tests as well. Check integrality, nonzeroness, the original prime equation and original energy on every output.

Combining (6)--(9) gives total

$$
                   (n(B+1))^{O(k+r+1)}\operatorname{poly}(S)        \tag{10}
$$

for a $k$-parameter affine source family and the written common-source filters. The all-depth search uses coarse integer lifts of the acquired panel, not moduli whose numerical size grows with an unknown depth. At $B=\operatorname{poly}(n)$ and polylogarithmic $k,r$ this is quasipolynomial in the full written input.

The same acquisition may precede the [angular construction](NATIVE_ANGULAR_FILTERS.md). Every nonnegative composition of the allowed Galois differences has, after its valuation is removed, a multiplier whose quotient by its adjoint is a signed root. Enumerating the finite saturated panel and using that phase readout therefore covers all such compositions at the same rank-dependent cost. Exact acceptance of a prescribed angular program is the finite unit-group calculation in that construction. Acquisition can supply spurious panels, so it does not itself certify a source parameter or exact membership in the original pencil. Original-word verification suffices for the minimum-coverage implication.

## A native pencil selected without a target word

Run the following command with python-flint:

    python3 experiments/pencil_phase_supplier.py

The input is $n=8,p=337,\omega=191,B=6$.
The fixed native basis supplies

$$
              v_0=1+191X^7,\qquad v_1=X^3+148X^7,
$$

of energies 36,482 and 21,905. No target word or parameter is read by selection. The replay fixes trial low parameter bits from $p$, performs a native-residue half join, and then Hensel-lifts the successful parameter bits. It does **not** implement the generic DVR acquisition algorithm above.

The two halves each contain 233 integer words through six. The first successful restriction is $T\equiv17\bmod32$. Across the attempted coarse restrictions there are 1,864 insertions, 1,864 probes and 20 matched pairs. Lifting uses 43 distinct logarithm evaluations in total and obtains:

| Full odd-cycle blocks $l$ | Parameter $T$ | Phase modulus bits | One verified native word |
|---:|---:|---:|---|
| 32 | 2,471,665,393 | 128 | $-X^2-2X^6+X^7$ |
| 33 | 1,969,397,489 | 130 | $-2X^2+X^3+X^6$ |

Each word and its antipode have energy six. The replay verifies the original multiplicative group power at derivative depths 65 and 67, not just a determinant of logarithms. A subsequent independent physical check counts 6,864 nonzero integer words through six, 16 native words, 332 passing each displayed coarse pencil restriction, and two passing both checks at each block count. It excludes every smaller positive native energy. Ordinary LLL also returns energy six on this fixture.

The fixture and cap were previously studied. This replay establishes paid joint source-and-word selection on that input. It does not exhaust all parameters or certify coverage on arbitrary primes. The general unresolved step is still an input construction of a low-dimensional family and low-rank filtered panel that covers an original minimum, or another affordable continuation after all such families miss. [Native pencil replay](../code/experiments/pencil_phase_supplier.py) · [Single-source failures and depth checks](NATIVE_PHASE_DEPTHS.md)
