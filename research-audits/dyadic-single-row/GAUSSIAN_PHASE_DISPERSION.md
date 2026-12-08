# Gaussian phase dispersion and an exact foreign-prime obstruction

Alexander Kolpakov

For a fractional ideal $I$ of $R=\mathbb Z[\zeta]$, $\zeta$ of order $2n$ with $n\ge4$ dyadic, let $q_\alpha(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n$, where $K=\mathbb Q(\zeta)$ and $\alpha\in F=K^+$ is totally positive. Write $m=n/2$, $g=(\det G)^{1/n}$ and $\eta_x=x/\bar x$ for $x\ne0$. For a fractional ideal or element $a$, $\operatorname{den}(a)$ is the integral denominator in lowest terms. Its norm off $p$ omits all prime ideals above the rational prime $p$.

## A computable exclusion and a determinant identity

For a norm-one element $u$ put $T(u)=[I:I\cap u\bar I]$. For one representative $P$ of each distinct conjugate pair of primes write $d_P=v_P(I)-v_{\bar P}(I)$ and $h_P=v_P(u)$. Comparing the two exponents of the ideal intersection gives
$$
             T(u)=\prod_{P/\bar P}(NP)^{|d_P-h_P|}.
$$
Self-conjugate primes contribute one. For a nonzero $x\in I$, put $A_x=(x)I^{-1}$, an integral ideal. At each pair the difference between $v_P(\eta_x)$ and $d_P$ is $v_P(A_x)-v_{\bar P}(A_x)$. The local triangle inequality and conjugation balance of the denominator of a norm-one phase give
$$
         T(u)\le NA_x\,N\operatorname{den}(\eta_x/u)
         \le (q_\alpha(x)/g)^m N\operatorname{den}(\eta_x/u).              \tag{1}
$$

Take $u=e/\bar e$ over all $e\in\mathbb Q(i)^\times$. At a Gaussian-split $p$, orient the primes of $K$ using one of the Gaussian primes above $p$. The exponent $h_P$ is then one common integer $h_p$ and its contribution to $\log T$ is $\log p$ times the residue-degree-weighted sum of $|d_P-h_p|$. The weights above a single Gaussian site sum to $m$. At all other rational primes $h_P=0$. Every finite vector of common exponents is realized because the Gaussian integers are principal. Hence weighted medians yield the exact integer $T_*=\min_e T(e/\bar e)$. If $T_*>(B/g)^m H$, every word through $B$ has phase denominator greater than $H$ from every Gaussian phase in this chart. The input's prime ideal data suffice to compute the test in expected quantum polynomial time, including factoring. [Median and arithmetic cost](GAUSSIAN_PHASE_MEDIAN_DESCENT.md)

There is a matching determinant interpretation. Choose a Gaussian representative $e$ integral and prime to 2, up to a scalar rotation and a real multiplier. Write $J_e=e^{-1}I\cap F$. The lattice $eJ_e R$ has the same local exponents as $I\cap(e/\bar e)\bar I$ at odd primes. At the unique dyadic prime $\pi=1-\zeta$, the exponent $c=v_\pi(I)$ becomes $2\lceil c/2\rceil$ in the extension from $F$. Consequently $[I:eJ_e R]=2^\epsilon T(e/\bar e)$ with $\epsilon=c\bmod2$. The degree-$m$ real ideal $J_e$ in the metric induced by $t\mapsto et$ has squared Gram determinant root
$$
 g_e=2^{1-1/m}\,g\,\big(2^\epsilon T(e/\bar e)\big)^{1/m}.                \tag{2}
$$
Indeed its normalized trace basis contributes $|\operatorname{disc}F|^{1/m}/m=2^{1-1/m}$, and the remaining determinant ratio comes from the index just computed. Thus the same median minimizes the actual child determinant. Formula (1) also applies after any stated change of field chart. [Earlier reflection-domain construction](../../CM_REFLECTION_TARGETS.md)

A checkable strict slope gives an all-scale sector bound. At each Gaussian-split prime let $\phi_p(h)=\sum f_P|d_P-h|$ and choose a median $M_p$. Suppose both one-step increases $\phi_p(M_p\pm1)-\phi_p(M_p)$ are at least $\kappa m$ for some $\kappa>0$. It suffices to check primes in the input support, using $\kappa\le1$ elsewhere. Convexity gives $\log T(u)-\log T_*\ge\kappa m\sum_p|h_p-M_p|\log p$. Minkowski in the median child gives a sector incumbent of cost at most $m g_e\le2m g T_*^{1/m}$. For a winning sector word (1) with its literal phase, or a rotated representative of that phase, therefore gives $\prod p^{|h_p-M_p|}\le(2m)^{1/\kappa}$. The signed-integer search of the median algorithm covers the whole sector optimum at any scale in quasipolynomially many real-ideal SVP calls when $1/\kappa$ is polylogarithmic. The real-ideal calls themselves require an optimizer.

## All winning phases need a large denominator away from the input prime

Take any sufficiently large dyadic $n$ and the “One visible factor” overideal $I=A^{-1}$ with coefficient-energy guard $E=6$. Its input prime $p$ lies in a fixed-factor interval at scale $(n/\log n)^4$ and splits completely. Require in addition that $p$ does not divide $|Nf|$ for $f=1-\zeta+\zeta^3$. The inequality $|Nf|\le3^{n/2}$ from coefficient energy three excludes $O(n/\log n)$ primes in that interval. The prime-progression estimate used in the construction supplies $\gg (n/\log n)^4/(n\log n)$ eligible primes before deletion. Conjugation and every Galois automorphism preserve $|Nf|$, so all transforms of $f$ are units at every site above the chosen $p$. The prime, locations and masks have polynomial written size. [Visible split construction, prime supply and guard](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor)

Use on $I$ the fixed positive metric with band coefficients $(67,34,9,-26,-33,-30,-8,4,12,8,4)$ from the two-orbit shell calculation. Its multiplier $h$ satisfies $h\ge51/4$ at every embedding and $\operatorname{av}(h)=67$. Each candidate through squared cost 63 has coefficient energy at most $252/51<6$, so is integral by the guard. The complete signed minimum shell is precisely the two rotation orbits of $f,\bar f$. The coefficient minimum is one on $I$, and $|\det G|^{1/n}$ for the band metric changes by the bounded factor $\operatorname{GM}(h)\in[51/4,67]$. Thus $\mu/g=\Theta(n/\log n)$ simultaneously for every orientation of this construction. [Exact band-shell certificate](../../FULL_DEGREE_PHASE_PAIR.md)

**Theorem.** In this physical chart, for every shortest word $x$, every norm-one $u$ whose principal divisor is supported over $p$, and every norm-one $v$ in any proper subfield of $K$,
$$
        N\operatorname{den}\!\left(\frac{\eta_x}{uv}\right)_{\rm off\ p}
               \ \ge\ |N_{K/\mathbb Q}f|.
                                                                         \tag{3}
$$
Equality in the optimal bound is attained with $u=v=1$. In particular one may permit every norm-one reference obtained from arbitrary products of Galois transforms of the input ideal whenever that product has a norm-one principal generator. The lower bound grants arbitrary denominator at the entire rational input prime.

Write $c$ for complex conjugation, $\sigma(\zeta)=-\zeta$ and $\eta=f/\bar f$. Every proper subfield of this abelian dyadic extension is fixed by one of the three involutions $c,\sigma,c\sigma$ in $\operatorname{Gal}(K/\mathbb Q)=C_2\times C_{n/2}$. Each actual $\eta_x$ is $\zeta^{2j}\eta^{\pm1}$. For any of the involutions $\tau$, its quotient $\tau(\eta_x)/\eta_x$ differs from $(\tau\eta/\eta)^{\pm1}$ only by a root of unity.

The four ideals of $f,\bar f,\sigma f,\sigma\bar f$ are pairwise coprime. First $f-\zeta^3\bar f=\zeta(\zeta-1)$ and $f(1)=1$, so $(f),(\bar f)$ are coprime. Second $f+\sigma f=2$ and both are dyadic units. Third $\zeta^3\sigma\bar f-f=(\zeta-1)(\zeta+2)$. A common prime of $f,\sigma\bar f$ would therefore give $\zeta=-2$ in its residue field, and $f(-2)=-5$ would force characteristic five. But $-2$ modulo five has order four, whereas the reduction of $\zeta$ at any odd prime has exact order $2n$: its $n$th power is $-1$ and $2n$ is dyadic. Applying $c,\sigma$ proves the remaining coprimalities. It follows that each of the following principal ideal fractions has denominator norm exactly $|Nf|^2$, all outside $p$:
$$
  \frac{c\eta}{\eta}=\frac{\bar f^2}{f^2},\qquad
  \omega=\frac{\sigma\eta}{\eta}=\frac{(\sigma f)\bar f}{(\sigma\bar f)f},
  \qquad
  \frac{c\sigma\eta}{\eta}=\frac{(\sigma\bar f)\bar f}{(\sigma f)f}.
$$
Their inverses have the same denominator norm because these elements have norm one under complex conjugation.

There is also a direct dyadic numerator check. Write $b=\zeta^3-\zeta$, so $f=1+b$, $\sigma b=-b$ and $\bar b=-\zeta^{-4}b$. In the reduced expression before taking ideals, the numerators of $\omega-1$ and $\omega+1$ are respectively $2(\bar b-b)$ and $2(1-b\bar b)$ over the dyadic-unit denominator $(1-\bar b)(1+b)$. Normalize $v_\pi(\pi)=1$, so $v_\pi(2)=n$. For $j\not\equiv0\bmod 2n$, $v_\pi(1-\zeta^j)=2^{v_2(j)}$, by restriction to the cyclotomic field of $\zeta^j$. Thus $v_\pi(b)=2$ and $v_\pi(1+\zeta^{-4})=v_\pi(1-\zeta^{n-4})=4$. In particular
$$
                   v_\pi(\omega-1)=n+6,\qquad v_\pi(\omega+1)=n.
$$
The first numerator is nonzero, and no nonidentity root of unity in $K$ has $v_\pi(\xi-1)>n$. This verifies the nonroot condition without any assumption on a prime factor of $f$.

Choose an involution $\tau$ fixing the subfield containing $v$. For $r=\eta_x/(uv)$, the principal ideals of $\tau r/r$ and $\tau(\eta_x)/\eta_x$ agree at all places outside $p$ because $\tau v=v$ and all transforms of $u$ are units there. The numerator and denominator norms of $r$ outside $p$ agree because $r\bar r=1$. Therefore $N\operatorname{den}(\tau r/r)_{\rm off\ p}\le(N\operatorname{den}(r)_{\rm off\ p})^2$. This proves (3). If $u=v=1$, the coprimality of $(f)$ and $(\bar f)$ and the fact that $p\nmid Nf$ give equality. The argument also tolerates any extra root of unity in a proposed reference.

The size has a simple closed form. The real root of $X^3-X+1$ is $-\rho$ with $\rho>1$ satisfying $\rho^3=\rho+1$. The other roots are $z,\bar z$ with $|z|=\rho^{-1/2}$. Taking the resultant against $X^n+1$ for even $n$ gives $|Nf|=(1+\rho^n)|1+z^n|^2\sim \rho^n$. The obstruction is exponential for *every* shortest phase. More generally, on any input the dyadic denominator-energy inequality already forces a norm-one residual with total denominator norm $<2^{n/4}$ to be an integral torsion element. Up to rotations, even torsion exponents give the original real line and odd exponents add the single multiplier $1+\zeta$, whose phase is $\zeta$. Here (3) quantifies the obstruction even when the input-prime part is free. [Dyadic denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

## An additive two-term reference on exactly these inputs

The large foreign denominator in (3) is generated by a sum of two elementary words. Indeed $f=1+b$, $(b)=(1-\zeta^2)$ is wholly dyadic, and $b/\bar b=-\zeta^4$ is torsion. More explicitly,
$$
             f=1+(i\zeta^2)\,\frac{\zeta-\zeta^{-1}}{i}.
$$
Both displayed directions $1,i\zeta^2$ are roots of unity. The coefficient of the second direction belongs to $F$. This sum creates the foreign prime support despite the simple phases of the two summands. With unrestricted $F$ coefficients, the generic two-direction space $F+\zeta F$ already equals $K$.

On the displayed family the references are actually recoverable from a concealed rational Gram $G$ and mark $J$. The known positive band multiplier $h(J)$ is invertible and self-adjoint. Form the rational coefficient-metric Gram $G_0=G h(J)^{-1}$ and run the visible-factor acquisition on $(G_0,J)$. This returns a physical signed axis $w$ in zero-error expected quantum $n^{O(\log n)}\operatorname{poly}(S)$ time. In the original metric the words $(1-J+J^3)w$ and $(1-J^{-1}+J^{-3})w$ and their rotations give the full shortest shell by the guard and band certificate above. Even an $O(n^2)$ candidate scan of $w+(J^a-J^b)w$, with exponents modulo $2n$, contains both required representatives. The inverse and the final evaluations use polynomial bit arithmetic. This supplies an algorithm for every concealed presentation in this family. Arbitrary metrics need a separate way to obtain a suitable pair of references and its coefficients. [Acquisition after undoing a specified metric shape](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#a-fixed-nonconstant-metric-and-recognition-at-the-split-prime) · [Earlier small-field cofactor cuts](../../SMALL_FIELD_COFACTOR_CUTS.md)
