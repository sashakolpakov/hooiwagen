# Blind binary binomial circles from the median Smith factor

Fix the dyadic cyclotomic $K=\mathbb Q(\zeta_{2n})$, a degree $n\ge8$ growing through powers of two, and the hidden overideal cohort family $A^{-1}$ of [hidden overideal construction](../../HIDDEN_TOWER_ORIENTATION_SVP.md). Its orientations are unknown. The fixed-cap refinement in [fixed-cap overideal proof](NONRADIAL_FIRST_SHELL_CIRCLES_ON_RAMIFIED_OVERIDEALS.md) gives, except for the same stretched-exponentially small probability, an integer-only ball through $q_0=2$ on $A^{-1}$. Here $q_0(x)=\operatorname{Tr}(x\bar x)/n$. Only that fixed cap is used below. Write $M=(NA)^{1/n}$, with $M^2\ge n^\gamma$ eventually for the choices in that theorem for any fixed $0<\gamma<2/3$.

Consider the marked unary lattice given in some unknown scalar chart by

$$L=(a-\zeta^k) A^{-1},\qquad q=\lambda q_0,\qquad a\in\mathbb Z,\quad a\ge4,\quad k\text{ odd},\quad\lambda\in\mathbb Q_{>0}.$$

Neither $a$, $k$, $\lambda$ nor any orientation bit is supplied; the bit length of $a$ can grow arbitrarily. For the blind version assume that $a^n+1$ is coprime to the rational primes in the cohorts, with no need to supply or verify their list. This is compatible with all orientation masks and unbounded $a$: for example choose $a$ to be any multiple of the product of the cohort primes. A second version below drops this coprimality for a publicly fixed envelope. Only the marked Gram and lattice in an arbitrary integral basis are used online.

## The actual firsts and their condition numbers

Put $f=a-\zeta^k$. Every competitor $fu$ of energy at most $\lambda(a^2+1)$ satisfies

$$q_0(u)\le (a^2+1)/(a-1)^2<2.$$

Indeed every embedding of $f$ has modulus at least $a-1$. On a clean overideal $u$ is integral, so the only nonzero possibilities are the signed power-basis vectors. They all attain the upper bound. The entire first shell of $L$ is consequently the signed rotation orbit of $f$. This is a nonconstant Hermitian profile. In the original Gram the vectors $\zeta^j f$ and $\zeta^{j+k}f$ have nonzero inner product $-\lambda a$. Signed rotation by the odd tap traverses all positions modulo $n$. The roots span $K$ rationally, and their connected graph of nonorthogonality forbids an integral orthogonal decomposition. In a decomposition each shortest word must lie in one summand, so the connected span can occupy only one.

The norm of $f$ is $a^n+1$. Thus $\mu/g=(a^2+1)M^2/(a^n+1)^{2/n}\ge M^2$, by the power-mean inequality (or $(a^2+1)^{n/2}\ge a^n+1$). The absolute unscaled grade $a^2+1$ can grow independently of this determinant-normalized minimum.

## Blind recovery of the binary integer via an invariant ideal

Convert the given mark to a scalar ideal $I$ and a Hermitian weight $\alpha$. Form $V=\alpha I\bar I$. Isometric scalar changes of chart preserve this ideal. With $D=A\bar A$ one has

$$V=\lambda H D^{-1},\qquad H=(a^2+1-a(\zeta^k+\zeta^{-k}))R.$$

Consider the rational ordinary Smith factors of $V$ relative to the *standard power-basis ring* $R$: clear a common integer denominator, compute the ordinary Smith factors of the resulting integral ideal, and divide them by that denominator. The median factor equals $\lambda$. For an odd rational $p$ in the cohorts, $D$ affects at most $2^s=o(n)$ of its $n$ degree-one sites in the notation of the original construction. Every odd $p\mid a^n+1$ satisfies $\operatorname{ord}_p(a)=2n$ and is completely split. The two factors $a-\zeta^{\pm k}$ each affect just one site there, because $k$ is invertible modulo $2n$; these sites are distinct. Thus for every odd rational prime, strictly more than half the ordinary local Smith exponents equal $v_p(\lambda)$ for sufficiently large $n$. At the unique dyadic prime $H$ is either the unit ideal ($a$ even) or $\pi^2R$ ($a$ odd), since then $a-1\in2\mathbb Z$ and $v_\pi(1-\zeta^k)=1$. Its ordinary quotient has at most two nontrivial invariant factors. These facts establish the median assertion at all rational primes simultaneously; no primes need be factored by the algorithm.

Under the coprimality assumption take the positive part

$$V_+=(V/\lambda)/((V/\lambda)+R)=H.$$

Then $NV_+=(a^n+1)^2$. Exact square root and integer $n$-th root after subtracting one give $a$ with polynomial bit cost, and failed root checks reject the trial. For each odd $k\bmod 2n$ form $f$ and test $(f\bar f)=H$. On a version of the family where the orientation-independent envelope $D$ is generated from publicly fixed deterministic cohort data, take $VD/\lambda$ in place of $V_+$; the same formula includes all overlaps between $H$ and $D$. In this version $\lambda$ can equivalently be recovered from the gcd of all rational power-basis coefficients of $VD$: the coefficients of $a^2+1-a(\zeta^k+\zeta^{-k})$ are primitive and its signed rotations generate the ideal additively.

For each surviving $k$ run the inherited prescribed-norm axis search on the auxiliary fractional ideal $f^{-1}I$ equipped with the same ambient rational metric. On the true tap this is isometric to the original $A^{-1}$ with the original common scale. It yields a frame word $b$ corresponding to a root there; this point lies outside $L$ on a good input, since all of the original nonzero words have energy at least $\lambda(a^2+1)$. The inherited fixed-budget completion can be used on every false trial with its recognized failure or with the same bounded-error runtime cutoff. Check membership and actual original cost of every recovered candidate in $L$ before taking the least. Standard amplification over $O(n)$ trials preserves the fixed exponent on the input bit length. In fact any $k$ passing the ideal test has the same auxiliary value ideal $\alpha(f^{-1}I)\overline{(f^{-1}I)}=\lambda D^{-1}$, so all advertised cofactor-envelope bounds coincide at the level of this ideal. The performance assertion relies on the true tap and does not require a positive certificate of goodness on each input.

## A nonradial circle from the two coordinate equalities

Let $\sigma\zeta=\zeta^5$, $u_1=b$, $u_2=\zeta^k b$, and use the two invertible columns $(\sigma u_i,u_i)$ to define inverse $K$-linear coordinates $l_i$ of the projective pair. The true minimum $x=(a-\zeta^k)b$ has ordinary coefficient pair $(a,-1)$ in this frame. Reality and the coefficient-magnitude ratio forced by the preceding first-shell proof give two independent Hermitian forms

$$H_1=i(l_1\overline{l_2}-l_2\overline{l_1}),\qquad H_2=|l_1|^2-a^2|l_2|^2.$$

In the affine chart $(z,1)$ the single equation $H_1+\sqrt3 H_2=0$ is a nonradial Hermitian circle. In the $l$ coordinates the form has negative determinant, hence is indefinite. Its affine leading and cross coefficients are nonzero: in $H_2$ the leading coefficient is a nonzero multiple of $1-a^2$ because $|u_1|=|u_2|$; its cross coefficient compares two terms of magnitude ratio $a^2$ because $|\sigma u_1|=|\sigma u_2|$. As $\sqrt3\notin K$, neither can cancel against a coefficient of $H_1$. For $z\in K$, both field components vanish separately, leaving exactly the two $K$-directions $l_1/l_2=\pm a$. Each field ratio gives at most a Gaussian line of original solutions of $\sigma x=zx$, solvable in its original metric by rank-two reduction. Alternatively the candidate $fb$ itself is available after the same frame acquisition. Thus the blind arithmetic recognition and the complete source-dependent circle bank have strict quasipolynomial dimension cost independent of the numerical value of $a$. This is a promise family with original-word recovery; it does not establish comparable acquisition on arbitrary canonical ideals.

No mathematical program was run.
