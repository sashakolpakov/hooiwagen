# Two tests for cyclotomic squared minimum three

Let $R=\mathbb Z[\zeta_{2n}]$ for a dyadic degree $n$, and write $q(x)=\operatorname{Tr}(x\bar x)/n$. On $K=\mathbb QR$, this is the sum of squares of the rational coefficients in the power basis. For an ideal with $I\bar I=R$, each $x\in I$ has an integral Hermitian value $h=x\bar x$. From a Gram matrix $G$ and its scalar action $J$, the coefficient of $\zeta^j$ in $h$ is $\langle x,J^jx\rangle$. Green and Sanders's idempotent theorem bounds the number of coefficient positions needed for $h$ in terms of $q(x)$, uniformly in $n$. Thus listing all possible $h$ costs polynomial time for fixed energy. To realize a listed $h$, the prime-ideal allocations still have to meet the polarized ideal class of the input. [Fourier proof](../../CORRELATION_ROUTE.md) · [Exact class equation](../../WITTPIC_ALLOCATION.md) · [Green and Sanders](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n3-p09.pdf)

Cassels height is $M(z)=\operatorname{Tr}(z\bar z)/[\mathbb Q(z,\bar z):\mathbb Q]$, taking the trace in the indicated field. Its value is invariant under extension of that field. Cassels–Loxton representation results concern cyclotomic integers $z$ of bounded $M(z)$. At energy three the input word $x$ may be fractional, and the integral $h$ has average three while $M(h)$ is the average of $h^2$. A different small-trace classification of Smyth treats the *ordinary* trace minus the degree up to six. A totally positive $h$ of degree $d$ and average three instead has ordinary trace minus degree $2d$. [McKee, Oh and Smyth on Cassels heights](https://doi.org/10.1007/s00209-022-03117-1) · [Smyth on small trace](https://www.numdam.org/article/AIF_1984__34_3_1_0.pdf)

## A complete finite comparison in degree 32

Use the canonical ideal $I=P/\bar P$, $P=(193,\zeta_{64}-94)$, whose class has order 17. Start with the independently certified shell of 1,024 words of squared minimum three. For each word compute its $h$ directly from the physical Gram matrix and action. Separately generate every integral power-basis word of energy three up to signed rotation. Each is $1\pm\zeta^a\pm\zeta^b$ with $0<a<b<n$. Comparing the exact power-basis coefficients of their norms gives the counts below. [Input matrices](../../../code/research-audits/original-target-2026-12-05/hermitian-projection/inputs.json) · [Original shell](../../../code/experiments/ramified_pullback_truth.json) · [Class and shell certificates](../../SHORT_GALOIS_CLASS_RELATIONS.md)

| Quantity | Count |
| --- | ---: |
| Distinct profiles of actual shortest words | 16 |
| Distinct profiles of integral words of energy three | 325 |
| Actual profiles in the integral list | 7 |
| Actual shortest words with a profile in that list | 448 |
| Actual shortest words whose profile has no integral representative in $K$ | 576 |

The 16 profiles have Cassels heights $13,15,17,19$ with multiplicities $4,6,4,2$. Their absolute real norms together contain the primes $31,193,223,257,449,641,991,14081$. The seven common profiles leave open the possibility of finding a single minimum this way if the target-class realization can be solved. [Full profiles and factorizations](../../../code/research-audits/trace-three-classes/profiles.json)

## An explicit grade-three failure of short Galois relations

Take $n=2^{24}$ and $p=167772161=10n+1$. Modular arithmetic gives $i=2^{n/4}\bmod p=102522193$ and $\omega=1+i$. Here $\omega^n=-1$ and $\omega^{n/2}=i$, so $\omega$ has order $2n$. For the fully split prime $P=(p,\zeta-\omega)$ the integral word $f=1-\zeta+\zeta^{n/2}$ lies in $P$ and has energy three. The Gaussian-integer construction of the ternary word is already known in the workspace. [Split-prime ternary words](../../SINGLE_CHECK_TERNARY_SHELL.md) · [Keller's Fermat factor tables](https://homes.cerias.purdue.edu/~ssw/fdub.html)

Set $I=P/\bar P$. Then $I\subseteq\bar P^{-1}$ and $I\cap R=P$. Every nonintegral element has denominator norm at most $p$, hence energy at least $n/(4\log_2 p)>153514$. No nonzero integral word of energy one or two belongs to $P$, since the $2n$ signed monomials evaluate to distinct nonzero residues at $\omega$. Thus $\mu(I)=3$. In particular $I$ is nonprincipal. A principal $I$ with $I\bar I=R$ admits a norm-one generator because all totally positive units of the real dyadic field are squares, and would have minimum one. [Denominator inequality](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Unit normalization](../../CLASS_COFACTOR_HEIGHT.md)

Let $\Gamma=\operatorname{Gal}(K/\mathbb Q)$, let $j$ denote conjugation and let $\psi\in\mathbb Z[\Gamma]$ have coefficient $\ell_1$-norm $s$. If $\psi$ acts nontrivially on the minus part, then $(j-1)\psi\ne0$. The conjugates of $P$ are a regular orbit, so $(\bar I/I)^\psi$ is a nontrivial fractional ideal. Its denominator is odd and has norm at most $p^{2s}$, by multiplying the denominators for the component factors. If this ideal has a unitary generator, that generator has norm one and a nontrivial odd denominator. The inverse-ideal shell theorem forces the denominator norm to be at least $(123/100)^n$. Therefore

$$s\ \ge\ \left\lceil\frac{n\log(123/100)}{2\log p}\right\rceil=91697.$$

This quantifies the relation cost at a witnessed minimum of exactly three for this particular conductor. The earlier growing-degree obstruction only requires a bounded numerical minimum, and already gives the argument using split prime orbits. The present fixture supplies no infinite sequence with a proved growing lower bound specifically at grade three. Other methods, including the known finite-index search, apply to this input. [Odd denominator threshold](../../DENOMINATOR_SHELL_REFINEMENT.md) · [General bounded-energy obstruction](../../SHORT_GALOIS_CLASS_RELATIONS.md)

## Reproduction

Run `python3 -B research-audits/trace-three-classes/check.py` from the repository root with Python-FLINT installed. The script recomputes the finite profile inventory, tests primality and all modular identities for the large fixture, and rigorously bounds the logarithms using 96-bit Arb intervals. The large-degree verification uses modular arithmetic and the denominator proof, without constructing a matrix of dimension $2^{24}$. [Executable check](../../../code/research-audits/trace-three-classes/check.py)

The earlier positive classification when every conjugate of the grade-three profile is at least one already yields integral representatives for those profiles. The nine missed profiles consequently depart from this high-floor case. A related prior sparse-prime procedure factors the norms of supplied or computed words in a chart to propose exceptional valuations and also needs its tower inequality. The known anchored search multiplies by a conjugate anchor after the native chart is available. [High-floor classification](../../BOUNDED_PROFILE_DESCENT.md#an-additional-restriction-at-squared-length-three) · [Exceptional-prime panel selection](../../TOWER_PANEL_TRANSFER.md#selecting-the-exceptional-prime-ideals-from-rational-data) · [Known-chart anchor](../../HALF_RATE_CONJUGATE_SWITCHES.md)
