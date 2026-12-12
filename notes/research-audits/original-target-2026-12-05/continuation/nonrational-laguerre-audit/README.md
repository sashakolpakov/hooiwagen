# Independent check of the shifted Laguerre certificate

The 112-bit Arb replay passed all assertions in 1.40 local wall seconds. A separate 256-bit calculation confirmed all four displayed determinant bounds within their claimed absolute error of $4\cdot10^{-12}$. It also locates the global maximum of the *unshifted one-parameter bound*. These checks certify numerical inputs to the proofs; neither program runs the quantum trace decoder. [Theorem and table](../../../../NONRATIONAL_SHIFTED_TRACE.md) · [Original replay](../../../../../code/experiments/nonrational_shift_laguerre.py) · [Independent code](../../../../../code/research-audits/original-target-2026-12-05/continuation/nonrational-laguerre-audit/check.py) · [Full interval output](../../../../../code/research-audits/original-target-2026-12-05/continuation/nonrational-laguerre-audit/results.json)

| Shift | Ratio | Independent log bound, rounded |
|---:|---:|---:|
| 1 | $c_0$ | −125.4204550160428882 |
| 1 | 1.7342 | −11.6095280797273606 |
| 2 | $c_0$ | 1621.5530705081976353 |
| 2 | 1.7342 | 1735.3639974445131629 |

Both calculations used 201,601 tridiagonal pivots at each shift. The independent calculation bounded each midpoint recurrence residual by $2^{-170}$, used two-sided singular-value perturbation bounds, and summed 400,002 log-gamma values directly to check the factorial contribution independently of the original multiplicity formula. It took 4.08 local seconds, including the optimization below. Neither run had a timeout, failed pivot, or failed final bound. The original replay also gave $\mu/g=1.7336504354367102\pm1.71\cdot10^{-17}$ for the degree-64 example, and 877 bits for its norm lower bound. It takes the separate input-coset minimum certificate as given.

## Maximizing the unshifted parameter

Set $f(u)=\log c(u)$ for $u>0$. Differentiating the given formula yields
$$
2f'(u)=-\log(1+u)+\frac1{1+u}
      +\left(1-\frac1{(1+u)^2}\right)\log u,
\qquad
f''(u)=\frac{\log u}{(1+u)^3}.
$$
The rational terms cancel in the second derivative. Thus $f'$ strictly decreases up to 1, then strictly increases to its limit 0. The certified signs $f'(0.31)>0>f'(0.32)$ give a unique global maximum. We bracketed it by 160 bisections with exact rational endpoints and 256-bit Arb sign tests, and evaluated the entire bracket to bound the parameter and exponent.

| Parameter | $c(u)$ | $\log_2(2c(u))/8$ |
|---|---:|---:|
| Earlier $u=1/3$ | 1.73345844… | 0.22420665616758935029… |
| Exact rational $u=629/2000$ | 1.73361051682307362054… | 0.22422247632201339946… |
| Global maximizer $u=0.31448086940763459019…$ | 1.73361051698464779156… | 0.22422247633882097050… |

The fixed rational choice therefore gives the stated strict exponent range. Its threshold differs from the supremum by under $1.7\cdot10^{-11}$. Rational parameters approach the supremum by continuity. The strict inequality in the trace argument still applies. The degree-64 shifted ratio exceeds the optimized unshifted value, and the positive log bound at shift 2 shows why the same chosen finite parameters do not improve the acoustic bound at that shift.

## Reproduction

From the repository root, using python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B experiments/nonrational_shift_laguerre.py
python3 -B research-audits/original-target-2026-12-05/continuation/nonrational-laguerre-audit/check.py
```
