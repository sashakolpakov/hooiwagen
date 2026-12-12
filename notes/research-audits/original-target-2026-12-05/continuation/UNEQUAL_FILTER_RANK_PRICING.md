# Rank cost of the unequal-filter nodal metric

With the stated normalized-density bound $D\le2$, a sufficient test for an expected logarithmic margin below $-1$ is
$$
 E_t(k)=(k+1)I(t)+2\log(12k)+2<-1,\qquad
 I(t)=\frac{t\log t}{1-t^2},\quad I(1)=-1/2 .
$$
All logarithms in this test are natural. The following are the least integer $k\ge1$ passing this **upper bound**. They need not be the least rank that works for a particular choice of nodes or a sharper density estimate.

| Filter ratio $t$ | Sufficient $k$ | $E_t(k-1)$ | $E_t(k)$ |
|---:|---:|---:|---:|
| $1$ | 29 | −0.8657776801 | −1.2955950405 |
| $1/4$ | 41 | −0.8092461404 | −1.1295394116 |
| $1/64$ | 297 | −0.9539976205 | −1.0122506684 |
| $1/4096$ | 13,274 | −0.9987872217 | −1.0006672503 |

The values on both sides of the crossing were checked by 180-bit Arb interval arithmetic. $E_t(1)>-1$ throughout $0<t\le1$, since $|I(t)|\le1/2$, and $E_t(k)$ is strictly concave in $k$. Thus a crossing shown in the table is the first crossing. A minimal reproduction in Python with python-flint is

```python
from flint import arb, ctx
ctx.prec = 180
for den in (1, 4, 64, 4096):
    t = arb(1) / den
    I = -arb(1)/2 if den == 1 else t*t.log()/(1-t*t)
    E = lambda k: (k+1)*I + 2*arb(12*k).log() + 2
    k = next(j for j in range(1, 20000) if E(j) < -1)
    assert E(k-1) > -1
    print(den, k, E(k-1), E(k))
```

## Dependence on the filter ratio

There is a simple uniform rank choice $k=\lceil32/t\rceil$. Write $s=\log(1/t)$, so $k|I(t)|\ge32s/(1-e^{-2s})\ge16(1+s)$, using $s\coth s\ge1$ with the limiting value at zero. Also $2\log(12k)+3\le2s+2\log396+3<2s+15$. These inequalities prove the strict margin for this larger choice.

The first sufficient crossing has the sharper asymptotic $t k\to2$ as $t\downarrow0$. Substituting $k\sim c/t$ gives $E_t(k)=(2-c)\log(1/t)+O(1)$ for the trial integers $k=\lfloor c/t\rfloor$ or $\lceil c/t\rceil$. Taking $c$ on either side of 2 proves the claim.

## Cost of the filtration call

For ring rank $u$ and field degree $n$, the cited canonical-filtration call has step bound
$$
 b^{O(1)}2^{O((u^2 \log(2n)+u^4)^2)},
$$
where $b$ includes the written auxiliary Gram, marking and precision. The constants in this bound are absolute. For a nodal polynomial module with $k$ coefficient slots take $u=k$; using all degrees zero through $k$ instead takes $u=k+1$, with the same asymptotic pricing. [Rank and bit-cost derivation](BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

- For fixed $t>0$, fixed rational nodes give fixed ring rank. The filtration factor is $2^{O_t(\log^2(2n))}$ times a polynomial in its input size.
- If $t^{-1}=O(\log^a(2n))$ for fixed $a$, the rank contribution is at most $2^{O(\log^{\max(4a+2,8a)}(2n))}$. This is quasipolynomial for the call provided the auxiliary Gram and nodes can also be produced at the claimed cost.
- If $t=n^{-a}$ with fixed $a>0$, this sufficient test uses $\Theta(n^a)$ slots. Substitution gives a filtration upper bound $b^{O(1)}2^{O(n^{8a})}$ for large $n$. That bound does not establish quasipolynomial time.
- If $t=2^{-h}$ is specified in binary with $O(h)$ bits, the sufficient test uses $\Theta(2^h)$ slots. Explicitly writing that many slots already costs exponentially in $h$ when its size is independent of $n$.

The expected-log bound concerns the limiting distribution. It does not supply a finite degree at which the empirical margin is attained or a uniform concentration rate when $t$ changes with $n$. A fixed-$t$ proof can choose and hard-code one finite rational node list. Uniform node construction, rational heights, and finite-degree convergence all require separate bounds for an end-to-end variable-$t$ algorithm. Even at $t=1/4096$, the table's rank corresponds to ordinary dimension 13,592,576 at field degree 1,024. This is theoretical resource accounting; no quantum program was run.
