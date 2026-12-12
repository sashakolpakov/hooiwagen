# Primitive cheaper residuals and the image-ideal gate

All 716 prescribed values were primitive in the **actual fractional row image** $J$, had strictly lower projected cost than the reference residual $u=pF$, and had certified integral two-track row preimages. Their exact field norms were pairwise distinct within each case. The gate $y\in QJ$ kept $u$ and rejected every one of these 716 cheaper values.

| Degree | $p$ | $\omega$ | $Q$ | Primitive cheaper values | Distinct field norms | Largest decoy cost / reference cost | Seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 17 | 2 | 144 | 142 | 142 | 0.00331546 | 0.031 |
| 32 | 193 | 94 | 576 | 574 | 574 | 0.0000265704 | 2.340 |

Here $w=1$ and the reference comes from the fixed source word $x=p$. This tests the image and projection algebra. It does not certify that $u$ comes from a physical shortest word, that its integral lifts have optimal cost, or that this weight concentrates at a single Fourier place. The result limits what this decoy count can imply about an optimizer that already uses the gate. The degree-32 source $P$ is nonprincipal: prior work certifies that $P/\bar P$ has ideal class of order 17, so $P$ cannot be principal. The class calculation was not rerun here. [Original image construction](../../../../EXACT_TWO_TRACK_METRIC.md) · [Class certificate](../../../../SHORT_GALOIS_CLASS_RELATIONS.md)

## Image membership and saturation

With $R=\mathbb Z[X]/(X^n+1)$ and $P=(p,X-\omega)$, use the centered coefficients prescribed for $e$, set $F=8+e$ and take $U_0=(8+X+X^{-1})/12$, $U=U_0+1/Q$. The replay verified $x\in P$, $Fx\in R$, and that $P$ is the full multiplication domain of $F$ on $R$. For $Z=QU_0$, $V=1+Z$ and $B_0=Z^2/Q$, it checked the integral identity
$$
 (1-Z-B_0)V+B_0(V+Q)=1.
$$
Consequently the physical pair $(-(1-Z-B_0)x,B_0u)$ maps to $u/Q$ under $a=(-UF,1+U)$. The calculation verified this row equation directly.

We formed $J=a_1R+a_2R$ by a column HNF of the denominator-cleared multiplication matrix. An explicit integer right inverse, in those HNF coordinates, supplied integral row preimages for every reported point. The coordinate gcd of $u/Q$ in $J$ was 17 and 193, respectively, so the primitive $v$ was $u/(pQ)$ in both cases. Using $J$ coordinates, we computed the saturated plane $J\cap\operatorname{span}_{\mathbb Q}(v,Xv)$ by two exact integer kernels and checked the gcd of its maximal minors. In these cases the original two generators already had index one in that saturation; the code verified this on the actual images.

We extended $v$ to a saturated basis $(v,b)$ and centered $b$ along $v$ in the projected metric with multiplication weight $1+(aa^*)^{-1}$. For each $j=0,\ldots,Q-3$ we checked the integer coordinate gcd, an explicit row preimage, the strict cost comparison, and the $QJ$ membership test for $b+jv$. Exact evaluations of $N(b+Yv)$ supplied all field norms; the first, middle and last evaluation in each case were independently verified by a polynomial resultant. Distinct field norms imply distinct principal fractional ideals. The degree bound alone guarantees at least 36 and 18 distinct norms, respectively. All tested norms were distinct.

The gate also has a simple description in these two cases. Since $QJ=(-VF,Q+V)R\subseteq R+FR$, and $R+FR=P^{-1}$ has coefficient covolume $1/p$, it suffices to compare covolumes. The recorded image determinants give $Q^n p\cdot\operatorname{covol}(J)=1$ in each case, hence **$QJ=P^{-1}$ on both fixtures**. Here $R+FR$ has index $p$ over $R$ because it is generated modulo $R$ by a rank-one mod-$p$ multiplication map, and its integral multiplier domain is $P$. In general the Bézout lift alone shows $FI\subseteq QJ$ for every permitted graph word $x\in I$. Every primitive point of $J$ is outside $QJ$ for $Q>1$.

## Reproduction and audit trail

The pre-outcome manifest SHA-256 is `3e0cc72593355563fb98a288734276b50838ea54ba8e91b1dd3a0afbefb5792e`. Both cases finished within their 60-second limits. All 716 point checks, six independent resultants and both reference gate checks passed; no case or point was omitted or retried. The point ledger records every field norm and exact rational projected price. Copy the directory, omit `results.json` and `points.jsonl` from the copy, and run `python3 -B run.py run` there with the recorded GP binary. [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/primitive-residual-gate/protocol.json) · [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/primitive-residual-gate/manifest.json) · [Exact GP code](../../../../../code/research-audits/original-target-2026-12-05/continuation/primitive-residual-gate/gate.gp) · [Result summary and coordinates](../../../../../code/research-audits/original-target-2026-12-05/continuation/primitive-residual-gate/results.json) · [All pointwise results](../../../../../code/research-audits/original-target-2026-12-05/continuation/primitive-residual-gate/points.jsonl)
