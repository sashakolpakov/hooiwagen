# Projective residuals with an algebraic denominator

Both frozen cases gave the exact fractional-ideal identity $\beta J=D=P^{-1}$. In each, the sixteen prescribed residuals gave **sixteen distinct directions** modulo rational scaling and units. Their projected squared costs were all strictly below the cost of the cheapest representative of the fixed reference direction. The frozen calculation compared against the primitive reference. The bound below extends the comparison to every unit associate using the same saved fractions.

| Degree | $p$ | $M$ | Bits in $C$ | Lower relative cost bound for reference associates | Largest decoy relative cost | Seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 17 | 730,101,279 | 40 | $1/37{,}706$ | $4.213\times10^{-16}$ | 0.029 |
| 32 | 193 | 95,239,620,668,021 | 354 | $1/4{,}964{,}732$ | $2.502\times10^{-26}$ | 0.738 |

Relative cost divides by the projected squared cost of the primitive reference. The fixtures use $w=1$, a supplied $U_0$ and a single graph word $x=p$. They check the image and its projected geometry. Physical shortestness, integral-lift costs and concentration at one Fourier place remain untested. [Source construction](../PROJECTIVE_RESIDUAL_CROWDING.md) · [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/algebraic-denominator-gate/protocol.json) · [Exact pointwise results](../../../../../code/research-audits/original-target-2026-12-05/continuation/algebraic-denominator-gate/results.json)

## Image equality and primitive normalization

Use the centered multiplier $e$, $F=8+e$, $u=pF$, $d=p$, $d_0=12$, and $U_0=(8+X+X^{-1})/12$. Set $C=d_0^2d|N(dF)|$, $\beta=C(M+X)$ and $U=U_0+1/\beta$. For $T=\|u\|_0^2$ and the fractional HNF basis $S$ of $D=R+FR$, the deterministic bound $G=\lceil2\|S^{-1}\|_\infty^2T\rceil$ gave 10,897,034 and 184,931,302,268; $M-1\ge G(16n+3)$ was fixed before evaluation.

For the row $a=(-UF,1+U)$, the fractional HNF of the multiplication matrix of $\beta a$ equaled $S$ entry by entry. The common lattice lay in $P^{-1}$ and had covolume $1/p$. Thus $\beta$ identifies the actual row image $J$ with $D=P^{-1}$.

Let $c_u=\operatorname{cont}_D(u)$, $v=u/c_u$, $g=\operatorname{cont}_D((M+X)v)$ and $z=(M+X)v/g$. Exact HNF coordinates gave $c_u=p$, $g=1$, and $\operatorname{cont}_D(\beta u)=C c_u g$ in both cases. The primitive physical representative of the reference is $z/\beta=u/(C c_u g)$.

The replay saturated the plane of $v,Xv$ in $D$ by integer kernels, extended $v$ to a basis, and centered its partner $b$ in the transported metric with weight $(1+1/(aa^*))/|\beta|^2$. For every $j=0,\ldots,15$, it verified that $b+jv$ is primitive in $D$, its inverse-$\beta$ image lies in $J$, and the transported and physical projected costs agree. The sixteen exact field norms were mutually different and also differed from the reference norm. A unit acts unimodularly on $D$; primitive points in a common rational-times-unit direction must be signed unit associates. The distinct field norms therefore separate these directions.

## Post hoc bound over all units

At every embedding $\operatorname{Re}U_0\ge1/2$ and $\operatorname{Re}(1/\beta)>0$. Consequently $|1+U|>1$ and the physical projected weight lies between one and two. For any ring unit $e'$, the nonzero algebraic integer $e'u$ has squared coefficient norm at least one. With $q'$ denoting projected squared cost in the transported $D$ coordinates,
$$
 \frac{q'(e'z)}{q'(z)}
 \ge \frac{\|e'u\|_0^2}{2\|u\|_0^2}\ge\frac1{2T}.
$$
This uses $z/\beta=u/(C c_u g)$ on both sides. A rational multiple of $e'z$ belongs to $D$ only if the multiplier is integral, by primitivity. Hence the bound holds for every nonzero representative of the reference direction. Each saved decoy ratio passes the exact rational comparison against $1/(2T)$. This additional argument uses the nearly constant physical projected weight in these fixtures.

## Reproduction

Both cases completed within their 60-second limits; no point was missed or retried. The protocol tested sixteen points per case. The theorem's general degree-only lower bound uses $16n$ points; here the shorter list already yielded sixteen distinct field norms.

Manifest SHA-256 is `09f8132e2c32533e2fad7cb867b0deafae318ae69ee39b48e4707971f5fb76fa`. Copy this folder, omit `results.json` from the copy, and run `python3 -B run.py run` with the recorded GP binary. [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/algebraic-denominator-gate/manifest.json) · [Exact GP code](../../../../../code/research-audits/original-target-2026-12-05/continuation/algebraic-denominator-gate/gate.gp) · [Driver](../../../../../code/research-audits/original-target-2026-12-05/continuation/algebraic-denominator-gate/run.py)
