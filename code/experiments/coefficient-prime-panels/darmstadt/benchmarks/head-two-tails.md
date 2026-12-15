# One arbitrary packet and two exceptional coefficients

On either official seed-zero input, every nonzero word through the Approx-SVP board cap has **at least three nonzero individual positions outside each 128-coordinate packet**. The head packet may contain any integer vector. The exceptional coefficients can have either sign and any magnitude permitted by the cap. The shortest lengths of the unrestricted ideals are still open.

| Rank | Squared cap | Single-site orbits | Two-site orbits | Physical pairs for a fixed head | Wall / process CPU |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 274,772,303,847 | 3 | 576 | 73,536 | 7.88 / 0.91 s |
| 1024 | 1,098,602,858,018 | 7 | 3,136 | 400,960 | 37.44 / 4.20 s |

The measurements start with cached official HNF inputs and the supplied 128-dimensional child basis. They include exact verification of child membership and determinant and all projection certificates. The child basis construction and downloads have separate costs. The portable replay additionally verified every entry of the official HNF. It reproduced every stored lower bound in 15.48 s wall / 1.80 s CPU at rank 512 and 76.16 s wall / 10.18 s CPU at rank 1024. [Measured records](head-two-tails.json) · [Tower construction](dyadic_tower.py)

## Replay

From this directory, with python-flint installed, run

```sh
python3 head_two_tails.py 512 --cache /tmp/darmstadt-hnf
python3 head_two_tails.py 1024 --cache /tmp/darmstadt-hnf
```

The verifier downloads missing HNF inputs and authenticates them. Add `--literal` to compare every stored field, including the SHA-256 of the ordered exact lower bounds. Another valid LLL basis can give a different lower bound. [Verifier](head_two_tails.py) · [Exact Gram–Schmidt routine](mixed_address.py)

## Certificate

Set $s=n/128$. Choose as head the 128 positions divisible by $s$.
Let $r$ be the official evaluation root modulo $P$ and $\beta=r^s$. The head evaluation kernel is $J=\{h:\sum_jh_j\beta^j=0\bmod P\}$. A supplied reduced basis $D$ is verified by checking all congruences and $|\det D|=P$. The constant coordinate makes evaluation onto. The code solves $Dt=P e_0$ over the rationals, verifies that $t$ is integral, and checks $t_j\equiv t_0\beta^j\bmod P$ at all 128 positions. Thus $l=t/P$ is a genuine short dual column. A rotation of its readings gives another column of the same norm with multiplier $k_i=t_0\beta^i\bmod P$. Its entire congruence is verified again. For a pure nonzero head $h$, evaluation onto $\mathbb Z/P$ factors through $\mathbb Z[Y]/(Y^{128}+1,h)$. That quotient has order $|N(h)|$, so $P$ divides the field norm. In the coefficient metric, the dyadic Parseval identity and arithmetic–geometric mean give $q(h)^{128}\ge P^2>B^{128}$.

With tail $aX^u+bX^v$, the original congruence makes $k_i(ar^u+br^v)/P$ equal modulo integers to the negative inner product of the head with the corresponding rotated dual column. Since the head has squared norm at most $B$, Cauchy–Schwarz bounds this reading’s distance from an integer by $\sqrt{B}\,\|l\|$. We round the individual tail readings to the nearest point on a grid of modulus $M=2^{112}$. The combined error from rounding is at most $(|a|+|b|)/2\le\lfloor\sqrt B\rfloor$. The recorded integer $E$ includes this error and an upward bound for $M\sqrt{B}\,\|l\|$.

For $h$ selected channels and $d\in\{1,2\}$ tail sites, build a lattice with $d$ coefficient coordinates and $h$ modular readings. The $d$ generator rows carry scaled identity coordinates and the rounded readings. The other $h$ rows allow arbitrary multiples of $M$ in those readings. A qualifying tail yields a nonzero vector in this lattice of squared grade at most $B\,\mathrm{scale}^2+hE^2$. LLL proposes a basis. The verifier then checks the unimodular transformation and computes the Gram–Schmidt lower bound by exact leading Gram determinants. A strictly larger lower bound certifies absence. A failure of that particular test would leave the pair unresolved.

Rotating by a multiple of $s$ preserves the whole head and sends the first exceptional site $u$ to $u\bmod s$. The code explicitly visits every unordered physical pair $(u,v)$, constructs both possible anchored orders and takes a canonical representative. All wraparound signs are covered by the unrestricted integer amplitudes. A general signed rotation transfers the result to any single head class modulo $s$. It follows that each qualifying word needs at least three individual positions outside **each** chosen head when the certificate is complete.
