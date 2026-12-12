# Exact audit of the relative-norm fold

The Chebyshev matrix agrees entry by entry with the product of the field conjugates for all four tested pairs of parent degree and fold. **Requiring the inverse difference of a child word to be integral loses actual shortest vectors.** It discards all 16 at degree 8 with a two-block fold and all 32 at degree 16 with a four-block fold. The published algorithm retains integral difference words and tests inverse-difference integrality after assembling the parent. That implementation passes these checks. [Norm-fold argument](../../../../CRITICAL_BAND_NORM_FOLDING.md) · [Independent exact replay](../../../../../code/research-audits/original-target-2026-12-05/continuation/acoustic-fold-audit/check.gp) · [Counts and witnesses](../../../../../code/research-audits/original-target-2026-12-05/continuation/acoustic-fold-audit/results.json)

## The rational matrix identity

Here $B=2^n$, $A=475$ at $n=8$ and $A=128555$ at $n=16$. Write $S$ for the negacyclic shift in parent coordinates, $D=I-S$, $G=AI-B(S+S^T)$ and $H=D^{-T}GD^{-1}/B$. Put $Y=X^m$, $d=n/m$, write $S_d$ for the child shift, and set $D_d=I-S_d$. Define $F_0=2$, $F_1=t$, $F_{j+1}=tF_j-F_{j-1}$. The relative norm of the symbol of $H$ acts on each block by the same rational matrix
$$
C=D_d^{-T}\big(F_m(A/B)I-S_d-S_d^T\big)D_d^{-1}.
$$
Indeed the product over the $m$ lifts of $Y$ of $t-X-X^{-1}$ is $F_m(t)-Y-Y^{-1}$, including multiplicities in the conjugates. Taking the quotient of this identity at $t=A/B$ and $t=2$ gives the displayed formula.

The replay constructs the signed permutation of the parent coefficients induced by every $X\mapsto X^{1+2dj}$ with $0≤j<m$, multiplies the conjugates of $H$, and compares every entry to the block matrix built from $C$. For both $m=2,4$ and both degrees, exact rational inertia also gives $C>0$ and $H-N(H)\succeq0$. Exact determinants satisfy $\det C=\det H$ and $\det G=(B^{n/2}F_{n/2}(A/B))^2$. These four matrix checks use a linear Chebyshev recurrence independent of the doubled-angle implementation.

## What child parity does to the complete ball

Every integer child difference word $v$ corresponds to $D_d^{-1}v\in D_d^{-1}\mathbb Z^d$. This coordinate vector is integral precisely when the coefficient sum of $v$ is even. The parent integrality test requires only that the combined difference word has even sum, so two or more odd blocks can occur together. We enumerated all integer child words of cost at most $2/m$ in $C$ and every physical parent word of cost at most $2B$ in $G$. For each parent, every block position was compared to the complete child list. In all four fixtures every listed child had cost strictly below the cutoff.

| $n$ | $m$ | Parent ball | Child ball | Fractional child coordinates | Such children occurring in a physical lift | Such children with no lift through cap | Physical words lost if integral child required | Shortest words lost |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 801 | 121 | 56 | 48 | 8 | 384 | 16 / 16 |
| 8 | 4 | 801 | 37 | 16 | 12 | 4 | 80 | 0 / 16 |
| 16 | 2 | 62,753 | 8,625 | 4,416 | 3,952 | 464 | 31,232 | 0 / 32 |
| 16 | 4 | 62,753 | 2,617 | 1,312 | 1,080 | 232 | 8,192 | 32 / 32 |

At degree 8 a physical shortest vector is $(2,3,3,3,2,1,0,-1)$ of squared cost 167. Its difference word is $(1,1,0,0,-1,-1,-1,-1)$. Both parity blocks equal $v=(1,0,-1,-1)$, for which $D_4^{-1}v=(3/2,3/2,1/2,-1/2)$ and $v^T C v=14013/65536<1$. Thus even the same fractional child can form both parts of a physically valid shortest vector. Other strictly affordable fractional candidates have no physical completion at this cutoff. For example $v=(-3,-2,0,2)$ at degree 8 with the two-block fold never occurs among the 801 parents. Removing each candidate after a verified failed completion preserves the shell; removing its entire parity class beforehand would discard it.

## Original scripts and scope

The original six degree-four determinant tests completed in 0.76 local wall seconds. The following intervals enclose the squared cutoff ratio in the folded child metric and the original metric, respectively. Every prescribed inequality passed. [Determinant script](../../../../../code/experiments/acoustic_fold_certificate.py)

| $n$ | $\log_2 B$ | Folded ratio | Original ratio |
|---:|---:|---:|---:|
| 256 | 51 | (1.144, 1.145] | (2.446, 2.447] |
| 256 | 256 | (96.853, 96.854] | (7.421, 7.422] |
| 512 | 102 | (1.282, 1.283] | (2.524, 2.525] |
| 512 | 512 | (107.992, 107.993] | (7.646, 7.647] |
| 1024 | 204 | (1.375, 1.376] | (2.572, 2.573] |
| 1024 | 1024 | (116.613, 116.614] | (7.805, 7.806] |

The original GP replay completed in 13.11 local wall seconds. Besides its two scalar comparisons, it tested five coupled tracks of degree 8. Its scalar child list contained only zero; the recovered and independently enumerated 40-dimensional parent balls agreed on 561 words, with minimum 2301 and 80 shortest vectors. The independent Chebyshev and parity replay took 6.45 seconds. Both GP replays used the repository's shared exact rational ellipsoid routine; the matrix construction and the parent-to-child projection check here are separate implementations. The runs completed with no timeout or failed assertion. They use supplied charts and classical enumeration. The larger six determinant tests check numerical hypotheses only. [Block recovery script](../../../../../code/experiments/acoustic_block_recovery.gp) · [Shared ellipsoid enumeration](../../../../../code/experiments/exact_gram_ball.gp)

From the repository root run

```sh
python3 experiments/acoustic_fold_certificate.py
gp -q -f -s 256M experiments/acoustic_block_recovery.gp
gp -q -f -s 256M research-audits/original-target-2026-12-05/continuation/acoustic-fold-audit/check.gp
```
