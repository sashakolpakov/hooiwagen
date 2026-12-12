# An inverse ideal at two split primes, compared with the coefficient cube

These are all eight scheduled fixtures. Use $n=16,32$, take the smallest two primes $p_1,p_2\equiv1\bmod 2n$, and take the least positive root $r_i$ of $X^n+1\bmod p_i$. At each prime select the two sites $r_i,-r_i$ (aligned) or $r_i,-1/r_i$ (crossed). Let $A$ be the product of the four selected prime ideals, and put $I=A^{-1}$ with ordinary squared coefficient norm. A mask bit denotes the crossed choice at the corresponding prime, with bit zero for the smaller prime. For each aligned or crossed type, the experiment uses one specified representative of its pair of conjugate allocations. [PARI/GP replay](../../../code/research-audits/sparse-prime-charts/endogenous_cube_sites.gp) · [Output](../../../code/research-audits/sparse-prime-charts/endogenous_cube_sites.out)

For the unit word the actual cofactor is $(1)/I=A$. The denominator ideal of the whole lattice is also $A$, since $\{a\in R:aA^{-1}\subset R\}=A$. Its least positive rational integer denominator is $p_1p_2$: at each $p_i$, the selected sites have valuation one, and each integer has the same valuation at every site over $p_i$. For any $w\in I$, its own denominator ideal $\mathfrak d(w)=((w)+R)^{-1}$ divides $A$. If $m$ is its least positive rational integer denominator, $p\mid m$, and $v=mw$, then the nonzero components of $v\bmod p$ at the split evaluation sites occur precisely at the primes above $p$ dividing $\mathfrak d(w)$. Indeed $m$ is squarefree and $v_P(v)=1+v_P(w)$ there. Thus the squared norm and actual denominator of each signed rotation can be checked by integer and residue arithmetic. The replay computes the denominator via ideal sums and independently derives its norm from these nonzero evaluations.

Let $\tau(\zeta)=-\zeta$ and $F=\mathbb Q(\zeta^2)$. Every site pair contributes $p^2$ to $NA$. For an aligned pair $A+\tau A$ contains its two valuation-one factors as an ideal factor, so the child cofactor $C$ contributes $p$ to $N_FC$ and the top defect $D=\tau A/(A+\tau A)$ has trivial $p$-part. For a crossed pair those two selected sites are disjoint from their sign translates, so the contribution is $p^2$ to $ND$ and one to $N_FC$. The replay verifies that $(AA^j)$ is extended from the child, the lower ideal is disjoint from its own sign translate, $C R=A+\tau A$, and $NA=(ND)(N_F C)^2$. The three gates are, in order, $(NA)^2<2^n$, $(ND)^2<2^n$, and $(N_FC)^2<2^{n/2}$, tested as integer inequalities.

| Degree | Split primes | Cross mask | Gates (original, top, child) | Exact squared minimum | Signed shell size |
| ---: | --- | ---: | --- | ---: | ---: |
| 16 | 97, 193 | 0 | no, yes, no | 1853/18721 | 32 |
| 16 | 97, 193 | 1 | no, no, no | 1853/18721 | 32 |
| 16 | 97, 193 | 2 | no, no, no | 1853/18721 | 32 |
| 16 | 97, 193 | 3 | no, no, yes | 1853/18721 | 32 |
| 32 | 193, 257 | 0 | no, yes, no | 22027/49601 | 64 |
| 32 | 193, 257 | 1 | no, yes, no | 36275/49601 | 128 |
| 32 | 193, 257 | 2 | no, no, yes | 32987/49601 | 64 |
| 32 | 193, 257 | 3 | no, no, yes | 34269/49601 | 64 |

The $2n$ signed coefficient axes have squared norm one in each lattice. Every scheduled minimum lies strictly below them and every shortest orbit has exact denominator ideal $A$. PARI's `qfminim` produces a candidate radius; an independent rational Fincke–Pohst search checks every signed vector through its exact radius, including equality, and compares the minimum and count. No other fixtures or degree extensions were used. These small primes and degrees do not realize the asymptotic prime-size regime $p\asymp n^4$ or a prescribed target index such as $\phi^n$. The computations establish the denominator model and the gate values; they furnish no positive instance with the cube's first shell.
