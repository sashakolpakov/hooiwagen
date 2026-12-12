# Intermediate block poles in the degree-32 inverse ideal

Use $p=193$ and $q=257$. In $K=\mathbb Q(\zeta_{64})$ choose either the one top $p$-site $r=11$ or both top sites $r=11,-1/11=35\pmod p$. In degree 16 select the $q$-site $121=11^2\pmod q$ and extend it to $K$, obtaining sites $11,-11$. Let $A$ be the product of the selected ideals. The two-top-site input is precisely cross-mask 1 of the previous experiment. We test one explicit centered sum of residue idempotents for each ideal and one previously certified shortest word from cross-mask 1. Its squared length is $36275/49601<1$. Every numerator is recorded in the output; the present check performs no shortest-vector search. [Three inputs and exact output](../../../code/research-audits/sparse-prime-charts/endogenous_pole_blocks.out) · [Executable](../../../code/research-audits/sparse-prime-charts/endogenous_pole_blocks.gp) · [Earlier minimum certificate](endogenous_cube_sites.md)

For each $e=2,4,8$, write $F=\mathbb Q(\zeta^e)$ with degree $d=32/e$ and $x=\sum_{j<e}\zeta^j w_j$. All three words have least scalar denominator $M=pq$ and actual denominator ideal $A$. Put $v=Mx$, $v_j=Mw_j$. At each selected $p$-site $r$, the other $e-1$ roots above its restriction $r^e$ are inactive. Finite Fourier inversion gives $v_j(r^e)=v(r)/(er^j)\ne0$ for **every** $j$. In the two-site input the selected sites have distinct restrictions at all three degrees. At $q$ the corresponding formula sums the contributions from its two roots in the same fiber and permits cancellation. The replay checks both formulas at each block and computes each actual denominator $((w_j)+O_F)^{-1}$ by ideal arithmetic.

| Sample | Squared energy | Denominator norm of even-indexed blocks | Denominator norm of odd-indexed blocks |
| --- | ---: | ---: | ---: |
| One $p$-site, centered idempotents | $119176/49601$ | $193\cdot257=49601$ | $193$ |
| Two $p$-sites, centered idempotents | $167075/49601$ | $193^2\cdot257=9572993$ | $193^2=37249$ |
| Two $p$-sites, prior minimum | $36275/49601$ | $9572993$ | $9572993$ |

The entries hold for every indicated block and all three values of $e$. Independently of the site labels, the program computes $C=A\cap O_F$ as the integer vectors whose embedded columns belong to the HNF for $A$. It verifies the prime factorization of $C$, inclusion $C O_K\subseteq A$, and the norm of that extension. Write $D_j=((w_j)+O_F)^{-1}$. Each $D_j$ divides $C$, and the nonzero ideal $(w_j)D_j$ has positive integer norm. The exact comparisons are
$$
  q_F(w_j)^d\ge |N_F(w_j)|^2\ge(N_FD_j)^{-2},\qquad
  q_K(x)=\sum_j q_F(w_j),\qquad
  q_K(x)^d (N_F C)^2\ge e^d.
$$
This checks the Fourier step and the block lower bound on actual fractional words, including a word below the cube length. It does not certify the asymptotic cube-shell event.
