# Conditional first-minimum hardness for two integral cyclotomic generators

Under the prime-supply hypothesis of the [block-floor reduction](BLOCK_FLOOR_FIRST_MINIMUM.md), Independent Set has a one-sided randomized polynomial-time many-one reduction to Euclidean shortest-vector decision on **free rank-two modules over a power-of-two cyclotomic ring, specified by two generators in the ordinary coefficient norm**. Every output coefficient and the numerical squared cutoff are bounded by a fixed polynomial in the output degree. The reduction retains the original degree. Under Chowla's least-prime conjecture the hypothesis holds. A bounded-error quantum quasipolynomial algorithm for these instances would then place NP in bounded-error quantum quasipolynomial time. The uniform prime supply is still open. [Prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)

## Keeping the inexpensive tags integral

Use the notation of the primary reduction, with $R=\mathbb Z[X]/(X^n+1)$, coefficient norm $\|\cdot\|$, and $h=d+a$. Put
\[
 I=\ker D_Q\cap\ker S,\qquad c=2p.
\]
The two congruences are coprime. Choose $u\in R$ with $D_Q(u)=V$ and $S(u)=b$, giving the old module $x=i+uy$, $i\in I$, $y\in R$. Lifting $V$ mod 2 and the syndrome mod $p$ first, and then using integer CRT coefficientwise, gives coefficients of magnitude at most $c$. The syndrome lift exists in the reciprocal case as well. The selected roots have distinct minimal polynomials of degree two, and evaluation onto each residue field is surjective.

Enlarge the tag module and retain the same formula:
\[
        (x,y)=(i+uy,y),\qquad (i,y)\in I\oplus I^{-1}.
\]
We have $[R:I]\le 2^Q p^l$, so $\log_2[R:I]\le Q+l\log_2p=o(n)$ uniformly in the parameter range. For $y\in I^{-1}\setminus R$ the denominator ideal $\{v\in R:vy\in R\}$ contains $I$. The [dyadic denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md) gives $\|y\|^2\ge n/(4\log_2 [R:I])$ for these indices. Consequently $a\|y\|^2>h+1$ for all sufficiently large source sizes. The explicit check $n>20(Q+l\lceil\log_2 p\rceil)$ suffices since $a>d/3$ and $h+1\le5a$. Finite small source sizes can be decided directly. Every integral tag leaves exactly the original module condition on $x$.

## Two generators, with coefficient heights priced

There is a direct formula. Write $\delta=1-X^Q$ and $P_{\rm odd}=\ker S$. Then $I=\delta P_{\rm odd}$ since the odd and dyadic ideals are coprime. In $R/pR$, form the idempotent $e$ which is one on the selected irreducible factors and zero on the others. Lift it to coefficients from $0$ to $p-1$. This uses polynomial CRT, also for the reciprocal factors. We have $P_{\rm odd}=(p,1-e)$, and $e/p$ belongs to its inverse because $e(1-e)\equiv0\bmod pR$. Thus the following matrix and its inverse give explicit free coordinates on $P_{\rm odd}\oplus P_{\rm odd}^{-1}$:
\[
   \begin{pmatrix}p&1-e\\-1&e/p\end{pmatrix},
   \qquad \begin{pmatrix}e/p&e-1\\1&p\end{pmatrix}.
\]
Multiplication of the two rows of the first matrix by $\delta$ and $\delta^{-1}$ respectively gives a basis of $I\oplus I^{-1}$. Here $2\delta^{-1}=\sum_{j=0}^{n/Q-1} X^{jQ}$. In particular $2p$ clears every denominator and the coefficients have polynomial numerical magnitude. Apply the shear $(i,y)\mapsto(i+uy,y)$ to the resulting columns. This formula constructs the basis without ideal inversion or a class-group computation.

The same freeness check can be performed using an arbitrary two-generator presentation of $I$, as follows.

Choose $g\bmod c$ to equal $1-X^Q$ modulo 2 and the product of the selected monic irreducible factors of $X^n+1$ modulo $p$. Take bounded integer representatives. Then $I=(c,g)$. At 2 the factor $1-X^Q$ has dyadic valuation $Q<n$ and adding a multiple of 2 preserves that valuation. At $p$ the polynomial $X^n+1$ is separable. The ideal $(c,g)$ keeps each selected prime to its first power and no other prime there. Outside $2p$, $c$ is a unit.

Compute $A,B\in I^{-1}$ with $cA+gB=1$. The identity $cI^{-1}+gI^{-1}=R$ ensures existence. To compute the inverse ideal one can impose $cz,gz\in R$ in the coefficient basis, and solve for $cA+gB=1$ by integer linear algebra. All these computations have polynomial bit cost. As $I^{-1}\subseteq c^{-1}R$, reducing the coefficients of $B$ modulo $cR$ and adjusting $A$ by the corresponding multiple of $g$ preserves the equation and membership. This leaves $|B_j|\le c/2$ and $|A_j|=O(nc+1)$ from $A=(1-gB)/c$. The explicit free basis of $I\oplus I^{-1}$ is
\[
           P=\begin{pmatrix}c&g\\-B&A\end{pmatrix},\qquad
           P^{-1}=\begin{pmatrix}A&-g\\B&c\end{pmatrix}.
\]
The inverse has integral outputs on $I\oplus I^{-1}$, and the two columns of $P$ are in that module. Apply the shear $(i,y)\mapsto(i+uy,y)$ to these columns. Their coefficients are in $c^{-1}R$ and have polynomial numerical magnitude, including all negacyclic products.

## An explicit Euclidean realization of the score

Let $A_0,A_1$ be the two indicator polynomials of the primary construction, and $\mathcal E$ its edge lags. Write
\[
   E=\sum_{j\in\mathcal E}X^j,\quad F=WA_0+A_1,\quad
   U(x,y)=Ex-Fy/2 .
\]
The old integer score is exactly $D_1=2\langle x,U(x,y)\rangle$. With $Q_0=\|x\|^2+a\|y\|^2$ and integer $L=1+|\mathcal E|+\|F\|_1$, we have $\|U\|\le L\sqrt{Q_0}$ and $|D_1|\le 2LQ_0$ on the full real space. Choose
\[
 \theta=[32(1+L)^2(h+1)]^{-1},\qquad
 w=\lceil32(2a+1)/\theta\rceil,\qquad
 b'=\lceil\sqrt{a w^2}\rceil/w .
\]
Integer square root suffices, and $0\le b'^2-a\le\theta/32$. Apply the triangular field-linear map
\[
       (x,y)\longmapsto (x+\theta U(x,y),\ b'y).
\]
It is injective as $\theta\|E\|_1<1$. Its exact squared coefficient norm is
\[
 Q_0+\theta D_1+\theta^2\|U\|^2+(b'^2-a)\|y\|^2 .
\]
Fractional tags have energy at least $b'^2\|y\|^2>h+1$. On integral tags every base grade $Q_0\ge h+1$ has new energy at least $(1-2L\theta)(h+1)>h+3/4$. The earlier tag screening ensures that every remaining nonzero word through base grade $h$ has a root tag and is a normalized floor word up to rotation.

For a requested independent-set size $b_*$ put $T=h-\theta(Ws+b_*)+\theta/2$. On a successful YES draw the primary score gives $D_1\le -Ws-b_*$ on a floor witness. Its extra squared cost is at most $\theta^2 L^2 h+\theta/32<\theta/16$, strictly inside $T$. On a NO input the integer score on every floor word is at least $-Ws-b_*+1$, including syndromes missing some assignments. The higher-grade and fractional-tag bounds already exceed $T$. The extra squared terms are nonnegative, so NO has squared minimum at least $T+\theta/2$. Early rejections use a fixed free canonical NO instance, for example $2R^2$ at squared cutoff one.

Finally apply this map to the two sheared columns of $P$, multiply both by $D=2cw\,\mathrm{den}(\theta)$, and use integer cutoff $\lfloor D^2T\rfloor$. The two resulting integral columns are an $R$-basis of their image. All scalar parameters have polynomial numerical size, all intermediate polynomials have degree below $n$ after reduction, and the number of negacyclic multiplications in forming the columns is constant. These facts give the asserted polynomial numerical bound. The YES and NO estimates give a squared relative gap of order at least $\theta/h$, which is $\Omega_\epsilon(s^{-10})$ with the displayed constants. This gap is independent of whether ties between multiple original minimizers are preserved.

The two-generator result concerns the conditional dyadic construction. Liu, Feng and Pan obtain a deterministic unconditional reduction at varying odd prime conductors. [Liu, Feng and Pan, rank-two theorem](https://arxiv.org/abs/2609.01469v2)

## A degree-128 replay using the two output columns

Take $p=257$, $Q=d=2$, $a=1$, one check at $X=3$, and $u=1+X$, whose syndrome is four. The odd check ideal and the parity ideal together have index $4\cdot257$. The inequality $(4\cdot257)^{12}<2^{128}$ gives squared norm greater than three for every fractional tag. The exact minimum among these tags is $2556/257$ by an independent finite enumeration. This fixture can use the sharper threshold three because $b'=1$ and the desired minimum is strictly below three.

A zero tag would require even parity in each lane and a zero odd syndrome. Through cost three the only possible nonzero words with those parities are signed pairs on different sites, which the odd check detects. A nonzero even tag would have squared norm two and require $x=0$, again impossible since the tag syndrome is nonzero. For odd tags the cutoff requires a unit tag and one signed site per parity block. Normalize the tag to one. All $128^2$ choices are tested, and exactly 64 have syndrome four. Choose the map $(x,y)\mapsto(x-Fy/128,y)$, with $F=4(1+X^2)+X^j$ and $j=0$ or $2$. Its least singular value is at least $1-9/128$, so integral base grades of four or more stay above three. The 64 remaining normalized physical words are priced using exact integers. In both outputs the program also solves for their free coordinates by the adjugate of the generated two-by-two matrix and verifies reconstruction.

The common integral scale is $128\cdot514$. Each preference has squared minimum **12,658,422,948**, attained by 256 signed rotations. For $j=0$ the normalized first coordinate before the shear is $1+X$, and for $j=2$ it is $X^2+X^{183}$ in $R_{128}$. The largest absolute generator coefficient is 19,704,597 across the two inputs. The dyadic small-degree example with $Q=32$ used in the earlier reduction has a fractional tag of squared norm one; it does not have the exclusion used here. [Two-column first-shell replay](../../../code/research-audits/lee-local-density/free-rank-two/check_canonical_first_shell.py) · [Independent inverse-ideal and tag computations](free-rank-two/README.md)
