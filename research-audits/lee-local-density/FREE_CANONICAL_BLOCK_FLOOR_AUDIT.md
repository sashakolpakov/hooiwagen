# Independent check of the free rank-two coefficient-norm reduction

The conversion preserves the first-minimum decision gap of the block-floor reduction at the same dyadic degree. Its output consists of two integral columns in $R^2$, with $R=\mathbb Z[X]/(X^n+1)$. The rotations of the columns generate the lattice, and the objective is the sum of the squares of the $2n$ ordinary coefficients. All output coefficients and the numerical squared cutoff have polynomial size in $n$.

This audit checks the version with the explicit idempotent construction, SHA-256 `9e2985e7430444f6da8433251a9191d31146b8232ec2266b445e49df5379323f`. Its block-floor input is `61a19f325088b09fff03e290e5656c76091a29163c27480a6cd2d8565ae4c9d6`. The earlier independent audit verifies the probability of completing an assignment and the handling of homogeneous competitors and incorrect tags. [Free canonical construction](FREE_CANONICAL_BLOCK_FLOOR.md) · [Block-floor proof audit](BLOCK_FLOOR_FIRST_MINIMUM_AUDIT.md)

## Enlarging the tag module

Write $I=\ker D_Q\cap\ker S$, $c=2p$, $h=d+a$. The odd-prime checks have total residue degree $l$. Modular CRT constructs $u\in R$ with the prescribed binary word and odd syndromes, including over degree-two residue fields. Modulo $cR$ one may take all coefficients of $u$ bounded by $c$. For integral $y$, the conditions on $x$ say exactly $x-uy\in I$. Extend this parameterization to $x=i+uy$, $i\in I, y\in I^{-1}$.

Set $W_I=Q+l\lceil\log_2p\rceil$. For nonintegral $y\in I^{-1}$ its denominator ideal contains $I$, so its norm is greater than one and at most $2^{W_I}$. The sharp denominator-energy inequality gives $\|y\|^2\ge n/(4W_I)>5$ under the finite guard $n>20W_I$. Since $h+1\le5a$, its tag energy alone exceeds $h+1$ under every metric below. The guard holds eventually because $Q=O(d^2)$, $l=O(d)$, $p\le n^{4/3-\epsilon}$, and $d\le n^{\epsilon/100}$. The energy bound works even when both $y$ and $x$ are fractional. [Dyadic denominator-energy inequality](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

## Computing the two columns

Let $P=\ker S$, $\delta=1-X^Q$. The parity ideal is $\delta R$, supported over two, while $P$ is supported over $p$. Thus $I=\delta P$. In $R/pR$ take $e=1$ on the selected irreducible factors and zero on the complement. This idempotent is computable with one polynomial extended gcd between the product of the selected factors and the complementary factor of $X^n+1$. Separability follows from $p\nmid 2n$. Lift each coefficient of $e$ to $[0,p-1]$. Then $P=(p,1-e)$ and $e/p\in P^{-1}$ since $e(1-e)\in pR$.

The columns and inverse of the matrix below give both inclusions in the basis claim.

\[
 M=\begin{pmatrix}p&1-e\\-1&e/p\end{pmatrix},\qquad
 M^{-1}=\begin{pmatrix}e/p&e-1\\1&p\end{pmatrix}.
\]

The two columns belong to $P\oplus P^{-1}$, their determinant is one, and both rows of $M^{-1}$ take $P\oplus P^{-1}$ into $R$, by ideal multiplication. Multiplying the rows of $M$ by $\delta,\delta^{-1}$ gives an $R$-basis of $I\oplus I^{-1}$. The identity $2\delta^{-1}=\sum_{j=0}^{n/Q-1}X^{jQ}$ proves that $c$ clears every denominator. Applying $x=i+uy$ preserves this bound.

The alternative Bézout basis also works. Take $g\equiv1-X^Q\pmod2$ and $g\bmod p$ equal to the product of the selected irreducibles. Then $I=(c,g)$. If $cA+gB=1$ with $A,B\in I^{-1}$, the columns $(c,-B),(g,A)$ have inverse rows $(A,-g),(B,c)$, integral on $I\oplus I^{-1}$. Replacing $B$ by $B-ct$, $A$ by $A+gt$, $t\in R$, gives $\|B\|_\infty\le c/2$, $\|A\|_\infty=O(nc+1)$ by coefficientwise rounding. The explicit idempotent basis already prices the construction without needing this alternative.

## Decision gap in the coefficient metric

Write $Q_0=\|x\|^2+a\|y\|^2$, $E=\sum_{j\in\mathcal E}X^j$, $F=WA_0+A_1$, $U=Ex-Fy/2$, and $L=1+|\mathcal E|+\|F\|_1$. The identity $D_1=2\langle x,U\rangle$ follows from orthogonal signed rotations and holds with the one-sided sum $E$ as written. We have $\|U\|\le L\sqrt{Q_0}$, $|D_1|\le2LQ_0$. Take

\[
 \theta=\frac{1}{32(1+L)^2(h+1)},\quad w=\left\lceil\frac{32(2a+1)}{\theta}\right\rceil,
 \quad b'=\frac{\lceil\sqrt{aw^2}\rceil}{w}.
\]

The output map is $(x,y)\mapsto(x+\theta U,b'y)$. It is injective since $\theta\|E\|_1<1$. Its squared norm equals $Q_0+\theta D_1+\theta^2\|U\|^2+(b'^2-a)\|y\|^2$, with $0\le b'^2-a\le(2\sqrt a+1)/w\le\theta/32$.

Fractional tags are excluded by $b'^2\|y\|^2>h+1$. Integer tags give integer base grades. Grades at least $h+1$ cost at least $(1-2L\theta)(h+1)>h+3/4$. After the primary construction's tag screen, every remaining nonzero word through base grade $h$ has grade $h$ and $\|y\|^2=1$. On those words the two nonnegative error terms sum to less than $\theta/16$. For an independent-set target $b_*\ge1$, the cutoff $T=h-\theta(Ws+b_*)+\theta/2$ therefore retains a completed YES witness. Every NO word costs at least $T+\theta/2$. This argument also covers missing assignments in the sampled syndromes on NO inputs. The claim is a gap in first-minimum value. The quadratic remainder can distinguish tied floor words.

Integral output follows by multiplying both final columns by $D=2cw\,\mathrm{den}(\theta)$. The integer cutoff is $\lfloor D^2T\rfloor$, which gives the same decision because the scaled squared energies are integers. For fixed $\epsilon$, $h=O_\epsilon(s)$, $W=O_\epsilon(s^3)$, $L=O_\epsilon(s^4)$, where $s$ is the vertex count. Thus $\theta/h=\Omega_\epsilon(s^{-10})$ is a lower bound up to an absolute constant for the relative squared separation. The multiplier $D$ is numerically polynomial in $n$. Starting from the bounded CRT representatives, each negacyclic product of two coefficient vectors with sup norms $a_1,a_2$ has sup norm at most $na_1a_2$. A fixed number of such products forms the output columns. This bounds the values of the written coefficients, in addition to the bit cost of the polynomial operations.

## Scope of the conclusion

For every admissible $n,p$ the conversion is unconditional. A uniform one-sided randomized polynomial-time reduction for growing Independent Set inputs uses the stated prime-supply hypothesis. Specifically, for fixed $0<\epsilon\le1/4$ and $d$ the least dyadic integer at least $\max(8,16s/\epsilon)$, it requires a dyadic $d^{100/\epsilon}\le n\le s^{C_\epsilon}$ and prime $p\equiv\pm1\bmod 2n$ with $p\le n^{4/3-\epsilon}$ for every sufficiently large $s$. Under this hypothesis a uniform bounded-error quantum quasipolynomial solver for the canonical rank-two instances would put NP in bounded-error quantum quasipolynomial time. Uniform prime supply remains open. The peer's degree-128 fixtures address finite algebra and first-shell calculations. They were outside this proof audit and were not rerun. [Prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md) · [Finite checks](free-rank-two/README.md)
