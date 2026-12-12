# A dense native obstruction to Schur cuts on paired differences

Consider a Cartesian chart at a paid pass of the rounded singleton transfer. Its records are pairs of actual disjoint physical paths \(x,y\) with the prescribed grades and interface states. With the chosen raw target absorbed in the right reading, write \(\Delta=s(x)-t(y)\) and \(z=(x+y,1)\). A Schur cut at degree \(d\) certifies an integral affine row \(a\) when

\[
 U_d[a]=\inf_{v_1,\ldots,v_d}
               \sum_{x,y}\left|\left(a+\sum_{j=1}^d\Delta^j v_j\right)\cdot z\right|^2<1.
\]

We bound this entire quadratic form on actual paired differences, including arbitrary vector-valued nuisance coefficients. The bound applies to an empty dense native chart on the same source on which the Schur moments are measured. [Schur algorithm](OVERFLOW_SCHUR_CUTS.md) · [Difference jets](OVERFLOW_DIFFERENCE_JETS.md)

## Polynomial mass on a centered physical cube

Suppose the chart contains all words \(z=(\sum_{i=1}^s\epsilon_i w_i,1)\), \(\epsilon_i\in\{-1,1\}\), from a Cartesian product of block sign choices with disjoint physical supports. For these words the raw difference is \(\sum_i h_i\epsilon_i\) with every \(h_i\ne0\). The target here is centered at zero. Set \(b_i=h_i/H\), where \(0<\beta\le |b_i|\le1\), for a common scale \(H\). For fixed coefficients \(a\), its physical restriction to this cube is \((a\cdot(w_i,0))_{i=1}^s\), and its affine constant is \(a\cdot(0,1)\).

Let \(X=\sum_i b_i\epsilon_i\). The restriction of any fitted expression is

\[
                       F(\epsilon)=P_0(X)+\sum_i\epsilon_i P_i(X),
\]

where \(P_i(0)=a\cdot(w_i,0)\) and \(P_0(0)=a\cdot(0,1)\). Rescaling raw powers by \(H\) does not change their coefficient freedom. Fix an index \(*\) and replace each \(P_i\) by \(P_i-b_iP_*/b_*\), adding \(XP_*/b_*\) to \(P_0\). This keeps \(F\), sets \(P_*=0\), and changes the constant row on the physical block coordinates only by a multiple of \(b\). Now \(P_0\) has degree at most \(d+1\), and all others have degree at most \(d\).

Assume \(s\ge d+2\), and put \(E=\|F\|_2\) under the uniform cube probability law. At top total degree \(m\le d+1\), let \(c_m\) be the coefficient of \(X^m\) in \(P_0\), and \(u_i\) the coefficient of \(X^{m-1}\) in \(P_i\). For a set \(S\) of \(m\) distinct indices the coefficient of its Walsh sign monomial is exactly

\[
 (m-1)!\left(\prod_{i\in S} b_i\right)
                     \left(m c_m+\sum_{i\in S}u_i/b_i\right).
\]

In a top-degree term the indices must be distinct since \(\epsilon_i^2=1\). This gives the displayed factorials. Lower total degrees cannot contribute. All Walsh coefficients have magnitude at most \(E\). Choose sets that swap \(i\) and \(*\) and share the other \(m-1\) sites. Since \(u_*=0\), subtraction bounds \(|u_i|\le2E\beta^{-m}\). Substitution then gives \(|c_m|\le3E\beta^{-m}\). Removing these top terms increases the bound on the residual \(L^2\) norm by at most a factor \((Cs/\beta)^{m+2}\), since \(|X|\le s\). Repeat down through \(m=1\), including separation of the \(u_i=P_i(0)\) at that last step. The remaining constant is \(P_0(0)\). For an absolute \(C\) this proves

\[
 \max\left\{|P_0(0)|,\max_i\left|P_i^{\mathrm{original}}(0)
                    -\frac{b_i}{b_*}P_*^{\mathrm{original}}(0)\right|\right\}
             \le (Cs/\beta)^{C(d+1)^2}\,\|F\|_2.               \tag{1}
\]

This is a lower bound on the complete paired vector fit. It makes no classification or independent-fit assumption about the children.

## A dimension bound for every integral cut, at any coefficient height

All \(2^s\) pairs of the block sign cube are actual records. A fit to the whole chart has at least the unnormalized loss on this cube. Thus (1) gives

\[
 U_d[(0,1)]\ge 2^s(Cs/\beta)^{-2C(d+1)^2}.
\]

If the right side exceeds one, no nonzero integral affine constant can be certified on the cube by this procedure. Every row with \(U_d[a]<1\) has zero affine constant and a physical block restriction at Euclidean distance at most

\[
 \varepsilon=\sqrt{s}\,2^{-s/2}(Cs/\beta)^{C(d+1)^2}
\]

from the line through the **integral** block raw row \(h=(h_i)\). This conclusion holds for each such row and uses no row height bound. In fact, if \(r\) of their block projections transverse to \(h\) are linearly independent, the integer wedge of the \(r\) rows with a primitive integral vector on the line through \(h\) is nonzero. Its Euclidean norm is at least one. It equals the norm of the wedge with the transverse projections, so it is at most \(\|h\|\varepsilon^r\). Hence for \(\varepsilon<1\) all cuts together have block rank at most

\[
                      1+\frac{\log\|h\|}{\log(1/\varepsilon)}.  \tag{2}
\]

For exact zero residual the proof yields only the raw line on these block coordinates. The obstruction also survives adaptive changes of integral affine coordinates, even when the lifted rows are rational off the current section. Start from the block lattice \(\Lambda_0=\{u\in\mathbb Z^s:h\cdot u=0\}\), of covolume \(\|h_{\mathrm{primitive}}\|\). In the native construction below, its image already lies in the original congruence lattice. A Schur row obtained from a gauge integral on the current affine section has integral value at the origin. Equation (1) makes that value zero, so the origin is retained inductively. On \(h^\perp\) the row has norm at most \(\varepsilon\), regardless of its denominators elsewhere.

Let \(\Lambda_i\) be the part of \(\Lambda_0\) surviving the previous cuts. The new row is integer-valued on \(\Lambda_i\). If it is nonzero there, its image is \(g\mathbb Z\) for an integer \(g\ge1\). The perpendicular spacing of its fibers in the real span of \(\Lambda_i\) is \(g/\|a|_{\operatorname{span}\Lambda_i}\|\). Therefore

\[
 \det(\Lambda_i\cap\ker a)
        =\det(\Lambda_i)\,\|a|_{\operatorname{span}\Lambda_i}\|/g
        \le \varepsilon\det(\Lambda_i).
\]

Every integral lattice has covolume at least one in its own span. This bounds the number of strict adaptive drops on the block lattice by \(\log\|h_{\mathrm{primitive}}\|/\log(1/\varepsilon)\), the same budget as (2). This argument uses the same measured Cartesian pair source throughout. Rebuilding the physical graph or its marginals so that the cube is absent changes the hypothesis.

## Actual dense native charts at written rounded scales

Take a dyadic degree \(n\) and a split prime in \([2^{n/4},2^{n/4+1})\) with \(\mu>n/64\) at the original root. The known norm-counting argument gives this on almost every prime in that interval, uniformly over primitive roots. Choose an input scale \(Q=2^J\) with \(J=\operatorname{polylog}(n)\). Use a deterministic physical midpoint and disjoint blocks in both halves, each of length

\[
                    \ell=2+\sum_{j=0}^J(j+1)=O((1+\log Q)^2).
\]

Use at most \(\lfloor n/256\rfloor\) sites on each half. Then there are \(s=\Theta(n/\ell)\) blocks for sufficiently large \(n\). Each block has \(2^\ell\) unit sign words, more than the product \(\prod_{j=0}^J 2\cdot2^j\) of rounded remainder alphabet sizes. After selecting the multiplier as below, group them by the tuple of rounded sums modulo \(2\cdot2^j\) at every scale \(2^j\le Q\). Take the half-difference \(w_i\) of two distinct words in a common group. The resulting nonzero ternary word has rounded tick zero modulo \(2^j\) at every scale. To verify this, rounding an odd-prime fraction on a unit signed digit has no half tie and is odd in the sign. The rounded linear sum on the half-difference is half the difference of the two rounded sums. Group acquisition enumerates only \(2^\ell\) signs per block.

We can also ensure that every possible block has a raw mismatch bounded away from zero on the needed scale. List the original residues of all nonzero ternary words on each written block, retaining repetitions if desired, and denote the library size by \(N_0\le n3^\ell\). All residues are nonzero because each word has cost at most \(\ell<\mu\). At a uniform nonzero multiplier \(t\), any one such residue \(u\) is uniformly mapped to \(tu\). Therefore the sum of bad assignment counts for conditions

\[
              |\operatorname{center}_p(tu)|<p/(16N_0)
\]

is less than one quarter of the full multiplier count. This also gives a deterministic selection. For each bad condition and any integer interval of multipliers, compute the number of qualifying residues by cyclic interval floor sums. In particular \(1[ut\bmod p<c]=\lfloor ut/p\rfloor-\lfloor(ut-c)/p\rfloor\). Recursively bisect the multiplier interval, keeping a half whose sum of bad counts per integer does not increase. The final singleton is good for the entire library. All floor sums have Euclidean-algorithm cost polynomial in \(\log p\); the procedure uses \(N_0\operatorname{poly}(\log p)\) arithmetic work. Use the corresponding centered row as the actual original check before forming the rounded groups.

The Cartesian sign cube of the \(w_i\) has exact grade \(B=\sum_i q(w_i)\) between \(s\) and \(n/128<\mu\). Its words all lie in the actual reached chart at bridge tick zero and terminal tick zero, with the exact individual grades determined by the blocks. To see survival through every earlier guard, use induction on the rounded scale. Every path is generated from its preceding live states. Its complete physical negative reaches the same terminal tick zero and has opposite raw error. The attained terminal envelope therefore meets native target zero. This also certifies the indicated bridge and raw target zero are actually considered by the paired continuation. The chart has no native word, by \(B<\mu\).

At any of these scales \(Q'\), the actual raw error \(h_i\) of block \(w_i\) is \(Q'A(w_i)-p\sum z_j\) with \(\sum z_j\) a multiple of \(Q'\). Thus \(|h_i|\ge Q'|\operatorname{center}_p(t\sigma(w_i))|\), while rounding error gives \(|h_i|\le p\ell/2\). With \(H=p\ell\) we may take \(\beta=1/(16N_0\ell)\). On the cube the actual paired difference is precisely \(\sum_i \epsilon_i h_i\), since the rounding errors are odd on these digits. Also \(h_i\equiv Q't\sigma(w_i)\bmod p\), so the starting block lattice of the adaptive argument is native. For \(d,\log Q=\operatorname{polylog}(n)\), we have \((d+1)^2\log(Cs/\beta)=o(s)\). The constant separator bound is exponential in \(s\), \(\varepsilon=2^{-(1/2-o(1))s}\), and (2) bounds the entire cut rank on the block span by \(O(\ell)\). All selected cuts restrict homogeneously there. Their common rational section has dimension at least \(s-O(\ell)\), also after imposing the original full-rank native congruence. A small enough absolute ratio of \((d+1)^2\log(Cs/\beta)\) to \(s\) gives the same exponential conclusion with a weaker exponential constant, including degrees of order \(\sqrt{n/\log n}\) for constant \(\ell\). This is a statement about the Schur continuation before the remaining exact energy search. Larger polynomial degrees, different physical restrictions and other arithmetic certificates remain separate possibilities.

Construction costs \(2^{O(\ell)}\operatorname{poly}(n,J,\log p)\), including the multiplier and the grouped physical blocks. The chart can be queried in the standard paired pass. If its first overflow is at any scale through \(Q\), the same cube already lies in that actual overflow chart. A declared cap \(B\) forces first overflow at scale one: at a central cut all grades \(0,\ldots,B\) are achievable on both sides and all states are live. The construction does not assert that a larger prescribed cap will overflow by \(Q\). It also does not impose the cube on a source with additional incompatible physical cuts. [Rounded guard](NATIVE_INTERVAL_REFINEMENT.md) · [Dense prime count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Exact paired replay

On the degree-32 input \(p=79228162514264337593544297601\), \(\omega=10036722331269305444635444603\), the replay forms six independent five-site blocks at written scale two and multiplier one. Their actual combined grade is seven. The norm bound excludes the grade, and the live cap eight gives first overflow at scale two with width and generated width 15. All 64 signs of the block cube trace through the same midpoint state, terminal tick zero and raw target zero in the actual stored graph. Their paired integer differences are distinct and nonzero.

Exact Schur elimination gives constant-row residuals approximately \(64,30.8996,30.8996,13.5918,13.5918\) on just the cube at degrees zero through four. The restriction has one-dimensional exact kernel at each positive degree tested. The replay also builds the full paired moment Gram of the same chart from the original marginal transfers. Its 32,313,600 actual pairs give a degree-two constant-row value approximately 20,535,228.4. All comparisons to one and all ranks are checked exactly. The fixture has a separate inexpensive norm rejection. [Replay](../code/experiments/schur_difference_cube_limit.py)
