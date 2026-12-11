# Paying for projective residues along a dyadic field tower

Alexander Kolpakov

Let \(L\) have ring rank one over \(\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), with integral positive Gram matrix \(G\) and the integral isometry giving the scalar action. Write \(q(x)=x^\top Gx\), \(\mu=\min_{0\ne x\in L}q(x)\), and \(g(A)=\operatorname{covol}(A)^{2/\operatorname{rank}_{\mathbb Z}A}\) in the inherited metric. Let \(\beta\) denote the input bit length, including a supplied cap or budget when applicable. Fix a rational \(1<c<\sqrt{\mathrm e}\). All logarithms below have base two.

For a nonzero word \(w\), descend the standard tower from \(\mathbb Q(\zeta_{2n})\) to \(\mathbb Q(i)\). At each step let \(A\) be the current lattice, \(E\) the next field of degree \(d\), and \(C=A\cap Ew\). The parent has ordinary dimension \(2d\). Put
\[
 h(A,w)=\max\left(0,\left\lceil d\log\frac{g(C)}{c\,g(A)}\right\rceil\right),
 \qquad H(w)=\sum_{A\ \mathrm{on\ the\ path}} h(A,w).
 \tag{1}
\]
At a cap \(B\) and an integer budget \(T\), there is an input-only search covering every \(w\ne0\) with \(q(w)\le B\) and \(H(w)\le T\). The exhaustive search returns the cheapest word it found and the Gaussian sections covering these words. Its zero-error expected quantum time for \(T\le n^{O(1)}\) is
\[
                2^{\,T+O_c(\log^2(2n))}\operatorname{poly}(\beta).
 \tag{2}
\]
It returns a global minimum if one such word is a minimum. An unconditional choice of budgets, without an estimate of \(\mu\), gives the bounded-error expected quantum time
\[
  2^{O_c(\log^2(2n))}\max\left\{1,\frac{\mu}{c\,g(L)}\right\}^{n/4}
           \operatorname{poly}(\beta).
 \tag{3}
\]
The exhaustive zero-error version of (3) has exponent \(n/2\) on the ratio. The ratio can grow linearly in \(n\). General exact SVP in the ordinary dimension also remains available.

## Finding the next line in the given lattice

Let \(O=\mathcal O_E\) and \(\lambda=1-\zeta_{2d}\), of absolute norm two. For \(h=0\) use \(A\). For \(h\ge1\), enumerate all free rank-one direct summands \(\ell\) of \(A/\lambda^h A\) over \(O/\lambda^h\), and take the inverse images \(A_{\ell,h}\subset A\). The quotient is free of rank two. In a local basis its projective points have representatives \((1,t)\) for all \(t\), and \((t,1)\) for \(t\in\lambda O/\lambda^h\). Thus there are \(3\cdot2^{h-1}\), with \(h+O(1)\) bits per address. A basis modulo \(\lambda\) can be selected from the ordinary input generators over \(\mathbb F_2\). Its two lifts give a basis modulo \(\lambda^h\) by Nakayama and cardinality. Use \(h\) binary \(\lambda\)-digits for \(t\), and integer Hermite normal forms for the preimages. All this works when the global module is nonfree. [Projective residues and saturated directions](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

Each preimage has index \(2^h\) in ordinary dimension \(2d\), so
\[
                  g(A_{\ell,h})=2^{h/d}g(A).
 \tag{4}
\]
Saturation over \(O\) makes \(A/C\) projective, and the inclusion \(C\subset A\) splits. Its reduction gives one projective point at every positive depth, with \(A_{\ell,h}\cap Ew=C\). This uses the reduction of the entire saturated line and works for a word divisible by \(\lambda\) on that line.

On each preimage apply the intrinsic fixed-degree binary-form algorithm. Choose a fixed \(D_c\) with
\[
 c^{D_c}<\left(\prod_{j=0}^{D_c}\binom{D_c}{j}\right)^{1/(D_c+1)}.
\]
The first canonical filtration term of the lattice of binary forms of degree \(D_c\), with its Bombieri metric, consists of forms vanishing on every saturated line of squared determinant scale at most \(c\,g(A_{\ell,h})\). This follows by evaluation in the integral content ideal of the line; consequently the assertion applies even if its shortest Euclidean length exceeds that scale. The filtration subroutine acts at fixed ring rank \(D_c+1\). Compute a canonical ordinary basis of the term, select its first nonzero form, and factor on both projective coordinate charts over \(E\). There are at most \(D_c\) distinct \(E\)-roots. Extend each returned direction \(U\) to the original child \(A\cap U\) and discard it if \(g(A\cap U)>B\). For a winning direction (1) and (4) give the required intrinsic bound at \(h=h(A,w)\). [Fixed-degree filtration and intrinsic evaluation](../../BINARY_FORM_DESCENT.md) · [Canonical filtration with recognized failures](ALL_EQUAL_SLOPE_SUBSPACES.md)

At each node with remaining budget \(t\), try \(h=0,\ldots,t\) and continue with \(t-h\). Induction gives the claimed coverage. Every unary cyclotomic lattice is Euclidean semistable because its first canonical term is invariant under the irreducible scalar action. In particular every child has \(g(C)\ge g(A)\), and \(q(w)\ge g(C)\) for its nonzero words. This justifies the cap filter. At the Gaussian leaf an invariant metric is a scalar multiple of the coefficient metric on a fractional Gaussian ideal. Hence its squared minimum equals its squared determinant scale. Ordinary plane reduction supplies a minimizing word. Returning the surviving leaf bases and the physical cap gives a compressed cover; listing literally every point of these planar balls incurs its output cost. A cap can be omitted for minimum search under the path promise by using the squared length of an input basis vector.

There are \(s=\log(n/2)\) edges. Weak compositions of a budget at all depths give at most
\[
              (s+1)2^T(2D_c+2)^s\binom{T+s}{s}
 \tag{5}
\]
trials up to a constant factor. This also gives \(2^{O_c(T+\log^2(2n))}\operatorname{poly}(\beta)\) without a polynomial restriction on \(T\). The powers of \(\lambda\) and all finite preimages have polynomial bit length in \(n,\beta,h\). For uniformity over the descent, refresh each retained saturated child as an ordinary reduced or Hermite basis in the original coordinates. Its physical covolume is at most \(B^{\operatorname{rank} C/2}\), and the least eigenvalue of the written root Gram is at least \(2^{-\operatorname{poly}(\beta)}\). These bound all integral Plücker coordinates and the refreshed basis heights polynomially in bits. The auxiliary form has fixed degree, so its metric and its factored roots also have polynomial bit bounds per trial. Repeating recognized filtration failures gives (2) by linearity of expectation. [Basis and auxiliary-form bit bounds](../../BINARY_FORM_DESCENT.md#descent-and-total-running-time)

## Choosing the budget from the cap and finding the unknown minimum

For \(w\) through \(B\), put \(r_j=g(C_j)/g(A_j)\). Then \(r_j\ge1\) and \(\prod_j r_j=g(A_{\rm leaf})/g(L)\le B/g(L)\). If some \(r_j>c\), then \(\prod_{r_j>c}(r_j/c)\le B/(c\,g(L))\). Since \(d_j\le n/2\), (1) gives the all-word bound
\[
            H(w)\le s+\frac n2\log^+\frac{B}{c\,g(L)},
   \qquad \log^+x=\max(0,\log x).
 \tag{6}
\]
If all \(r_j\le c\), the exact budget is zero.

At stage \(j=0,1,\dots\) take \(B_j=\lfloor c\,g(L)2^{2j/n}\rfloor\) and \(T_j=s+j\). The floor follows by integer powering from \(B_j^n\le c^n\det(G)4^j\). Skip zero caps. Every word through \(B_j\) is now covered. Stop the exhaustive solver at its first nonempty cap and minimize across all surviving leaves. The first adequate stage satisfies \(j\le\lceil(n/2)\log^+(\mu/(c\,g(L)))\rceil\). The ordinary cube bound \(\mu\le n g(L)\) makes \(j=O(n\log(2n))\). Summing (2) gives the zero-error assertion.

For (3), encode a path by its \(s\) depths with sum at most \(T_j\), up to \(T_j\) residue bits, one chart bit per edge, and one root index per edge in a fixed sorted order. Invalid codes reject. For these stage budgets the total length is \(T_j+O_c(\log^2(2n))\). The predicate at integer threshold \(b\le B_j\) is a nonzero word on the selected Gaussian leaf with physical grade at most \(b\). Check the returned word in the original lattice and metric. If any such word exists, some code has a successful path. Cap the time of each recognized zero-error subroutine on that path at \(4(s+1)\) times a uniform upper bound on its expected running time, including any polynomial factorization step using randomness. The canonical choice of form and root indices makes the path independent of the run time. The probability of completing a valid path is at least \(3/4\). Thus the joint success mass of the uniform codes and all work registers is at least \(2^{-T_j-O_c(\log^2(2n))}\). On an empty ball it is zero. Defer measurements and apply amplitude amplification for unknown success probability to the verified physical witness flag. No simultaneous correctness assumption about other paths is needed. [Boyer, Brassard, Høyer and Tapp, quantum search with unknown multiplicity](https://arxiv.org/abs/quant-ph/9605034)

Use independent trials at successive stages with miss probability at most \(1/16\) on a nonempty cap, and retain the first detected word. Once the cap contains a word, each additional stage multiplies the main search cost by \(\sqrt2\); the geometric miss tail pays for these stages in expectation. One may cap the stages at the public upper bound \(B_j\ge n g(L)\) and repeat that last stage until detection. At the detected cap, integer-grade bisection with the same path budget recovers the minimum and a verified witness, allocating a fixed total failure probability below \(1/3\) across its \(O(\log(2+B_j))\) queries. The worst relevant stage and all height factors still satisfy the preceding bounds. This proves (3). The earlier filtration-index algorithm has ratio factor \((\mu/g(L))^{n/4}\) with \(2^{O((n\log n)^{8/9})}\) overhead; a separate trace algorithm gives quasipolynomial time through the larger constant \(1.733615\,g(L)\). [Filtration-index search](HN_DECODING_INDEX.md) · [Hybrid trace and line search](../../HYBRID_TRACE_LINE_SVP.md)

## A growing normalized minimum with one expensive lower edge

Take a dyadic \(m\asymp(\log n)^2/\log\log n\) for large dyadic \(n\). Counting unitary classes supplies polynomial-height canonical \(m\)-dimensional ideals \(I_m\) with \(g(I_m)=1\), \(\mu_m\ge c_0m\) for an absolute constant \(c_0>0\), and \(\operatorname{covol}(I_m\cap U)^2\ge m^{m/8}\exp(-O(m))\) for *every* standard half-field line \(U\). This is an existence choice of the bottom ideal. [Canonical class minima and input heights](../../IDEAL_CLASS_MINIMUM.md) · [Simultaneous lower bounds for individual field lines](ORTHOGONAL_LINE_LABEL_RANK.md)

Choose a fixed integer \(a\ge4\) with \(1+a^{-2}<c\). At \(D=2m,4m,\ldots,n\) let \(X_D=\zeta_{2D}\), \(X_D^2=X_{D/2}\), and form
\[
           I_D=(a+X_D)I_{D/2}\mathcal O_D
\]
with the ordinary normalized coefficient metric. Before multiplication the two \(I_{D/2}\) blocks are orthogonal. A word supported on one of them has cost multiplied by \(a^2+1\), by relative trace. A word supported on both has cost at least \(2(a-1)^2\mu_{D/2}>(a^2+1)\mu_{D/2}\), using the least singular value of multiplication by \(a+X_D\). Thus every minimum uses exactly one block. On that line the saturated intersection is its full block times \(a+X_D\). The determinant and the winning child give
\[
 \begin{split}
 g(I_D)&=(a^D+1)^{2/D}g(I_{D/2}),\\
 \frac{g(C)}{g(I_D)}&=(1+a^{-2})(1+a^{-D})^{-2/D}<c .
 \end{split}
\]
Consequently all upper steps have cost zero and
\[
        \frac{\mu_n}{g(I_n)}
          =\Theta_a\!\left(\mu_m(n/m)^{\log(1+a^{-2})}\right).
\]
The product of the factors \((1+a^{-D})^{-2/D}\) is uniformly bounded below. At degree \(m\), every half-field line has \(g(C)\ge m^{1/4}\exp(-O(1))\), so every winner pays \(\Omega(m\log m)\) in that one edge. The remaining path starting at degree \(m\) costs \(O(m\log m)\) by (6) and \(\mu_m\le m\). All extensions have polynomial input bit length by multiplication in the power basis. The resulting family has a growing power-law normalized minimum and the budgeted search with a sufficiently large fixed multiple of \(\log^2(2n)\) as its allowance returns an exact minimum on this family. Its coverage here follows from the displayed path bound. An unrestricted run using only the public cap can pay more. The stopping-field version of the earlier tower method also handles it by stopping at degree \(m\) and using ordinary exact SVP there. [Tower descent with a stopping field](../../TOWER_PANEL_TRANSFER.md)

On the same canonical class construction used directly at degree \(n\), every first half-field line would instead cost \(\Omega(n\log n)\) in (1). This limits the path-budget coverage criterion; other ways to find a winner can use additional information from the input.
