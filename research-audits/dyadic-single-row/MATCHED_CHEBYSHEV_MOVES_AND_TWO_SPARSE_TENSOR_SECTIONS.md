# Matched Chebyshev moves and two sparse tensor sections

A tower of positive binomial weights can have an unbounded number of levels below the single-packet threshold. When the successive coefficient ratios satisfy a Chebyshev recurrence, two explicitly computable integral multipliers suffice for the whole tower. Every original minimum has at most 16 occupied bottom packets in one of the two coordinate systems. One complete bottom ball gives the entire original first shell. The recurrence and both coordinate systems can be checked after acquiring the packets from the bare Gram and mark.

Let \(K=\mathbb Q(\xi)\) of dyadic degree \(n\), let \(2\le b<n\) divide \(n\), and write \(L=n/b=2^h\). Let \(X=\xi^j\) for an odd \(j\). The bottom field is \(E=\mathbb Q(X^L)\). Start with an arbitrary projective \(O_E\)-module \(P\) and a positive \(E\)-Hermitian form with normalized trace \(Q\). On \(M=O_K\otimes P\) let \(Q_0\) be its extended normalized trace. The \(L\) packets \(X^aP\), \(0\le a<L\), are integrally and \(Q_0\)-orthogonally summed, with identical metrics. Write \(\mu_B=\min_{z\in P\setminus0}Q(z)\).

The top form is obtained by multiplying the extended Hermitian form by the totally positive scalar
\[
 W=\prod_{i=0}^{h-1}p_i(\lambda_i+X^{2^i}+X^{-2^i}),
 \qquad p_i>0,\quad \lambda_i>2,\quad
 \lambda_{i+1}=\lambda_i^2-2.
\]
For bare acquisition take \(b\ge8\) and the primitive integral linear shapes of the hidden-move theorem, so every searched degree is at least 16; rational scale factors can be moved to the base. In an already given packet chart the proof only uses the displayed rational weights, allowing \(b=2,4\) as well. An exact matched tower to smaller \(b\) can also stop its bare search at degree 8 and include the remaining levels in the actual bottom Gram, using fixed-dimensional SVP there (or directly when \(n\le8\)). The \(\lambda_i\) have no common upper bound or required separation from two. For example any rational \(\lambda_0>2\) gives rational parameters at every level. A positive \(u<1\) with \(u+u^{-1}=\lambda_0\) may be irrational.

## Two lower bounds in the original module

Write \(\kappa=\prod_i p_i/u^{2^i}\), and put \(F_0=1+X+\cdots+X^{L-1}\). Telescoping the binary expansion of the geometric polynomial gives the field identity
\[
 \frac{W}{\kappa}
 =\prod_{i=0}^{h-1}|1+(uX)^{2^i}|^2
 =\left|\frac{1-(uX)^L}{1-uX}\right|^2 .
\]
For an actual bottom first \(z\), the top word \((1-X)z\) has squared cost at most
\[
     4\kappa\left(\frac{1+u^L}{1+u}\right)^2\mu_B\le4\kappa\mu_B.
\]
Indeed \(|1-v|/|1-uv|\le2/(1+u)\) on the unit circle: after cross multiplication the difference of the squares is a nonnegative multiple of \(1+\operatorname{Re}v\). These bounds act pointwise on a positive Hermitian form of any rank.

If \(u^L\le1/4\), then \(W/\kappa\ge(1-u^L)^2/(1+u)^2\) at every place. Comparison with the displayed incumbent bounds \(Q_0(x)\) by \(4(5/3)^2\mu_B<12\mu_B\) for every minimizer \(x\).

If \(u^L>1/4\), use \(|1+tv|^2=(1-t)^2+t|1+v|^2\) on the unit circle. Thus \(W/\kappa\ge u^{L-1}|F_0|^2>|F_0|^2/4\). Every minimizer now has \(Q_0(F_0x)\le16\mu_B\). The multiplier \(F_0\) belongs to \(O_K\) and is nonzero since \(X^L\ne1\).

Enumerate the ordinary packet ball \(0<Q_0(y)\le16\mu_B\). In the identity chart use \(x=y\); in the second chart solve \(F_0x=y\) over \(\mathbb Q\) and test membership in the actual integral \(M\). Reprice every surviving word by the original Gram, deduplicate, and keep all ties at the least grade. No index enumeration or numerical approximation to \(u\) is required.

## Acquisition and cost

Use the arithmetic shape tree and actual orthogonal packet test from the marked hidden-move theorem. Their recognition proofs require \(A_i>2|B_i|\) at each move; the subsequent four-candidate minimum test is a separate algorithm. Enumerate the \(O(n)\) choices of a global odd \(j\bmod 2n\); verify as field equalities that every acquired shape equals \(p_i(\lambda_i+X^{2^i}+X^{-2^i})\) with \(p_i=|B_i|\) and \(\lambda_i=A_i/p_i\). This allows changes of the written tap or its sign that leave the field element unchanged. Check the recurrence by rational arithmetic. Regroup the verified packets using the selected \(X\), which permutes them and acts by bottom units at wraps. The independently rotated atom orbits still give the same verified \(Q_0\)-orthogonal packet model for every scalar in the mark. The recognition tree prices all trials at bounded-error \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) at fixed ring rank \(r\), for original bit length \(\beta\). Keep the original basis and word maps. [Marked shape and packet acquisition](HIDDEN_SCALAR_MOVES_AND_MIXED_SHORTEST_WORDS_IN_TENSOR_SECTIONS.md) · [Unary tower predecessor](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md)

At an allowed terminal dimension \(rb=O_r(\log^2(2n))\), find the bottom minimum by exact SVP. For a fixed ball parameter \(C\), an integer \(k>2\sqrt C\) gives at most one word of \(Q\)-grade at most \(C\mu_B\) per class modulo \(kP\), by separation. One exact CVP per class and the grade test find all such words in \(2^{O_C(rb)}\operatorname{poly}(\beta,n)\) bit operations. Alternatively require the bottom chart to pass an independently priced complete-ball algorithm, including its recognition and all false trials. Every word of the extended ball has at most \(\lfloor C\rfloor\) nonzero packets. Choose their positions, assign elements of the complete bottom ball, and check the sum of the actual grades. If its list has size \(M_C\), the work is at most \((1+LM_C)^{O(C)}\operatorname{poly}(\beta,n)\). All recovered field elements and powers here have polynomial written height, by the shape-tree bounds and the explicit integer geometric polynomial. Use \(C=16\) for the exact recurrence. The complete-shell implication follows on every accepted chart with its verified model and complete bottom list.

## Nonuniform weights and growing base minima

The two certificates tolerate other weights on the same packet chart. Write \(\widetilde W\) for a positive matched weight, and let \(W'\) be the actual positive weight. If the ratio of the largest and smallest conjugate values of \(W'/\widetilde W\) is at most a fixed \(D\), the same comparisons applied to an actual minimizer put \(x\) or \(F_0x\) in the ordinary ball through \(16D\mu_B\). For a bare hidden-shape path, an input-only reference takes its first ratio \(\lambda_0\), tries all global odd taps and generates the remaining reference ratios by the recurrence. Rational \(p_i>0\) only affect the common scaling; set the reference scales to one. Compare the actual scalar product with the resulting reference by exact real algebraic comparisons. The recurrence doubles coefficient bit lengths at each step and the total degree is at most \(n\), so testing this particular reference costs polynomial bit time. If a model cannot be verified, this test supplies no answer on that branch. The bound is on the whole product and permits nonuniform per-level drift.

For the exact matched form the determinant calculation is particularly simple:
\[
  \operatorname{GM}(W/\kappa)=(1+u^n)^{2(1/b-1/n)} .
\]
Indeed \(X\) runs over all primitive \(2n\)-th roots, while \(X^L\) runs \(L\) times over the primitive \(2b\)-th roots. The scalar metric multiplier changes the squared determinant scale by its geometric mean, independently of the native rank. In the first case above \(W/\kappa\ge9/64\); in the second \(W/\kappa\ge |F_0|^2/4\) and \(F_0M\subset M\). Thus the normalized squared minimum on top is bounded above and below by absolute constant multiples of the normalized bottom minimum. A bounded spectral distortion \(D\) changes these comparisons by at most a factor \(D\).

In particular use the polynomial bank of unary enlarged split-window models at a growing bottom degree \(b\), with complete balls through \(25\mu_B\). Test candidate bottom models by their marked prescribed-generator isometries. The complete base ball is charged before any support choices. All exact matched towers, and the preceding perturbations with \(D\le25/16\), then admit complete original search. With \(b=2^{\lfloor(\log_2 n)/2\rfloor}\) the depth grows and the normalized top minima are \(\Theta(n^{1/4+\delta/2})\) for the fixed positive window exponent \(\delta\). This growth comes from the acquired base. The matched moves preserve its order across the unbounded tower. [Enlarged split windows and the \(25\mu_B\) ball](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#both-original-minima-above-the-square-root-scale) · [Bare marked model test](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)
