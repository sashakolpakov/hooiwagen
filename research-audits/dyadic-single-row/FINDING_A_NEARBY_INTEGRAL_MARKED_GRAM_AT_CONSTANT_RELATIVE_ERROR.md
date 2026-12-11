# Finding a nearby integral marked Gram at constant relative error

Let \(N=nr\), \(n\) dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta_{2n}]\). A rational positive Gram \(G\) and integral isometry \(J\) are given on \(\mathbb Z^N\), with the rational scalar representation \(K^r\). Put \(g=(\det G)^{1/N}\). Suppose an unknown positive integral unimodular Gram \(H\) on these same coordinates satisfies
\[
                  J^t H J=H,\qquad
          (1-\epsilon)H\preceq G/g\preceq(1+\epsilon)H,
          \qquad \epsilon\le1/(5\sqrt r).                         \tag{1}
\]
The Gram \(H\) itself can be recovered in bounded-error \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) time at fixed \(r\). The radius in (1) is independent of the field degree and the original bit length \(\beta\). Neither an isometry to a reference model nor any word of \(H\) is supplied. This extends the unary constant-error generator search and the smaller-radius independent-vector rounding methods. [Earlier integral-Gram recovery and gap test](RECOVERING_AN_INTEGRAL_CORE_AFTER_SMALL_METRIC_CHANGES.md)

## A lattice of bilinear forms with an integral trace metric

Use ordinary integer kernel computation to form a basis of
\[
      {\cal B}=\{B\in M_N(\mathbb Z):J^tBJ=B\}.
\]
Include nonsymmetric forms. Right multiplication \(B\mapsto BJ\) gives an integral action of \(R\). The rational identification \(B\mapsto G^{-1}B\) identifies the space with \(\operatorname{End}_K(K^r)\); its dimension is \(r^2\) over \(K\). For a positive marked Gram \(S\) define on this space the positive rational metric (for rational \(S\))
\[
       T_S(B,C)=\frac1n\operatorname{tr}_{\mathbb Q}
                              (S^{-1}B^t S^{-1} C).
\]
Here the trace is the ordinary matrix trace in dimension \(N\). This is the Frobenius inner product of \(S^{-1/2}BS^{-1/2}\) and \(S^{-1/2}CS^{-1/2}\), divided by \(n\). The action \(B\mapsto BJ\) is isometric since \(J S^{-1}J^t=S^{-1}\).

The important normalization is divisibility by \(n\). For \(B,C\in{\cal B}\), the matrix \(H^{-1}B^t H^{-1}C\) is an **integral endomorphism** commuting with \(J\), by unimodularity and invariance. Its \(K\)-linear trace belongs to \(O_K\): its eigenvalues at each field embedding are among eigenvalues of its integral ordinary matrix, and hence are algebraic integers. Its ordinary trace is the absolute field trace of its \(K\)-linear trace. In the power basis of \(O_K\), the absolute trace is \(n\) times the constant coefficient. Thus \(T_H\) is integral on the actual lattice \({\cal B}\). Every independent tuple of its vectors has a positive integral Gram determinant, giving length covolume at least one for every sublattice. No knowledge of \(H\) is needed to construct \({\cal B}\) and \(T_G\).

## One affine list query

By (1) both inverse factors in the Frobenius metric give
\[
 T_G(B,B)\ \ge\ [g(1+\epsilon)]^{-2}T_H(B,B).
\]
For example vectorize \(B\) and use the comparison of the two positive tensor products of inverse Grams. It follows that the minimum normalized length determinant of a nonzero sublattice of \(({\cal B},T_G)\) is at least \(1/[g(1+\epsilon)]\).

Take rational \(s>0\) with \(|gs-1|\le 1/(100\sqrt r)\), computed by approximating the positive \(N\)-th root of a rational. The form \(sG\) is an explicitly represented rational center in \({\cal B}_{\mathbb Q}\). The eigenvalues of \(G^{-1/2}HG^{-1/2}\) lie in \([1/(g(1+\epsilon)),1/(g(1-\epsilon))]\). Consequently
\[
    \|H-sG\|_{T_G}
        \le \frac{\sqrt r}{g}\left(\frac{\epsilon}{1-\epsilon}+|gs-1|\right).
\]
In units of the lower bound on normalized determinant, this is at most \(1.2(1/4+1/100)=0.312<1/3\). Apply the marked affine list algorithm, Theorem B(a), with \(\gamma=3\) in native rank \(r^2\). It returns the point in the guaranteed radius about this center whenever it exists, with the source algorithm's success convention. The guaranteed list has at most one point there. In particular the promised \(H\) is unique. Test every proposed answer for integrality in the original basis, symmetry, positivity, determinant one, the mark and (1). Homogeneous coordinates, saturation, targets and the metric are obtained by polynomial-bit rational matrix operations. Tests involving the positive algebraic scalar \(g\) use exact real algebraic comparisons, with the stated radius or a supplied rational smaller radius. [Primary module list algorithm, Theorem B](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=63) · [Affine list normalization](../../HIDDEN_BERNOULLI_FILTER_SVP.md#the-affine-ideal-query)

## What core recovery buys for exact optimization

If the output metric \(H\) has minimum squared length \(u\), every shortest word for \(G\) lies in the \(H\)-ball of squared radius
\[
                          \frac{1+\epsilon}{1-\epsilon}\,u .
\]
Compute \(G[x]\) on that complete list to obtain every tie for the original input. This step needs a priced ball algorithm on \(H\). A complete first-shell algorithm suffices by itself when the verified radius is below the next distinct grade. A tiny perturbation may split an existing tie.

For an explicit family, take \(H\) to be an unknown marked orthogonal sum of \(r\) unary reference lattices from the enlarged split-window construction with an input-computable polynomial-size bank of their models. Those models compute their entire balls through \(25\) times their respective minima and support marked isometry tests in any given basis. The references may be different. The input may have arbitrary \(J\)-invariant cross terms as long as (1) holds. Compute the ordinary orthogonal atoms of the recovered \(H\), and sum the atoms in each \(J\)-orbit. In a true unary summand a nonzero orbit span is the entire summand by rational irreducibility. Uniqueness of the finest orthogonal decomposition places each atom in one true summand, even with isometric copies. Verify the resulting integral direct sum and identify each summand by the marked isometry tests on the reference bank. For this family both recognition and complete ball search are charged.

Writing \(u\) for the least component minimum, the required \(H\)-radius squared is at most \(3u/2<2u\). Thus a candidate has just one occupied summand. Listing the component balls, transporting them to the original basis, and repricing gives the complete \(G\)-first shell; alternative candidate models must pass exact isometry tests. Choosing the super-square-root window family gives normalized squared minima of order \(n^{1/2+\delta}\) for a fixed \(\delta>0\), preserved up to fixed factors by (1). The construction proves recovery throughout a constant-width neighborhood of these reference metrics at fixed rank. Existence of a nearby tractable reference for every input is an additional question. [Enlarged windows and complete balls](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#both-original-minima-above-the-square-root-scale) · [Marked transfer of the models](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md) · [Orthogonal decomposition](../../INDECOMPOSABLE_REDUCTION.md)

The same calculation allows a known fixed positive integer \(d\) with \(dH^{-1}\) integral instead of unimodularity. If the determinant \(\Delta\) of \(H\) is known, set \(g=(\det G/\Delta)^{1/N}\). Now \(d^2T_H\) is integral, so the lower bound on normalized determinant becomes \(1/[d g(1+\epsilon)]\). Take \(\epsilon\le1/(5d\sqrt r)\) and \(|gs-1|\le1/(100d\sqrt r)\). The preceding estimate again puts \(H\) inside the guaranteed ball. If only \(d\) is known, every Smith factor of \(H\) divides \(d\), and \(\Delta\) divides \(d^N\). Try all positive divisors of \(d^N\), polynomially many in \(N\) for fixed \(d\), verifying determinants, the denominator condition and the scaled inequalities on each branch. This gives a list across possible normalizations. Each successful reference with its own priced complete ball solves the original metric by the same comparison.

There is a simple limit to replacing an arbitrary input by an easier unimodular metric this way. If \(G\) itself is integral unimodular, then \(g=1\) and for any \(0\le\epsilon<1\) the only integral unimodular \(H\) satisfying (1)'s two metric inequalities is \(G\). Indeed \(H^{-1}G-I\) is integral and diagonalizable over the reals, and all its eigenvalues have absolute value at most \(\epsilon<1\). A nonzero algebraic integer cannot have every conjugate of absolute value less than one. All eigenvalues are therefore zero, forcing equality. The reasoning applies after any integral change of basis. It concerns full-rank metrics on the same integral lattice; higher-dimensional tensor sections have no such unimodularity requirement.
