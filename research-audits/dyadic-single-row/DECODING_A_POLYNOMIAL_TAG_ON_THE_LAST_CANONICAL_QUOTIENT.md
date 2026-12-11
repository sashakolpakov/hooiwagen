# Decoding a polynomial tag on the last canonical quotient

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\) dyadic, and let \(h\ge1\) be fixed. A scalar \(x\in K\) has tag \(w(x)=(1,\phi(x))\), where \(\phi(x)=(x,\ldots,x^h)^{\mathsf T}\). Suppose an acquired positive definite Hermitian metric \(Q\) over \(K\) certifies the **mean** bound
\[
                   \operatorname{av}_{\sigma} w(\sigma x)^*Q_\sigma
                      w(\sigma x)\le 1
\]
on every protected original word. Here \(w(x)\) is a column vector. Choose an actual source anchor \(a\). Let \(\Gamma_0\subset K^h\) be the \(R\)-span of the differences \(\phi(x)-\phi(a)\) over the applicable source, and suppose its full-rank basis has been acquired. A known superlattice containing the differences works as well, with its own scale. For an infinite affine additive source \(a+A\subset K\) with \(A\ne0\), the true difference lattice has rank \(h\). One can acquire it in \(n^{O(h)}\operatorname{poly}(\beta)\) by ordinary integer Newton differences through degree \(h\) in an actual basis of \(A\), followed by closure under the mark. The values on \(h+1\) distinct integer multiples of a single nonzero source direction prove full field rank by Vandermonde interpolation. For a general scalar reading, complete root-to-word inversion and all costs of reader and metric formation remain part of the algorithm.

Write \(B=Q_{2:h+1,2:h+1}\), \(b=Q_{2:h+1,1}\), \(c=-B^{-1}b\) and \(s=Q_{11}-b^*B^{-1}b>0\). Completing the square gives the bound \(q_B(\phi(x)-c)\le R_0^2=1-\operatorname{av}(s)\), where \(q_B\) is the mean of the local squared \(B\)-norms. A negative \(R_0^2\) excludes protected points and equality fixes \(\phi(x)=c\). Work at positive \(R_0^2\).

## One quotient gives a finite list of original roots

Compute the [canonical filtration](ALL_EQUAL_SLOPE_SUBSPACES.md) of \((\Gamma_0,B)\). Let \(P\) be the field-linear quotient map by its penultimate rational term, with the zero subspace used if the filtration has only one term. Its final quotient \(N=P\Gamma_0\) has its rational quotient metric, native rank \(1\le k\le h\), and least squared scale \(\lambda\) equal to its normalized squared determinant. In particular \(\lambda\ge g_B(\Gamma_0)\). A protected scalar gives a point
\[
       P(\phi(x)-\phi(a))\in N,\qquad
       \big\| P(\phi(x)-\phi(a))-P(c-\phi(a))\big\|^2\le R_0^2 .
\]
For fixed rational \(\gamma>1\), if \(R_0^2\le\lambda/\gamma^2\), apply the arbitrary-center [Theorem B(a) with its list-size and precision contract](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414). It returns a list containing the projected value for every protected scalar. At \(k=1\), use instead the [complete unary affine decoder](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md) for the larger range \(R_0^2\le2\lambda\). The metric on the quotient is obtained by rational orthogonal projection and the image lattice by normal forms in its true module. Invariance under the scalar mark makes the rational quotient \(K\)-linear; it need not be globally free as a lattice.

Choose a nonzero \(K\)-functional \(l\) on the quotient vector space. For each returned value \(y\), solve
\[
                   lP\phi(X)=l\bigl(y+P\phi(a)\bigr)
\]
over \(K\). The left side is nonconstant: \(lP\ne0\), and the monomials \(X,\ldots,X^h\) are independent. There are at most \(h\) field roots per listed value. Factor the univariate polynomial, check its roots in the original source, verify the entire projected tuple if desired, and test the original objective and all constraints. In particular a projection of rank strictly less than \(h\) still has finite fibers on the polynomial curve. At fixed \(h,\gamma\) all marked calls and root work fit bounded-error \(2^{O_{h,\gamma}(\log^2(2n))}\operatorname{poly}(\beta)\) with a fixed bit exponent on the written data. For a different polynomial curve the same argument needs a functional nonconstant on that curve. The statement does not give a finite fiber for an arbitrary multivariate source from the fact that its feature span lost rank.

## Determinant slack even without a known equation

Let \(\Gamma=R w(a)+(0,\Gamma_0)\), and let \(M\) be its full algebraic coefficient dual for bilinear evaluation. Denote by \(D\) the ordinary Gram determinant of \(M\) in the conjugate-inverse metric of \(Q\). The normalized trace pairing on \(R\) is unimodular. Thus \(D\) is the reciprocal ordinary determinant of \(\Gamma\) in the \(Q\)-metric. The unitriangular presentation of \(\Gamma\) and the local Schur determinant give
\[
                g_B(\Gamma_0)^h\operatorname{GM}(s)=D^{-1/n}.
\]
This holds for any ideal class of the coefficient and value modules. Consequently
\[
   \frac{R_0^2}{\lambda}
   \le (1-\operatorname{av}s)(\operatorname{av}s)^{1/h}D^{1/(nh)}
   \le c_h D^{1/(nh)},\qquad c_h=\frac{h}{(h+1)^{1+1/h}} .
\]
The single-variable maximum is at \(\operatorname{av}s=1/(h+1)\). It is therefore sufficient, without a prior test on the filtration shape, that
\[
                  D^{1/n}\le \frac{(h+1)^{h+1}}{\gamma^{2h} h^h}.
\]
For every fixed \(h\) one can choose fixed rational \(\gamma>1\) sufficiently close to one for the right side to exceed one. This extends the full coefficient determinant test \(D<1\) for the same protected set and the same acquired mean metric. Computing the actual last quotient can improve the test substantially more. For \(h=1\) the larger unary range gives the sufficient condition \(D^{1/n}\le8\); this determinant formulation of the [degree-one Schur readout](EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md) was also obtained by the discussion partner. The physical optimization and the verified roots use the original input scale.

## A quadratic projection with two occupied values

Take the source \(x\in\mathbb Z\subset K\), cap \(0\le x\le3\), and use degree two. In direction coordinates \((z_1,z_2)=(x,x^2-3x)\), the actual direction lattice is \(R\oplus 2R\) at anchor zero. The second coordinate is always even; the source values at one and two generate the two independent indicated directions since their difference is \((1,0)\) and the value at one is \((1,-2)\). Take the rational positive mean metric whose squared expression on real scalars is
\[
               \tfrac18+\tfrac1{100}|x-\tfrac32|^2+
                              \tfrac12|x^2-3x+1|^2 .
\]
This is at most \(1/8+9/400+25/32<1\) on the whole real interval. The direction metric is diagonal in the displayed coordinates. Its last quotient is \(2R\) of squared scale \(2\), whereas its first track has squared scale \(1/100\). The two scalar tracks are semistable by the irreducible mark and their ordered orthogonal sum has this canonical filtration. The quotient target is \(-1\), with squared radius \(7/8\) in weight \(1/2\). Thus even the fixed \(\gamma=4/3\) test succeeds. After filtering by that radius the only attainable quotient values are \(0,-2\): a vector of \(2R+1\) has its constant coefficient odd and all others even, and squared coefficient norm at most \(7/4\). Solving the two quadratic equations returns \(0,3\) and \(1,2\), respectively. No nonzero quadratic can vanish at all four. The comparison illustrates the difference between reading several exact values of a nonlinear projection and seeking one polynomial that vanishes on the protected set. This simple scalar example has an elementary direct solution.

The inputs to the theorem include an actual mean metric and its protected set. A universally acquired such metric with a passing last quotient on at least one shortest word has not been established.
