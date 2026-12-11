# Five independent ordered cross-ratios and a sharp six-slot example

Let \(S\) be a geometrically integral variety in characteristic zero, with five rational maps \(f_i:S\dashrightarrow\mathbb P^1\). Suppose every pair \((f_i,f_j)\) is dominant onto \((\mathbb P^1)^2\). On four independent points of \(S\), take their ordered cross-ratio separately in each slot, using the same ordering. These five functions are algebraically independent. The analogous assertion for two, three or four maps holds under the same pair hypothesis. There are six maps on a surface with every pair dominant for which the six ordered cross-ratios are minimally dependent.

All the geometric configurations below establish identities or rank. A lattice algorithm using the independence test need not generate an algebraic configuration or approximate a point belonging to a shortest word. For a written component of fixed complexity the pair-dimension hypotheses can be tested by elimination. The test concerns the *joint* map to a pair; two individually nonconstant coordinates on a curve need not meet it. [Several dependent cross-ratios on a marked component](MINIMAL_DEPENDENCE_OF_SEVERAL_ORDERED_CROSS_RATIOS.md)

## Four prescribed collisions

Work over an algebraic closure \(k\). We may restrict to a smooth irreducible surface preserving all the pair dominances. At a general smooth point where the maps are defined, every pair of differentials is independent by separability. Choose a two-dimensional tangent plane on which all these pairs remain independent, using finitely many nonempty open conditions on a Grassmannian. In an affine embedding, cut by linear equations through the point whose restrictions to the tangent space have this common kernel. The intersection is smooth of dimension two there. Its irreducible component at the point has dominant, generically finite, separable pair maps. Independence on the surface implies independence on the original variety. Shrink to smooth open domains for rational maps as needed.

For two independent general points \(a,b\), choose two further points \(z,w\) by the incidence conditions
\[
    (f_1(z),f_2(z))=(f_1(a),f_2(b)),\qquad
    (f_3(w),f_4(w))=(f_3(a),f_4(b)).
\]
Each right side is generic in a pair of lines. Both pair maps can be restricted over dense opens to finite étale covers. Choose lifts to those covers, so \(z,w\) are algebraic over their *respective* displayed pairs. For \(i=3,4,5\), \(f_i(a)\) and \(f_i(b)\) are each transcendental over \(k(f_1(a),f_2(b))\). This follows from pair dominance on one point and independence of the other. The corresponding assertion holds for \(i=1,2,5\) at \(w\). The four mixed inputs jointly have transcendence degree four, using the dominant pair \((1,3)\) at \(a\) and \((2,4)\) at \(b\). Hence \(z,w\) are independent generic points of the surface. In particular \(f_5(z)\ne f_5(w)\).

In each of the first four slots exactly one pair of the four entries coincides. The cross-ratio is defined, with value \(0,1\) or \(\infty\). A local parameter on its target is the colliding difference times a nonvanishing regular factor, as follows from the determinant formula or its inverse or its difference from 1. Hold \(a,b\) fixed and differentiate in \(z,w\) on the full four-point space. The first two cross-ratios give independent differentials on \(z\) and zero on \(w\); the third and fourth give zero on \(z\) and independent differentials on \(w\). The rank is four. This proof also works with only four maps. For two or three, extend their list by extra generic rational functions on a surface, keeping all pair maps dominant. For example use linear functions on an affine embedding whose differentials avoid the finitely many existing cotangent lines at one good point.

## Variation of the fifth cross-ratio

Use the incidence just written as a variety over the base \((a,b)\in S^2\). First choose \(v\) generic in the fifth target and take \(a,b\) independent over \(\overline{k(v)}\) on geometric generic-fiber components of \(f_5\), so \(f_5(a)=f_5(b)=v\). Pair dominance makes each of \(f_1,\ldots,f_4\) nonconstant on such a generic component: each remains transcendental over \(\overline{k(v)}\). Consequently each of their values on \(b\) is transcendental over \(k(a)\) and conversely. In particular \((v,f_1(a),f_2(b))\) and \((v,f_3(a),f_4(b))\) both have transcendence degree three. The two mixed pairs still lie in the opens for the finite étale maps. At any lifts neither \(f_5(z)\) nor \(f_5(w)\) equals \(v\).

The incidence is étale over the smooth base here, by pullback of the two étale maps. Its component through this specialization dominates the full base: the map is open, and the source near the chosen point is smooth and locally irreducible. On this component the first four cross-ratios are constant wherever defined. At the specialization the fifth cross-ratio is a defined boundary value; even if \(f_5(z)=f_5(w)\), the two pairs take distinct values from one another and the projective determinant pair is defined. At a general point of the same component all four fifth values are distinct by the independence calculation above. Thus the fifth cross-ratio is nonconstant on this component. Its differential along the component is nonzero at a general point in characteristic zero. The first four have rank four in the ambient space there and vanish on its tangent directions. The fifth adds one to the rank, proving algebraic independence.

## A minimal relation on six dominant plane slots

Take six distinct constants \(a_i\) and the six maps \(Y+a_iX\) on an affine plane with coordinates \(X,Y\). Every pair is dominant. For four individual points, the cross-ratio \(F(a)\) of their \(Y+aX\) coordinates is a ratio of two quadratic polynomials in \(a\), since every pairwise difference is affine linear. At \(F_i=F(a_i)\) the determinant of the matrix of rows
\[
                  (1,\ a_i,\ a_i^2,\ -F_i,\ -a_iF_i,\ -a_i^2F_i)
                  \quad(1\le i\le6)
\]
vanishes from rational interpolation. It is a nonzero polynomial in the abstract \(F_i\): setting the first three to zero and the last three to one gives the product, up to sign, of two nonzero Vandermonde determinants. Every five are independent, so the relation is minimal.

It already occurs for common projections of *dominant plane slots*. Use the birational maps \((t,u)\mapsto[1:t:u+a_i t^2]\). The slope from the common source anchor \((t_0,u_0)\) in the \(i\)-th image is
\[
                 \frac{u-u_0}{t-t_0}+a_i(t+t_0).
\]
For every general anchor this has the form \(Y+a_iX\) in a common birational chart \(Y=(u-u_0)/(t-t_0)\), \(X=t+t_0\). Thus the determinant has the same coefficients for moving anchors. Every five resulting ordered cross-ratios are independent even with the anchor fixed at a general point. This example establishes sharpness of the geometric inference. Its explicit low-degree slot equations provide additional information for arithmetic search.

There is a marked arithmetic realization of the dependence. In a dyadic cyclotomic field with at least six distinct automorphisms, set \(a=\zeta_{2n}\) and take \(x(t,u)=(1,t,u+a t^2)\in R^3\) for integers \(t,u\). At six distinct automorphisms the constants \(a_i=\sigma_i(a)\) are distinct and the conjugate projective slots are exactly the maps above. Integer pairs are Zariski dense in the parameter plane, also for five separately chosen pairs (anchor and four points). Thus the same minimal relation holds on actual conjugate tuples of integral words in this subfamily. The example imposes no shortest-word or fixed-radius claim on those words.
