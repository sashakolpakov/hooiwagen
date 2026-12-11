# Separating an oriented cap by its integer slacks at the original mean

In original integer coordinates let \(q(y)=y^tGy\) with \(G\) rational positive definite. Write \(d\) for the ordinary rank. Fix integral affine inequalities \(h_i(y)=t_i y-a_i\ge0\). Assume that each nonempty nonzero cap in the grade search contains at least one allowed word. For example, on a marked cyclotomic input one can require a chosen integral reading to attain its largest signed rotation at the given word. The target at grade \(U\) is the ordinary convex hull of the allowed nonzero integer words of energy at most \(U\). Its ambient dimension is \(d\). A verified original cap word, even one outside the chosen inequalities, settles the original feasibility decision.

Here is a separation test that uses just a rational query \(v\) in these original coordinates. It can use both small slacks and small centered integer readings in a single search. An empty grade needs the same test as an occupied grade. The bit complexity of the defining inequalities is charged, even when the readings have very large coefficients.

## The fiber search and its linear certificate

If some \(h_i(v)<0\), use the violated inequality. If \(q(v)>U\), use the tangent inequality \(2v^tGy-q(v)\le U\). Otherwise write \(E=U-q(v)\ge0\). Choose some of the one-sided readings, and write \(h(y)\) for the vector of their slacks. Also select centered integer readings in a matrix \(T\) with integer centers \(a\). The combined rows must be independent. Let \(k\) be the dimension left after imposing them. Take a rational \(\lambda\ge0\) with \(T^tT\preceq\lambda G\), using \(\lambda=0\) for an empty centered bank. The integer function and its affine upper bound on the target words are
\[
\begin{split}
 F(y)&=\mathbf1^t h(y)+\|Ty-a\|^2,\\
 H_v(y)&=\mathbf1^th(y)+\|Tv-a\|^2+2(Tv-a)^tT(y-v)
                  +\lambda\big[E-2v^tG(y-v)\big].
\end{split}
\]
Indeed the omitted square in the centered expansion is at most \(\lambda q(y-v)\), and \(q(y-v)=q(y)-q(v)-2v^tG(y-v)\). At a target word \(F\ge0\). Put \(s=H_v(v)\) and \(l=\lfloor s\rfloor\).

Enumerate all integer pairs \(p\ge0,\ z\) with \(\sum p_i+\sum z_i^2\le l\). Each pair defines ordinary integral equations \(h(y)=p,\ Ty=a+z\). Test attainment by Smith form and minimize the original energy over each attained fiber. Use exact CVP on its rank-\(k\) difference lattice, SVP on a linear fiber through the excluded zero, and a direct check on singletons. Membership in the original cap suffices to return a witness. If all trials fail, every target word has \(F\ge l+1\). Hence \(H_v(y)\ge l+1\) strictly separates the original mean \(v\), including when \(s\) is integral. A constant contradiction certifies emptiness. No second moment appears in the certificate.

The integer residual pairs have total absolute coordinate sum at most \(l\), so \((1+2d)^l\) descriptions suffice. With only one-sided rows the exact count is \(\binom{d-k+l}{l}\). The time, including unattained labels and original fiber checks, is \(2^{O(k+l\log(2d))}\) times a fixed polynomial in the written data. [Exact affine lattice algorithms](https://doi.org/10.1137/100811970)

For an acquired finite bank, give each one-sided row price \(h_i(v)\), and give a centered row \(t\) price
\[
    \operatorname{dist}(tv,\mathbb Z)^2 + E\,tG^{-1}t^t .
\]
Nearest integers give the centers. Sorting all rows by price and retaining independent rows minimizes the sum of these prices among all choices of each prefix rank. A row can be offered in both forms. The summed price is admissible because Cauchy–Schwarz gives \(T^tT\preceq(\sum_t tG^{-1}t^t)G\). A smaller certified joint spectral upper bound may improve the actual \(s\) for a chosen prefix. The greedy guarantee is for the displayed additive prices. Trying all ranks whose certified costs fit a prescribed budget is then fully priced. [Related test in lifted moment coordinates](CHOOSING_INTEGER_READINGS_FOR_CAP_ONLY_SEPARATION.md)

## A complementary test using one affine ball

At the same original query, take a rational center \(c\) for which the full original list through squared radius
\[
                  R_c=U-q(v)+q(c-v)
\]
around \(c\) is affordable. Return any original cap word found there. After a complete unsuccessful list, take a common denominator \(D\) of the coefficients of \(q(y-c)\), including its constant, and set \(T_c=(\lfloor D R_c\rfloor+1)/D\). All target words satisfy \(q(y-c)\ge T_c\). Therefore they satisfy the linear inequality \(2c^tGy\le U+q(c)-T_c\), which the query violates since \(U+q(c)-2c^tGv=R_c<T_c\). Among unconstrained centers the smallest required radius is \(U-q(v)\), attained at \(c=v\). A paid complete list in the given metric is required. This test has no implication for centers or radii outside the available listing budget.

All responses above apply to a fixed rational polytope with polynomial vertex and facet bit bounds by the original coordinate box and Hadamard's inequality. The strong nonemptiness reduction therefore uses polynomially many calls, including for empty or lower-dimensional hulls. For dyadic \(n\) at fixed native rank, a proof that each outer query passes with \(k=O(\log^2 n)\) and \(l=O(\log n)\), or with another affordable complete list, would give an exact shortest word by binary grade search. An exhausted query gives no emptiness assertion. [Outer algorithm and binary grade search](EXACT_ORIGINAL_MOMENT_HULL_SEARCH_WITH_PER_QUERY_COORDINATE_PINS.md)

## An empty-grade query on the canonical unary inputs

Here is a family of queries on which the one-sided test succeeds even though the orientation inequalities, their individual real feasibility tests, and the original real energy ball all accept the query. This is a statement about a particular group of exterior queries. It does not prescribe the path of a strong nonemptiness algorithm.

Write \(J\) for the signed rotation on an original unary lattice. For any nonzero integral row \(f\), the matrix \(T_f\) with rows \(fJ^j,\ 0\le j<n\), has full ordinary rank. The rational dual is one-dimensional over \(K\), and the powers through \(n-1\) form a field basis. Require \(fy\ge1\) and \(fy\ge\pm fJ^jy\) for \(1\le j<n\). A signed rotation of any nonzero integral word attains a positive maximum, so keeping ties gives complete cap coverage.

Choose two elements \(f_1,f_2\) of a basis of the integral dual and put \(f=Mf_1+f_2\), with \(M\) a power of two. This reading is primitive. Choose \(M\) so large that
\[
           v=T_f^{-1}\mathbf1,\qquad
           \|v\|_\infty<1/2,\qquad q(v)<1/4 .
\]
This choice has polynomial bit cost. For \(M>2\|T_{f_1}^{-1}T_{f_2}\|\), the geometric-series bound gives \(\|T_f^{-1}\|\le 2\|T_{f_1}^{-1}\|/M\). Entry bounds and Cramer's rule have polynomial logarithmic size, and exact doubling tests suffice. At this nonintegral \(v\), the \(n\) independent slacks \(fy-1,\ (f-fJ^j)y\) all vanish. Their price is zero. The only candidate fiber is \(\{v\}\) and it misses the integer lattice. The sum of these slacks is therefore at least one on the target. The same certificate handles any nearby query satisfying the real clauses with total slack less than one.

For a quantitative comparison, take a canonical integral selfdual input of minimum \(\mu\ge c n\) and \(U=\lfloor\sqrt n\rfloor\) for sufficiently large dyadic \(n\). Such inputs are supplied by the class theorem. This is an empty original grade. Complete the same mean to a positive second moment with covariance \(\Sigma=(U-q(v))G^{-1}/n\). Its expected energy is exactly \(U\). Every nonzero integral row \(t\) has \(tG^{-1}t^t\ge\mu\) by selfduality. Every individual centered squared reading thus has expected cost at least \((U-q(v))\mu/n=\Omega(\sqrt n)\), even at its best integer center. The one-sided sum at this very query still separates with one rank-zero test. This comparison concerns the centered squared-reading test and the original linear orientation tests. Other valid integer inequalities can also separate such queries. [Canonical classes with large minimum](../../IDEAL_CLASS_MINIMUM.md)
