# A nonradial differential test at an occupied grade

Let \(x\) in an integral unimodular rank-\(N\) lattice \(L\) have \(q(x)=c>0\) and satisfy fixed integral linear readings \(a_i(x)=s_i\). Write \(M=L\cap x^\perp\cap\bigcap\ker a_i\), \(t=N-\operatorname{rank}M\), \(d=N-t\), and \(M_0=\{y\in M:q(y)\text{ even}\}\). Suppose \(N-2t\ge12\). Fix a rational polynomial map \(\Phi_c\) of degree at most \(h\ge1\) and an actual target lattice \(\Lambda\) with positive integral metric \(H\). Assume its localization contains \(\Phi_c(z)\) at all integral local points of grade \(c\) with the same readings. A radial polynomial of any degree equal to one at \(c\) preserves this premise on an unbounded affine-source value lattice. Radial parameters in \(\Phi_c\) are specialized before differentiation.

For \(b_h=\operatorname{lcm}(1,\ldots,h)\), the derivative satisfies
\[
                       b_h\,D\Phi_c(x)(M_0)\subseteq\Lambda.
\]
Indeed \(M_p\) has an integral hyperbolic plane. Its local nulls generate its even-norm submodule: splitting off \(e,f\), the residual even vector \(w\) is a combination of nulls using \(e+w-q(w)f/2\). For every local null \(y\) of \(M_p\), all \(x+j y\) have the prescribed readings and grade. The Newton expansion on this line has locally integral differences in \(\Lambda_p\); its derivative at zero has denominators dividing \(b_h\). Therefore the claimed inclusion holds locally everywhere and hence globally. No numerical dependence on the degree of an extra radial filter is needed. This argument does require the local fixed-grade premise. [Hyperbolic planes and the tangent determinant](SHORT_LINEAR_READINGS_ON_AN_OCCUPIED_FILTERED_TENSOR_SHELL.md)

For the Hilbert–Schmidt norm measured using the original tangent metric on \(M_{\mathbb R}\), the strict test
\[
                g(M_0)\, b_h^2
                \frac{\|D\Phi_c(x)|_{M_{\mathbb R}}\|_{\rm HS}^2}{d}<1
\]
forces a nonzero rational tangent vector in the derivative kernel. This follows by bounding the determinant of its integral Gram with the arithmetic mean of the squared singular values. One may use \(g(M_0)\le (4c\prod_{i:a_i\ne0}\|a_i\|_*^2)^{1/d}\), so a named tangent basis or the word \(x\) itself is unnecessary for an input-side upper test. With just the single grade and a homogeneous \(\Phi_c\) of degree \(h\), its exact squared tangent trace is
\[
 \operatorname{tr}(G^{-1}D\Phi_c(x)^t H D\Phi_c(x))-
                         h^2\|\Phi_c(x)\|_H^2/c .
\]
This is the full trace minus its unit radial-direction contribution. The first term alone gives a sufficient upper bound; at raw degree two it is a rational quadratic form whose maximum relative to \(q\), or whose rotation average on an uncut grade, is priced by matrix algebra. Extra reading conditions need a bound on the appropriate branch.

For a unary source in \(K\), use two homogeneous binary forms \(F_c(X,Y),P_c(X,Y)\) of common degree \(h\), evaluated at \((x,\gamma\sigma_5 x)\) with \(\gamma\ne0\). For the nonzero tangent vector \(y\) the pair \((y,\gamma\sigma_5 y)\) is a nonzero kernel vector of their two-by-two Jacobian. Its determinant after specializing the grade must be a **nonzero polynomial** for this test to be useful. In that case there are at most \(2h-2\) ratios \((\gamma\sigma_5x)/x\) at a captured word; for \(h=1\) a nonzero constant excludes any such word. The actual field roots are factored and completed in their Gaussian lines at the original metric. This gives a finite readable relation beyond the radial grade whenever the measured test covers a first. Choosing two forms and an integral metric whose angular trace passes on an unknown first is still a separate acquisition problem. [Explicit two-form reader and rotation-average test](INTEGRAL_DIFFERENTIALS_AND_QUADRATIC_EQUATIONS_AT_THE_FIRST_GRADE.md)
