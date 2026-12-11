# Exact center precision for the binary phase prefix

Fix a dyadic cyclotomic field $K$ of degree $n$, its integer ring $R$, an automorphism $\gamma$, and a fractional ideal $I$ carrying any positive invariant metric. For a nonzero word $x\in I$ put $c=x/\gamma x$ and $B=I/\gamma I$. Both $|N_K c|$ and $N B$ equal one. Write
\[
       (c)B^{-1}=\mathfrak a/\mathfrak b,\qquad
       (\mathfrak a,\mathfrak b)=1,\qquad
       N\mathfrak a=N\mathfrak b=N.
\]
The linear coefficient module is $\Gamma=R\oplus B^{-1}$, acting by evaluation $f_0+c f_1$. The related approximate-phase construction was communicated by the independent research-audit group. A uniform relative error of $1/(4n)$ suffices whenever $N^{2/n}\le n$, as follows directly from (1) below with $m=1$ and $d=|T|^2/(4n)^2$. Here the exact test for a fixed center uses all embedding errors and the finite part of that center. The statement concerns this particular coefficient module and a strict rank-one canonical-filtration cut. [Earlier quadratic prefix on rotated packets](TRANSLATED_PHASE_EQUATIONS_ON_ACTUAL_FIRST_SHELLS.md) · [Product-of-widths sections](TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md)

Take any rational marked coefficient metric of center $T\in K$, given at each embedding by
\[
           m|f_0+Tf_1|^2+d|f_1|^2,\qquad m,d\in K^+\text{ totally positive}.
\]
Every positive rank-two Hermitian form in these fixed coordinates has this description by completing a square. Use $\operatorname{GM}$ for the geometric mean over the $n$ embeddings. The saturated kernel is $\mathfrak a(-1,c^{-1})$. The image is $\mathfrak b^{-1}$. The induced quotient metric on its value $z$ at an embedding is
\[
                      |z|^2/(1/m+|T-c|^2/d).
\]
Indeed $1/m+|T-c|^2/d$ is the squared dual norm of the evaluation functional, so minimizing over its real or complex affine fiber gives precisely this quotient. In the coefficient metric of an ideal with local weight $u$ the squared determinant scale is $(N I)^{2/n}\operatorname{GM}(u)$. The ratio of the kernel scale to the quotient scale is consequently
\[
       N^{4/n}\operatorname{GM}\!\left[
          (m|T-c|^2+d)(1/m+|T-c|^2/d)\right].                    \tag{1}
\]
The denominator $|c|^2$ in the kernel weight has geometric mean one.

A strict first step of the canonical filtration equals the specified kernel **exactly when (1) is below one**. If the kernel scale is smaller, any competing $K$-line maps nontrivially into the quotient. Orthogonal projection cannot increase its determinant scale, and the projected lattice has index at least one in the quotient. Such a line therefore has scale at least the quotient scale. The scale of the full rank-two lattice is the geometric mean of the two scales. This proves strict separation. Conversely a strict first line must have scale less than that of the full lattice, giving the same inequality. The unique first term of the ordinary canonical filtration is preserved by the orthogonal scalar mark. A proper nonzero such term in this coefficient module is therefore a $K$-line.

For $T\ne c$, the least possible value of (1) over all widths at this center is
\[
              4N^{4/n}|N_K(T-c)|^{2/n}.                            \tag{2}
\]
At each embedding expand the two factors to get $2e^2+d/m+me^4/d\ge4e^2$, with $e=|T-c|$. Equality holds simultaneously with the admissible rational choice $d=m(T-c)\overline{(T-c)}$. This choice can depend on the unknown word. Formula (2) decides existence of passing widths and gives a lower bound for every acquired choice. When $T=c$, positive rational widths decreasing to zero give a strict cut. Equivalently the distinct-center optimum passes precisely if
\[
                         2^n N^2 |N_K(T-c)|<1.                      \tag{3}
\]

## What the center denominator must supply

Let $\mathfrak b_T$ be the least integral denominator ideal of $(T)B^{-1}$ (take $R$ for $T=0$). Then $(T-c)B^{-1}\operatorname{lcm}(\mathfrak b,\mathfrak b_T)$ is integral. At $T\ne c$ its norm is at least one. Combining this with (3) gives the necessary condition
\[
           N\!\left(\mathfrak b_T/\gcd(\mathfrak b_T,\mathfrak b)\right)
                           >2^n N.                                 \tag{4}
\]
Thus a distinct small-index commensurating phase cannot serve as an approximate center for this strict filtration, even when widths are optimized independently at every embedding. An exact center, or a rational approximation with large denominator of small bit length, is compatible with (4). Formation of an accurate approximation still has to be accounted for.

There is a further restriction when $\gamma(\zeta)=\zeta^s\ne\zeta$ and the proposed center itself is a relative phase $T=z/\gamma z$. Write $\pi=1-\zeta$ and $b=2^{v_2(s-1)}$. The action of $\gamma$ on local integers is trivial modulo $\pi^b$ by the power basis and $v_\pi(\zeta-\gamma\zeta)=b$. For any nonzero local $w=\pi^j u$ with $u$ a unit, $w/\gamma w\equiv1\bmod\pi^{b-1}$, since $\pi/\gamma\pi$ already satisfies that congruence. Hence $v_\pi(T-c)\ge b-1$. The ideals $B,\mathfrak b,\mathfrak b_T$ are all dyadic units. The integral numerator used in (4) is now divisible by $\pi^{b-1}$, so the right side strengthens to $2^{n+b-1}N$. At the top half-field involution $b=n$. This bound also applies when the center is presented as a rational norm-one phase by Hilbert 90.

For a scalar illustration take $I=R$, $c=1$, and $T=1+1/q$ for a positive integer $q$. Here $N=1$, the new denominator norm is $q^n$, and (2) is $4/q^2$. Thus $q=2$ gives equality, while every $q>2$ passes at the optimizing width. This verifies the strict boundary in (4), even for large $n$. The original-word completion after a phase is read is a separate lower-field search.

## A projective center on the actual value lattice

There is a corresponding exact criterion for the projective value-metric proposal from the same discussion. Let $\Lambda$ be any rank-two projective $R$-lattice and fix distinct $K$-lines $U,W$ spanning its space. Write $p_1,p_2$ for projection along the opposite axis, $\Lambda_i=p_i\Lambda$, and $J=[\Lambda_1\oplus\Lambda_2:\Lambda]$. Consider all positive invariant metrics making these two axes orthogonal, with independently adjustable positive local weights. Fix a mixed $K$-line $V$ and set $s_i=[\Lambda_i:p_i(\Lambda\cap V)]$. Then
\[
          \min\frac{g(\Lambda\cap V)}{g(\Lambda)}
                      = 2(s_1s_2/J)^{1/n},                         \tag{5}
\]
where $g$ denotes squared determinant scale. To verify this, parameterize $V$ by $(x,\lambda x)$ in ideal coordinates on the two axes. The local weight on the line is $u+v|\lambda|^2$ with $u,v$ the axis weights. The scales of its projected lattices are $s_i^{2/n}g(\Lambda_i)$, and $g(\Lambda)=J^{1/n}\sqrt{g(\Lambda_1)g(\Lambda_2)}$. Apply $u+v|\lambda|^2\ge2\sqrt{uv|\lambda|^2}$ at each embedding. Equality is attained with $u=v\lambda\bar\lambda$, which is a rational invariant metric. The same optimum results if a fixed positive determinant at each site is required over the reals, by multiplying both weights at that site by the same factor. A strict inequality survives rational approximation if needed.

Consequently $J>2^n s_1s_2$ is necessary and sufficient for some such metric to make $V$ its strict first line. For sufficiency, two distinct lines of scale below the full scale are impossible: the covolume of their sum is at most the product of their covolumes and at least that of $\Lambda$. The canonical first term is scalar-stable. Necessity follows directly from (5). This is an existence test for weights relative to an identified line. It does not find an unknown mixed line from the two axes.

For $\Lambda=\operatorname{span}_R\{(\gamma x,x):x\in I\}$ the two native coordinate axes have $J=N_K(\zeta-\gamma\zeta)=2^b$. In fact
\[
 \Lambda=\{(u,v)\in\gamma I\oplus I:\ u-\gamma v\in(\zeta-\gamma\zeta)\gamma I\}.
\]
Every integral scalar $r$ satisfies $r-\gamma r\in(\zeta-\gamma\zeta)R$ by the power basis. Conversely subtract the generator pair for $\zeta x$ from $\zeta$ times that for $x$ to get the entire ideal $(\zeta-\gamma\zeta)\gamma I$ in the first coordinate, then add the generator pair for $v$. Thus $J\le2^n$ and no mixed $V$ is strict under any native-axis weights. A tilted pair of rational axes can have a much larger measured $J$.

Even when $J>2^n$, optimizing widths separately for every possible target is a real acquisition requirement. For example take $\Lambda=\{(u,v)\in R^2:u=v\bmod qR\}$ on its coordinate axes, $q>2$ rational integral, so $J=q^n$. When $R$ has positive unit rank, there are infinitely many units $w=1\bmod qR$. Every line $K(1,w)$ has $s_1=s_2=1$ and is a strict first line for some rational choice of weights by (5). This multiplicity concerns unbounded lines across different metrics. It gives no lower bound on the cost of an input-dependent search on an actual finite cap.
