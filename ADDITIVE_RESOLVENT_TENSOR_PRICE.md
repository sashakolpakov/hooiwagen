# Pricing reciprocal additive readings on the physical word graph

A positive additive denominator can enter a physical state without a table indexed by its value. The transfer below prices high reciprocal powers, products of two different denominators, and all physical prefix restrictions. This gives exact native counts under a relative gap between two nonnegative additive readings. A second result recovers a native word when an unknown affine combination of input readings separates it from the foreign words on a few ranges of magnitudes. Its algorithm learns a separating polynomial without enumerating the combination or its ranges.

Let a finite layered directed acyclic graph have one path per word, depth \(n\), and at most \(b\ge2\) choices per step. Let \(N\ge\max(1,|X|)\) be a known upper bound on the number of paths. A reading is an initial rational constant plus the sum of written rational edge labels. Physical pins are imposed by suppressing inconsistent edges. Where native verification is needed, use a rational filter \(K(x)\) equal to one on every native word and in \([0,1/4]\) otherwise. We use the small-prime filter whose terms each require one modular counter. The size of the product graph with a single counter and the number of filter terms are part of the input cost below. [Native filter and its bounds](CYCLIC_KERNEL_TENSOR_STATE.md)

## One or two positive denominators

Suppose \(t(x)\ge1\) on the accepted paths. For an integer \(m\ge1\), a written polynomial \(P\) in \(r\) additive readings, and requested absolute error \(2^{-b_0}\), consider
\[
    \sum_{x\succeq\pi} P(x)t(x)^{-m}.
\]
An additional factor \(K(x)\) or \(K(x)-1/2\) is allowed. If the lower bound is instead \(\ell>0\), apply the result to \(t/\ell\) and include \(\ell^{-m}\) in the numerator. Additivity and positivity concern the total along a path. Negative edge increments are allowed.

For a pointwise absolute tolerance \(2^{-u}\), with integer \(u\ge1\), use
\[
 t^{-m}=\frac1{(m-1)!}\int_0^\infty s^{m-1}e^{-st}\,ds .
\]
Take \(s_-=2^{-u-3}\) and take \(s_+\) to be the smallest power of two at least \(2(m+u+3)\). The omitted lower tail is at most \(s_-^m/m!\). For the upper tail use \(s^{m-1}/(m-1)!\le2^{m-1}e^{s/2}\) and \(t\ge1\), giving \(2^m e^{-s_+/2}\le2^{-u-3}\). Partition the retained range into intervals \([a,2a]\). At the midpoint \(c=3a/2\), approximate the exponential by
\[
              e^{-ct}\sum_{j=0}^{J-1}\frac{(c-s)^j t^j}{j!}.
\]
Its pointwise absolute error is at most \(e^{-at}(at/2)^J/J!\le2^{-J}\). Choose \(J=u+3+\lceil m\log_2(s_++1)\rceil\). The integrated approximation error on all intervals is then at most \(2^{-J}s_+^m/m!\le2^{-u-3}\). Integrating the polynomial coefficients on each interval gives rational coefficients multiplying \(e^{-ct}t^j\). There are \(O((u+\log(m+u+2))J)\) such terms. Integral approximations to reciprocal powers by separated exponentials also appear in the work of Beylkin and Monzón. Their estimates use a different discretization. [Beylkin and Monzón, *Approximation by exponential sums revisited*, §2](https://doi.org/10.1016/j.acha.2009.08.011)

For signed edge labels, adjoin a common source carrying the initial constant and a common terminal. Delete vertices outside all accepted paths. Let \(d(v)\) be the minimum remaining cost to the terminal, found by one backward pass. Replace the cost on \(v\to w\) by
\[
                  t_{vw}+d(w)-d(v)\ge0 .
\]
The full cost is \(d(\mathrm{source})\) plus the sum of the reduced increments. Each factor in the product for \(e^{-ct}\) is now between zero and one. The same potentials apply to every pinned subgraph. Ordinary binomial translation of the partial readings prices its polynomial multiplier on the same graph. A second denominator has its own potentials and dyadic intervals. Multiply the two lists of terms, combine the two exponential factors edgewise, and carry the two numerator powers as additional scalar readings. This uses one physical path per graph term.

Here is the bit cost. Clear written rational labels by common denominators of polynomial bit length. Bound the absolute value of every partial reading by the sum of its absolute edge bounds plus its initial bound, and call a common upper bound \(H\ge2\). Include scaled readings, if used. With \(D=\deg P\), one may take \(P_*\ge\max(1,\sum_\alpha |P_\alpha|H^{|\alpha|})\). For one or two denominators, take
\[
         u=b_0+\lceil\log_2(16NP_*)\rceil
\]
and increase it by the logarithm of the sum of absolute filter coefficients if that sum exceeds one. The true scaled reciprocal powers are at most one, so the product of two pointwise approximants differs by at most \(3\,2^{-u}\). This leaves more than half the error budget for arithmetic. Use the larger of the two \(J\)'s. A term uses at most \((D+2J+1)^{r+2}\) monomials. Integration coefficients have polynomial bit length in \(m,J,u\), as follows by expanding \(s^{m-1}(c-s)^j\) on dyadic endpoints and dividing by the displayed factorials and integer powers from integration.

For an explicit precision choice, bound the sum of the absolute integrated coefficients over the single or paired list by \(C_*\ge1\), computed from those rationals. Rounding each exponential factor to within \(\rho\), clipped to \([0,1]\), changes a path product by at most \(2(n+2)\rho\). Thus it suffices to take
\[
 \rho<\frac{2^{-b_0-4}}{(n+2)N C_* P_* H^{2J}}
\]
and account for the same filter factor if applicable. For an exponent with argument at least \(\log(2/\rho)\), zero gives adequate absolute accuracy. Smaller arguments can be enclosed by range reduction and the Taylor series for the exponential. Dyadic edge approximants can then be propagated by exact rational arithmetic. Products add at most \(O(n\log(1/\rho))\) denominator bits for the exponential factors. Common denominators for the additive moments contribute polynomially in degree and input height. The number of path summands contributes at most \(\log N\) bits to their magnitudes. These estimates give bit cost polynomial in graph size, filter cost, \(m,D,u,\log H\), written coefficient bits, and the displayed monomial count. The cost is polynomial in the *numerical* exponents and independent of the numerical range of the denominators apart from its bit length.

## Certifying a state from a bank of rational features

For a written bank \(R_i(x)=P_i(x)/t_i(x)^{m_i}\), form the signed Gram
\[
          M_{ij}=\sum_x(K(x)-1/2)R_i(x)R_j(x).
\]
Each entry needs at most two denominator expansions and one filter counter at a time. The moment dimension uses the union of the readings in that pair of numerators. With \(l\) features, enclosing each entry to absolute error \(\delta\) bounds the error of a unit-vector quadratic form by \(l\delta\). A rational direction \(c\) of Euclidean norm at most one and a certified lower bound \(\gamma>0\) on \(c^{\mathsf T}Mc\) give a native readout. For example, an approximation to a top direction is certified by recomputing its interval. If \(\lambda_{\max}(M)\ge\gamma_0>0\), standard symmetric eigenspace approximation and entry precision \(O(\gamma_0/l)\) suffice to obtain a margin comparable to \(\gamma_0\). Here the necessary bits include \(\log(1/\gamma_0)\). A uniform positive margin for arbitrary rational banks does not follow from the heights of individual edge labels.

For a fixed certified \(c\), let \(m_\pi\) be its signed quadratic sum on a prefix. These sums telescope across children. A leaf with positive mass must be native. The following finite precision rule also prepares a pure state on native leaves. Compute dyadic prefix approximations \(\widehat m_\pi\) with absolute error \(\xi<\gamma/[4(2b)^{n+1}]\). At remaining depth \(h\), use the clipped value
\[
           w_\pi=\max(0,\widehat m_\pi-(2b)^{h+1}\xi).
\]
Pad shorter paths with forced steps. The root has positive weight. At a positive parent, the child estimates sum to at least \(\widehat m_\pi-(b+1)\xi\), and \((2b)^{h+1}\xi\ge b(2b)^h\xi+(b+1)\xi\) for \(h\ge1\). Hence at least one child has positive weight. Choose among children proportionally to their \(w\)'s, or follow one positive child deterministically. Every reached leaf has true positive mass. Conditional rotations give the corresponding normalized physical state to prescribed synthesis accuracy. Pricing the child sums needs \(O(n\log(2b)+\log(1/\gamma))\) extra precision bits. Dyadic rounding can be chosen consistently with that bound. The all-native guarantee applies to the ideal branch law.

## Two readings with a relative gap

Let \(A,B\) be nonnegative additive readings and suppose that \(A=B\) specifies the desired records. Set \(y=A-B\) and \(t=A+B\). On \(t>0\), assume that every unequal pair has \(|y|\ge\eta t\), where \(0<\eta\le1\). The amplitude
\[
            r(x)=\big[1-(y/t)^2\big]^m
\]
equals one on equality and has squared magnitude at most \(e^{-2m\eta^2}\) otherwise. Take \(m\ge\max(1,\lceil\log(16N)/(2\eta^2)\rceil)\). The sum of \(r^2\) on any prefix differs from its equality count by at most \(1/16\). Its numerator \((t^2-y^2)^{2m}\) and denominator \(t^{4m}\) are priced by the preceding algorithm. Absolute arithmetic error below \(1/8\) permits exact integer rounding and uniform conditional preparation. This is a single physical graph even at degree proportional to \(\log N\). A positive bound on \(t\) on its positive records follows by clearing rational edge denominators.

When \(t=0\), nonnegativity forces \(A=B=0\), so these records have amplitude one. If the graph has minimum \(t=0\), the zero-cost subgraph consists of the paths using only zero reduced increments. Count them directly. A flag recording whether a positive reduced edge has occurred isolates the remaining graph for the reciprocal calculation. If the desired application places a further condition on zero-cost records, its cost belongs to this arm. If equality specifies a subset of native words, the procedure prepares that subset. Using a certified original minimum additionally requires excluding smaller grades.

## Discovering a hidden affine comparison from bands of magnitudes

Let \(V(x)\in\mathbb Z^k\) be a vector of input additive readings, with an optional coordinate one for affine forms. Suppose there exists a real \(\theta\) such that \(y_x=\theta\cdot V(x)\) vanishes on a nonempty subset consisting entirely of native words. Suppose the nonzero magnitudes \(|y_x|\), after deletion of at most \(s\) *distinct magnitudes*, lie in at most \(h\) positive intervals whose endpoint ratios are at most \(C\ge1\). A magnitude may occur on any number of words. The algorithm uses bounds on \(s,h,C\). It uses none of the guide coefficients, intervals, exceptions or native words.

First remove the dependence on the unknown height of the guide. Put \(C'=\lceil C\rceil\). For all pairs of attained vectors \(v,v'\), preserve the signs of \(\theta\), including zeros, on the integer normals
\[
             v,\qquad v\pm v',\qquad C'v\pm v'.
\]
They preserve all zero records, equalities and orderings of magnitudes, and comparisons to \(C'\) times another magnitude. In this finite sign cell scale the strict inequalities to have margin at least one. Minimize \(z\) under the resulting closed linear constraints and \(|\theta_i|\le z\). There is a minimizing vertex, since the nonempty optimum face at fixed \(z\) is bounded. Cramer's rule and Hadamard's bound, followed by clearing the common vertex denominator with positive sign, give an integer representative of height at most \(((k+1)(C'+1)H)^{O(k+1)}\). The same argument includes a cell with no strict inequalities. This polyhedron is used only for the height proof. The algorithm never lists its normals.

Consequently the new guide has \(1\le |y_x|\le U\) at every nonzero reading, with \(\log(2U)=O((k+1)\log(2(k+1)(C'+1)H))\). Preserve the exception classes and assign the remaining magnitudes in sorted order to at most \(h\) groups from the original cover. This can be done by greedily covering the smallest remaining magnitude with the eligible interval of greatest right endpoint. After replacement of the guide, each group's extreme magnitudes still differ by a factor at most \(C'\). For their squares \(w=y_x^2\), write the ordered group extrema as \([a_j,b_j]\) with \(b_j/a_j\le C'^2\). Let \(E\) be the set of exceptional nonzero squared magnitudes.

Take \(L=\log(1+U^2)\) and \(A_0=\tfrac12\log(16N)\). An existence witness is the polynomial
\[
       P(w)=\prod_{e\in E}(1-w/e)
               \prod_{j=1}^{h'}(1-w/b_j)^{m_j},\qquad
       m_j=\left\lceil C'^2\big[A_0+(s+\sum_{i<j}m_i)L\big]\right\rceil ,
       \qquad h'\le h .
\]
It equals one at zero and vanishes at every exception. On group \(j\) the later factors have magnitude at most one. The earlier factors and exception factors cost at most \((1+U^2)^{s+\sum_{i<j}m_i}\) in magnitude, and the current factors cost at most \(e^{-m_j/C'^2}\). Hence \(\sum_{y_x\ne0}|P(y_x^2)|^2\le1/16\). An input upper bound on the total degree as a polynomial in \(V\) is
\[
 d=2\left\lceil s+
  [1+C'^2(A_0+sL)]\sum_{j=0}^{h-1}(1+C'^2L)^j\right\rceil .
\]
Use any outward upper bounds on the logarithms and on \(U\) from the height proof.

Form the vector \(v(x)\) of all monomials through degree \(d\) in the written \(k\) readings. Compute the exact signed Gram \(\sum_x(K(x)-1/2)v(x)v(x)^{\mathsf T}\) by raw moments through degree \(2d\) and a single filter term at a time. The exhibited polynomial has signed quadratic value at least \(1/2-1/32>0\). The matrix therefore has positive inertia, which rational symmetric elimination detects exactly. A rational positive direction gives a verified native word by signed prefix descent. It also prepares an all-native state by choosing children with probabilities proportional to their positive signed masses. This argument never needs to estimate the conditioning of the hidden polynomial's coefficient vector.

The polynomial feature dimension is at most \((d+1)^k\). Exact additions of raw moments have bit cost polynomial in that dimension, graph and filter size, \(d\), \(\log N\), and the written reading and partial-sum heights. The count of physical graph copies stays one. In particular the work is quasipolynomial when \(k,h,\log(2C')\) are polylogarithmic in input size, \(s\) is quasipolynomial, the written data and filter have quasipolynomial cost, and their logarithmic height bounds have that cost. Native applications include affine combinations of integral lifts of multiples of the native row. A combination with nonzero reduced multiplier and a constant divisible by the native prime can vanish only on native words. The band condition must still hold on a covering trial. A failure of the signed test alone does not exclude a native word on the shell.
