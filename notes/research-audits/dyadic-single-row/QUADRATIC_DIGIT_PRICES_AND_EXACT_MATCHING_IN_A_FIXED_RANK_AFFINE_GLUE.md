# A fixed-rank affine glue whose exact dual price has every nonconstant binary frequency

Let \(E=\mathbb Q(\eta)\) have dyadic degree \(e\ge2\), with \(\eta^e=-1\) and \(O=\mathbb Z[\eta]\). Give \(O\) its power-basis Euclidean squared norm. Write \(d=2e\), \(H=(O/2O)^2=\mathbb F_2^d\), and
\[
                       U=1-\sum_{j=1}^{e-1}\eta^j .
\]
The constant coefficient of Ux is the sum of the ordinary coefficients of x: every nonconstant match crosses the negative seam once. In each orthogonal arm use the actual projected lattice
\[
 T=\{(x_1,x_2,y_0,y_1)\in O^4:y_0+2y_1=U(x_1+x_2)\bmod 4O\}
\]
and the surjective residue map π(x,y)=(x₁,x₂) mod 2. The full parent on T×T imposes π(right)=κπ(left), where κ(c₁,c₂)=(η⁻¹c₂,c₁). The quotient thus has order 2^d. All maps are specified in the input with polynomially many bits. The mark J(l,r)=(ηr,l) preserves this integral lattice, since κ²=η⁻¹ on H. Its square is η on each arm and extension by a square root of η gives native rank four over the doubled field. The product metric is the ordinary squared norm on both arms. The affine nearest-word query has center 1/2 at every ordinary coordinate except the constant coefficient of y₁, whose center is ℓ=0 on the left and ℓ=1 on the right. The center need not be mark-invariant.

## Exact physical costs

For a fixed binary label c define w(c) to be its ordinary Hamming weight and \(A(c)=\lfloor w(c)/2\rfloor\bmod 2\), with values zero and one. In the arm with exceptional center ℓ the exact attained affine cost is
\[
                        C_0+\mathbf1_{A(c)\ne\ell},\qquad C_0=(4e-1)/4.
\]
Indeed every half-integer coordinate costs at least 1/4, with equality only at zero or one. A nonbinary integer there adds at least two. The canonical binary representatives of x are uniquely specified by c. For those representatives choose ordinary binary digits y₀,y₁ coefficientwise for U(x₁+x₂) modulo four. At the exceptional coordinate the required high bit is A(c). This attains the displayed grade. A cheaper choice when the bit is wrong would have to attain the baseline, by integrality of all excesses. That would force the same binary x and binary digits with exceptional value ℓ, contradicting the congruence. This uses the two ordinary digit lifts at modulus four from [exact high-bit digit prices](EXACT_HIGH_BIT_GLUE_PRICES.md), applied to a reading of the physical x, since A itself does not descend as an additive reading of c. Modulo two κ permutes the ordinary coefficients, so A(κc)=A(c). Each c therefore has matched cost 2C₀+1. To get a physical mixed witness choose any nonzero c, lift it and κc to their binary x's, and assign the actual two y digits as above. The optimum is polynomial-time computable in the written chart.

## Lower bound on prices even after choosing their linear readings from the Gram

Use the common left label and any real price p. The least left cost after adding p plus the least right cost after subtracting the transported p equals
\[
                  2C_0+1-\big(\max_c(A(c)+p(c))-\min_c(A(c)+p(c))\big).
\]
The whole dual attains the original value precisely for \(p=\mathrm{constant}-A\). This identity is for the true physical affine prices over every label. The general full-character LP and matched tight-label witness test are already given in [the character-matching LP audit](GLUE_CHARACTER_LP_AUDIT.md).

For binary bits c_i one has \(A(c)=\sum_{i<j}c_ic_j\pmod2\). The polar form of this quadratic has matrix \(I+\mathbf1\mathbf1^{\mathsf T}\) over F₂, invertible because d is even. Thus f=(−1)^A has every normalized Walsh coefficient of absolute value \(2^{-d/2}\): expand the squared Fourier sum by shifts h. The inner sum over base c cancels unless the polar pairing with h vanishes identically, which requires h=0. At each nonzero frequency A=(1−f)/2 consequently has coefficient of absolute value \(2^{-1-d/2}\).

Allow p to be a sum of s completely arbitrary real functions, each depending on k or fewer freely chosen ordinary additive characters of H. Each summand has Fourier support only in the linear span of those characters, size at most 2^k. This includes signed differences and all choices made after inspecting the full input, as well as constants. Put D=2^d. Parseval at the omitted nonconstant frequencies gives
\[
            \operatorname{osc}(A+p)\ \ge\ 2\sqrt{\operatorname{Var}(A+p)}
               \ \ge\ \sqrt{\max(0,1-(1+s2^k)/D)} .
\]
The first inequality follows from bounding variance by the squared half-range. In particular exact prices require coverage of all D−1 nonconstant frequencies. When \(s2^k=o(D)\), the optimized lower bound misses nearly one full squared grade. With ring-orbit sums of elementary prices count each of their at most 2e rotations before applying the same estimate. A sharper conclusion controls any gain over the independent-arm baseline. If osc(A+p)<1, then every p-value on A=0 exceeds every p-value on A=1: apply the strict oscillation bound to the ordered pair with A-values 1 and 0. A constant translate q of p strictly sign-represents f. Thus \(\mathbb E|q|=\mathbb E[fq]\le T\,\mathbb E|q|/\sqrt D\), since each normalized Fourier coefficient of q has absolute value ≤E|q|, each coefficient of f has absolute value 1/√D, and q has at most \(T=1+s2^k\) nonzero coefficients. Hence T≥√D. When \(1+s2^k<2^{d/2}\) the best dual is exactly 2C₀: every such price has oscillation at least one and p=0 attains it. The true optimum exceeds that baseline by one full grade. The attainable parent objective really has unit spacing: on the right at a one-bit label its constant digit pair (y₀,y₁) equals (1,0), and replacing it by (−1,1) preserves the constraint, raises the y₀ cost by two and lowers the exceptional y₁ cost by one. This also gives adjacent attained grades with both physical arms nonzero. The independent-arm baseline is already on the resulting affine grade grid.

The price bound concerns an additive sum of low-dimensional functions of characters of the glue group. The original mod-four physical lift supplies exactly its missing nonlinear information with two digit tracks, and directly returns a compatible word. The example is a marked affine closest-vector instance at a half-field cut. The geometric input used here is the affine target in the displayed four-track chart.

## An exact joint solver from the physical quadratic bits

In the same four-track arm take any two written multipliers U₁,U₂ in O, with y₀+2y₁=U₁x₁+U₂x₂ modulo 4O. Allow π(right)=κπ(left) for a written binary-linear isomorphism κ of H, with κηκ=1 and O-linearity when the parent mark above is required. Choose p distinguished y₁ coordinates across both arms, centered independently at 0 or 1. Every other digit coordinate and every x coordinate is centered at 1/2. The x coordinates on both arms have squared weight W>p, and every digit coordinate has squared weight one. This metric preserves the same mark. The chart and congruences are written in the input and can be checked by lattice equality in normal forms.

For each fixed label c the canonical binary x coordinates in the two arms are specified by c and κc. Their common physical x-cost is fixed. Changing any one of those x coordinates would add at least 2W, while the binary choice has excess cost of at most p over the sum of all half-coordinate baselines. Therefore binary x is optimal at every label. With x fixed each output coefficient is independent: y₀+2y₁ must have the known residue in Z/4. The binary expansion minimizes its cost at the stated center. At a distinguished site it costs an additional one exactly when its required high bit differs from the specified integer center. A cheaper representation for a mismatched digit would attain the baseline, forcing both the low digit and the prescribed high digit, impossible. At every other site binary digits attain the baseline.

It follows that the true optimal cost at c is the common baseline plus the Hamming distance of a p-bit vector Q(c) from the specified target signs. Each coordinate of Q is an explicit Boolean polynomial of degree at most two. For a given output row and binary arm-coordinate bits bᵢ, the second bit of the integer sum Σᵢ aᵢ bᵢ modulo four is
\[
       \sum_i \operatorname{bit}_1(a_i\bmod4)b_i+
       \sum_{i<j}(a_i\bmod2)(a_j\bmod2)b_i b_j\pmod2.
\]
All convolution signs are retained in aᵢ. On the right substitute the binary linear forms from κ. Collect the ordinary coefficient arrays in polynomial bit time, using b²=b on binary coordinates. This statement also gives the full cost when the two sets of physical bits have dense interactions after the glue change.

Every one of the \(2^{2e}\) common labels is attainable. Compute the number of realizations of each p-bit signature a from
\[
    N(a)=2^{-p}\sum_{\lambda\in\mathbb F_2^p}
         (-1)^{\lambda\cdot a}
         \sum_{c\in\mathbb F_2^{2e}}(-1)^{\lambda\cdot Q(c)}.
\]
Each inner sum is computed exactly using integer arithmetic and Gaussian elimination over F₂. When a cross term xᵢxⱼ occurs, eliminating this pair from a phase xᵢxⱼ+xᵢL+xⱼM+F multiplies its sum by two and replaces the phase by F+LM on the other variables. Here L,M are affine linear and F is quadratic, so the degree does not grow. After all cross terms vanish, the sum is zero for a nonconstant affine remainder and otherwise a signed power of two times the accumulated factors. A fast Walsh transform in p bits supplies all N(a) with integers of O(p+e) bits. Choose a minimum-distance signature with positive count. Fix the bits of c one at a time, taking a child with positive count by the same restricted sums, then lift the two binary x's and the actual two digits on each arm. The entire cost is \(2^p\operatorname{poly}(e,p,\text{input bits})\), including all self-reduction queries. The condition \(p=O(\log^2(2e))\) is compatible with strict quasipolynomial time at native rank four. If one requires a nonzero common label, subtract the contribution of c=0 wherever applicable in the counts and self-reduction. A different center, or the constraint that a physical word be nonzero in a zero label whose sole minimizing lift is zero, needs its own argument. The complete Gauss-sum calculation is elementary. Quadratic modular-sum precedents include [quadratic modular walks](TWISTED_SHELL_AND_QUADRATIC_WALKS.md) and [exact spectral shell pencils](EXACT_SPECTRAL_SHELL_PENCILS.md). Here the mod-four physical digit calculation supplies the exact objective evaluated by those sums.

## Many tested positions with a small span of polar forms

Compute the alternating polar matrices of the Boolean functions \(Q_j\). Let \(k\) be their span dimension over \(\mathbb F_2\), and choose \(k\) of the original polynomials as a tuple \(R\) whose polar matrices form a basis. Elimination gives \(Q_j=\lambda_j\cdot R+\ell_j\), with \(\ell_j\) affine linear. Indeed all cross terms cancel when the polar matrix vanishes, and \(c_i^2=c_i\) on the binary domain.

Write \(t\) for the target signature. Enumerate candidate error supports \(S\) in increasing order of size. For each \(a\in\mathbb F_2^k\), impose the ordinary affine system
\[
                  \ell_j(c)=t_j+\mathbf1_{j\in S}+\lambda_j\cdot a
                      \qquad (1\le j\le p).
\]
On its exact affine solution space count \(R(c)=a\) with \(2^k\) restricted quadratic Gauss sums. A positive count gives a label with precisely this error support, and every attainable error support occurs for its actual \(a=R(c)\). The first successful size is the optimal mismatch \(h_*\). Fix the bits of an attaining label by the same count queries and lift the actual word as above. A nonzero-label condition is handled by subtracting the unique zero contribution when present. The total bit cost is
\[
            4^k\operatorname{poly}(e,p,\text{input bits})
                      \sum_{h=0}^{h_*}\binom ph .
\]
This version charges the measured rank of the nonlinear part and the optimum mismatch. It can be used when the \(2^p\) table would be too large.
