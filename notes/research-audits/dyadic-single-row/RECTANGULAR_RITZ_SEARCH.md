# Exact coordinate bounds in polynomial Ritz search

Alexander Kolpakov

For an incumbent of squared energy \(b\), set \(R_i=\lfloor\sqrt{b(G^{-1})_{ii}}\rfloor\). These coordinate bounds contain every word through \(b\). The [search implementation](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py) now accepts this rectangle with the option \(\texttt{rectangular=True}\). It computes product moments on the individual intervals, including singletons. Keeping coordinate exponents below \(2R_i+1\) gives independent monomials spanning the restricted trials, by reduction modulo the univariate grid polynomials. Binary extraction uses the same intervals. At degree \(O(\log D)\) the bit cost remains \(D^{O(\log D)}\operatorname{poly}(\beta)\).

This repair removes the expensive track in the [common-box transfer](REDUCED_RITZ_SOURCE_TRANSFER.md). Its inverse diagonal is \(3/(7L)\), giving radius zero throughout that track. Intersecting such exact kernels with their marked rotations also preserves every word through the incumbent. [Marked kernel computation](CAP_SAFE_MARKED_KERNEL.md)

On a different infinite family, every radius is positive and the repaired search returns energy \(163^{\lfloor u/10\rfloor}\) against minimum one for **every degree \(1\le k\le\sqrt N\)**. The field degree is \(N=4\cdot2^{24u}\), \(u\ge20\), and the ring rank is two. The basis passes the \(0.99\)-LLL tests strictly. This holds for the implemented rational witness or an exact least amplitude, followed by any positive-mass extraction and ordinary gcd division.

## Two input tracks

Let \(H=BB^t\) for the [verified 128-dimensional cube basis](LLL_REDUCED_CUBE_RITZ.md) and \(h_i=(H^{-1})_{ii}\). Exact calculation gives
\[
 \min_i h_i=218,\quad P=\max_i H_{ii}h_i=25777903936>2^{34},\quad
 V=\sum_{ij}H_{ij}^2h_i h_j=4378094713014499758384<9P^2 .
\]
The maximum is at zero-based index 15 with \(H_{ii}=412\), \(h_i=62567728\). [Verifier](../../../code/research-audits/dyadic-single-row/check_rectangular_ritz.py)

Put \(a=\lfloor u/10\rfloor\). Present the cheap coefficient cube in blocks with Grams \(H^{\otimes a}\). Its cheapest column costs \(b=163^a\) and its minimum is one. On the second coefficient track use the metric \(L(3+X^{N/4}+X^{-N/4})\), \(L=2b\). Its four-coordinate sites have Gram \(LF\) with \(F=3I+S_4+S_4^t\) for the negacyclic shift \(S_4\). Group \(128^u\) sites at a time and apply the unimodular tensor basis to their labels. Each written block has Gram \(L(F\otimes H^{\otimes u})\). There are \(t=2^{17u}\) such independent blocks. Each track has the usual scalar mark transported by its integral basis change.

The seed digits vary fastest. The first-to-last seed pivot reset is \(207\cdot218\). At a carry within a block the bare adjacent Gram–Schmidt pivot ratio exceeds \((0.99-1/4)(207\cdot218)>1\), including a carry into a four-site digit. Steps inside the last digit inherit the seed tests. Between expensive blocks the four-site first and last pivots are \(3\) and \(7/3\). The last cheap pivot is \((1/218)^a\) and the first expensive pivot is \(3L\,207^u\). Size reduction is strict by the triangular tensor factors. Every nonzero expensive word costs at least \((3-\sqrt2)L>b\) in the physical coefficient basis. The expensive inverse diagonal is \(3\prod h_{i_j}/(7L)\); every radius on either track is at least one. The final expensive pivot is \((7/3)L(1/218)^u<b\), so the largest-index Gram–Schmidt prefix cutoff also keeps the full prefix.

## The parity comparison on the actual rectangle

Use uniform measure on this rectangle. In one expensive block choose the quartet with every seed index equal to 15. Its four radii agree, with \(R^2\ge (3b/(28L))h_{15}^u\) by rounding. The squared linear amplitude with coefficients \((1,-1,0,1)\) leaves each coordinate mean zero. Exterior coordinates remain independent and centered. Its exact decrease from the block's uniform mean is \(L H_{15,15}^u(4R(R+1)/45+3/5)\), by the four-site computation in the [common-box proof](LLL_REDUCED_CUBE_RITZ.md). This gain is at least \(\Delta=bP^u/105\).

Let \(Y\) be the energy of one whole expensive block. A uniform integer interval of radius \(r\) has variance \(v=r(r+1)/3\le2r^2/3\) and fourth moment at most \(3v^2\). Independence gives \(\operatorname{Var}Y\le2\sum_{ij}G_{ij}^2 v_i v_j\). From \(v_i\le (2b/3)(G^{-1})_{ii}\), the tensor product and \(\operatorname{tr}(F^2)=44\), its standard deviation satisfies
\[
 \sigma_Y\le (2\sqrt{88}/7)b V^{u/2}<3bP^u3^u .
\]

Let \(p\) attain \(\lambda_e\), the least quotient among normalized even amplitudes through degree \(k-1\) depending only on the expensive track. Averaging out some entire block leaves \(q\) with \(\|p-q\|^2\le(k-1)/t\), by product orthogonality and total degree. By stationarity tested against \(q\), the quotient increases by at most \(\sigma_Y\sqrt{(k-1)/(t-k+1)}\). Indeed all other blocks give zero pairing between \(q\) and \(p-q\). In the selected block subtract its mean, then use \(\|q(Y-\mathbb EY)\|=\|q\|\sigma_Y\). Multiplying \(q\) by the quartet amplitude in the averaged block produces an odd trial through degree \(k\), gaining at least \(\Delta-\sigma_Y\sqrt{(k-1)/(t-k+1)}\) over \(\lambda_e\).

For \(k\le\sqrt N=2^{12u+1}\), the loss divided by \(bP^u\) is at most \(6(3/\sqrt{32})^u<1/210\). The uniform cheap mean is at most \(bNP^a\) by the coordinate variance bounds. Since \(NP^{a-u}<4\cdot2^{-6u}\), the pure expensive-odd trial beats \(\lambda_e\) by more than one even after including the cheap mean.

Every globally odd trial that is even on the expensive track has expensive degree at most \(k-1\) after fixing any cheap word. Its total quotient is at least \(\lambda_e\). Thus the entire expensive-even block of the pencil is positive definite at the ceiling threshold. The sectors are orthogonal for both mass and energy. The rational elimination rule returns an expensive-odd witness, as does exact minimization. Every positive-mass extraction uses the expensive track even after gcd division. Comparing with the incumbent returns \(b\). This gives a growing loss at every logarithmic degree.

## Evidence and scope

The [verifier](../../../code/research-audits/dyadic-single-row/check_rectangular_ritz.py) computes the seed constants. On a separate eight-dimensional control it also enumerates the rectangular box and recomputes the selected amplitude's mass and energy. Four expensive coordinates are forced to zero. The other radii are \((3,2,3,2)\). Degree one and degree three give Ritz floors 25 and 11, respectively. Both retain energy 2 against minimum 1. The asymptotic family is verified by tensor identities. Its enormous matrices were not materialized.

In physical coordinates this family is an orthogonal sum of cube axes and blocks of dimension four. Ordinary quantum lattice decomposition followed by exact search on those blocks can solve it from the Gram alone. [Decomposition theorem and cost](AMPLIFICATION_AND_HIGH_MINIMUM_SEARCH_AUDIT.md) The result identifies a failure of basis reduction, coordinate clipping and polynomial extraction together. Acquisition on arbitrary indecomposable inputs remains open.
