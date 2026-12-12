# Searching approximate Fermat defects with unknown real parameters

Let \(F=\mathbb Q(\xi)^+\), with \(\xi\) of order \(4m\) and \(m\ge2\) dyadic. Fix \(p=3\) or \(5\). Let \(s\) be the permutation of the \(m\) real embeddings induced by \(\sigma_p(\xi)=\xi^p\). Write \(D_p(x)=(x^p-\sigma_p x)/p\) for \(x\in O_F\). Suppose original lattice words have an acquired injective integral linear encoding into \(O_F\), with a polynomial-bit inverse and membership test on its image. A written integer \(M\ge1\) bounds the house of the encoded words to be protected. The objective is the original positive rational Gram.

One chart consists of \(m\) explicit polynomials \(t_i(T)\) in \(k\) real parameters and a Boolean domain formula in \(s_0\) additional polynomial signs. Count domain and template degrees together in \(d\ge1\). Coefficients are rational or are given in a single power basis for an ordered real number field of degree \(e\), specified by an irreducible integer polynomial and a rational isolating interval for the chosen real root. The written representation includes all coefficients, signs and isolating data. A chart is formed from the input with its cost charged. The unknown parameter need not have an algebraic or bounded-height description.

Fix a rational budget \(S_*\ge0\). The algorithm lists original candidates containing every protected \(x\) for which **one common admissible \(T\)** satisfies
\[
             m^{-1}\sum_i |D_p(x)_i-t_i(T)|^{2/p}\le S_* .
\]
A minimum is found if one original first is protected and covered in the chart bank. All firsts are recovered if each has coverage in the bank. Check nonzero membership and compare the original rational objective over the union. The list may include points outside the model. The proof requires no decision of whether their continuous parameters exist.

The coarse inverse for a written numerical defect center already yields a small list of integral words. Earlier real-parameter searches sample integer thresholds in physical word coordinates or in a tensor presentation. Here the model is imposed on the signed nonlinear defect; its unknown center can be outside the image of the field and can vary continuously. We form joint signs for that model, including a grid with only \(O(m(M+1))\) thresholds in the scale of the original word. [Inverse of one real defect](A_SINGLE_REAL_FERMAT_DEFECT_RECOVERS_AN_INTEGRAL_WORD.md) · [Real parameter families of physical centers](REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md) · [Rounded tensor trees](SHORTEST_WORD_SEARCH_FROM_ROUNDED_DYADIC_TENSOR_TREES.md)

## A grid through the odd roots

For each parameter define real iterates \(y_i^0=0\) and
\[
 y_i^{h+1}=\operatorname{root}_p(y_{s(i)}^h+p\,t_i(T)).
\]
For an encoded word satisfying the budget at this parameter put \(r_h^2=m^{-1}\sum_i|y_i^h-x_i|^2\). The real odd root satisfies \(|\operatorname{root}_p(a)-\operatorname{root}_p(b)|\le2^{1-1/p}|a-b|^{1/p}\), by minimizing the difference of two \(p\)-th powers at fixed gap. Since \(x_i^p=x_{s(i)}+pD_p(x)_i\), subadditivity at exponent \(2/p\) and the power-mean inequality give
\[
 r_{h+1}^2\le2^{2-2/p}\big(r_h^{2/p}+p^{2/p} S_*\big).
\]
Set \(K_p=2^{1-1/p}\sqrt{1+p^{2/p}}\), \(A=\max(1,\sqrt{S_*})\). Induction gives \(r_h\le K_p^{1+1/p+\cdots+1/p^{h-1}}\max(r_0^{1/p^h},A)\) for \(h\ge1\). Take \(\ell\ge1\) least with \(p^\ell\ge\lceil\log_2(M+2)\rceil\); integer bit operations determine it. Then \(p^\ell=O_p(\log(M+2))\), and
\[
        r_\ell\le K_p^{p/(p-1)}\max(2,\sqrt{S_*}) .
\]

For each embedding \(i\) and integer \(c\in[-M,M]\), form polynomials in the parameters by \(g_0=c\) and
\[
               g_{j+1}=g_j^p-p\,t_{s^j(i)}(T),\qquad 0\le j<\ell .
\]
Successive strict monotonicity of the odd power gives \(y_i^\ell>c\) exactly when \(g_\ell<0\), and \(y_i^\ell=c\) exactly when \(g_\ell=0\). One joint sign vector therefore identifies the clipped chamber of \(y^\ell\) at every site. Assign the integer threshold itself in an equality, the endpoint outside the range, and the rational midpoint in an open unit interval. The resulting single vector depends only on this joint sign pattern. Clipping cannot move farther from \(x_i\in[-M,M]\). Every parameter realizing the pattern thus has all of its covered words within normalized Euclidean distance \(K_p^{p/(p-1)}\max(2,\sqrt{S_*})+1\) of that same representative. Disconnected components with identical signs need no additional representatives.

For comparison, it also suffices to grid the values \(t_i\) directly, clipping at \(\pm\lceil(M^p+M)/p\rceil\). Subadditivity shows that rounding to unit chambers increases the moment budget by at most one. Applying the written-center inverse at each representative gives another proof with \(O_p(m(M+1)^p)\) thresholds. The odd-root grid reduces their count without adding a variable for any intermediate root.

## Exact signs and bit costs

Write \(u\) for one auxiliary real variable for the coefficient-field generator. Include its defining equality and isolating interval in the domain; for rational input omit \(u\). Lift each coefficient polynomial to \(\mathbb Q[u]\). The total degree of every comparison after lifting is at most \((d+e)p^\ell\); domain and isolator polynomials have degree at most \(d+e\). Put \(s'=s_0+O(m(M+1)+1)\), \(D=\max(2,(d+e)p^\ell)\). Let \(\beta_*\) include the total written chart, domain, original instance and encoding bit lengths. A common positive denominator for all input coefficient polynomials has \(O(\beta_*)\) bits. Its \(p^j\)-th power clears each stage \(j\ge1\). The coefficient one-norm before clearing obeys \(\|g_{j+1}\|_1\le\|g_j\|_1^p+p\|t_{s^j(i)}\|_1\). Together these bounds give integer coefficient bit length \(O_p(p^\ell(1+\beta_*+\log(M+2)))\). Dense expansion needs at most \((D+1)^{k+1}\) coefficient slots per polynomial. All numbers used in the subsequent feasibility tests are explicit integers after clearing denominators. In particular, the use of one auxiliary variable requires the common field presentation; the degrees of separately supplied unrelated algebraic coefficients would not give this bound.

Enumerate realizable grid signs deterministically. Starting from the empty prefix, extend each surviving prefix with each of the three signs, keeping it if the existential formula for this prefix and the entire admissible domain holds. The number of prefixes at any level is bounded by \((2+s'D)^{O(k+1)}\), the realizable-sign bound including zero signs (or by the bound on all sampled sign components). An existential test is a one-block real quantifier elimination over integers in at most \(k+1\) variables. Its cost is \((2+s'D)^{O(k+1)}\) integer operations and the intermediate coefficient bit length is the input coefficient bit length times \(D^{O(k+1)}\), with the written Boolean formula length charged polynomially. Testing three extensions over at most \(s'\) stages therefore gives bit cost \((2+s'D)^{O(k+1)}\operatorname{poly}(\beta_*+\log(M+2))\) with a fixed bit exponent. No parameter isolation or rational approximation of a sample point is needed. [Basu–Pollack–Roy, realizable signs](https://doi.org/10.1006/jcom.1997.0434) · [Basu, Theorems 2.15 and 2.18, sign components and one-block quantifier elimination](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf)

For each rational site vector compute approximate coordinates in \(1,e_1,\ldots,e_{m-1}\), where \(e_j=\xi^j+\xi^{-j}\). This is an integral basis with orthogonal squared lengths \(1,2,\ldots,2\) in normalized real mean square. The inverse coefficients are means against \(1,e_j/2\), so error \(1/(100m)\) per computed coordinate changes the normalized distance by less than \(1/10\). Since the site entries have magnitude at most \(M\), \(O(\log(m(M+2)))\) bits of precision suffice with elementary trigonometric interval evaluation. Round these rational coefficients to nearest integers. Choose an explicit upper bound \(R=O_p(1+\sqrt{S_*})\) for the resulting center error before integer rounding, including both grid and Fourier errors. For example \(R=100(2+\lceil\sqrt{S_*}\rceil)\) suffices for the two stated \(p\). A candidate within \(R\) has at most \(4R^2\) coefficients differing from the rounded word, each by at most \(R+1\) integers. Enumerate all such changes, including the unchanged rounded word. Invert the encoding, filter and compare exactly. The resulting deterministic cost after acquiring the encoding and charts is bounded per chart by
\[
 (2+s'D)^{O(k+1)}
 [\,m(3+\sqrt{1+S_*})\,]^{O_p(1+S_*)}
 \operatorname{poly}(\beta_*+\log(M+2)).
\]
This bound charges infeasible trials as well. If no nonzero candidate is found, that chart yields no word.

## Original source, range and a comparison

For original native rank \(r\) and ordinary dimension \(N=rn\), take the smallest dyadic \(m>N\). The square dual orbit frame supplies an integer injective reading \(v=Bz\) and a feasible incumbent with a certified bound \(\sum v_j^2\le C=\operatorname{poly}_r(n)\) throughout its sublevel set. Encode \(x=\sum_{j=1}^N v_j e_j\), so \(M=\lceil2\sqrt{NC}\rceil\) is a **polynomial numerical** house bound. Inverting the written square frame and testing integrality recovers exactly the original source image. Use the costs and bounded-error convention of the frame acquisition. A written coordinate packing with its own certified house bound works equally well. The grid cost above grows with numerical \(M\). A polynomial bit length for \(M\) alone does not give the quasipolynomial conclusion. [Square dual orbit frame and its certified incumbent](../../TIGHT_ORBIT_READINGS.md)

At fixed \(r,p\), take \(m,M,d,e,s_0\) polynomial in \(n\), \(k,S_*=O(\log(2n))\), and at most \(\exp(O(\log^2(2n)))\) acquired charts. If their total formation cost and representation length are bounded by \(\exp(O_r(\log^2(2n)))\operatorname{poly}(\beta)\) in the original bits \(\beta\), then the entire original search has the same form of cost. This searches models selected and written from the source. An arbitrary hidden dictionary incurs its own acquisition cost.

For example, from any polynomial-size acquired dictionary of algebraic site vectors in a common coefficient field, try all supports of at most \(k\) vectors and use their unrestricted real linear combinations. The support choices cost \((1+\#\text{dictionary})^{O(k)}\). The complete real Fourier basis is always one such dictionary, by writing the conjugates of \(e_j\) in the common real cyclotomic power basis via the Chebyshev recurrence. The resulting original reader succeeds whenever a first's defect is within the displayed budget of one of these sparse spans.

In the second marked-cube example of the one-defect source, \(m=2n\) and the signed columns of the specified unimodular change are exactly the firsts in its written coordinates. Each has at most three nonzero coefficients, of magnitude at most \(n+1\); the packing has a polynomial house bound on the first shell. Its defect \(D_3\) involves at most \(6^3+6\) exponential terms, since each occupied \(e_j\) has two. After collecting inverse and signed frequencies this is at most that many real basis vectors, including a possible constant. Thus the automatic sparse-Fourier bank with a fixed support budget and \(S_*=0\) finds every first in this presentation. On the same packing the signed Galois-difference condition at fixed-field dimension \(O(\log^2 n)\) fails at every logarithmic budget, as proved in the cited source. Direct sparse-word search also solves this example. The parameter theorem additionally permits polynomial site profiles of any stated degree and the full fractional-moment error budget. [The two marked-cube presentations](A_SINGLE_REAL_FERMAT_DEFECT_RECOVERS_AN_INTEGRAL_WORD.md#two-presentations-of-the-same-marked-cube)
