# A low-degree polynomial extraction gap on strictly LLL-reduced marked inputs

Alexander Kolpakov

For every dyadic degree \(n\ge128\), put \(k=\lfloor\log_{128} n\rfloor\) and \(m=163^k\). There is a free marked module of ring rank two with true squared minimum one and least written column energy \(m\). Its written basis satisfies the exact \(\delta=99/100\) LLL conditions strictly. The [degree-one Ritz implementation](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py) returns energy **exactly \(m\)**. This holds in any extraction order for its rational threshold witness and either positive-mass extraction rule. Every exact least amplitude has the same obstruction. The squared-energy loss is at least \(n^{\log_{128}163}/163\), with \(\log_{128}163>1.0498\).

A third ring track makes the degree-one result independent of how a rational witness is chosen at the rounded threshold. With a different second track the same loss for the implemented readout holds for every odd trial degree \(\ell\le10^{-7}n\), including logarithmic degrees as \(n\) grows. The construction also gives a rank-one marked cube with the same gap for the menu of all written columns. The extracted-word lower bounds in rank two use the separate costlier track.

## A reduced basis of a cube

The [frozen integer matrix](../../../code/research-audits/dyadic-single-row/lll-ritz-cube/cube128.txt.gz) has size \(128\times128\). Its rows are physical vectors in the ordinary Euclidean cube. Write \(H=BB^t=L\operatorname{diag}(d_i)L^t\) for their Gram and its unit lower triangular factorization. The [integer verifier](../../../code/research-audits/dyadic-single-row/lll-ritz-cube/verify.py) establishes

\[
\begin{split}
 &\det H=1,\quad 163=\min_i H_{ii},\quad 453=\max_i H_{ii},\quad
 d_1=207,\quad d_{128}=1/218,\\
 &0.499959<\max_{i>j}|L_{ij}|<0.499960,\\
 &0.998788<\min_{i<128}\bigl(d_{i+1}/d_i+L_{i+1,i}^2\bigr)<0.998789 .
\end{split}
\]

In particular \(B\) is unimodular. At each step of the verifier, the current integer triangle is a positive scalar multiple of the projected Gram. Dividing its first row by the diagonal pivot gives the size coefficients. The next diagonal divided by that same pivot gives the Lovász ratio before projecting out the present row. Fraction-free elimination updates the triangle and yields \(\det H\) at the last pivot. These are the ordinary size and adjacent Gram–Schmidt tests. [Lenstra, Lenstra and Lovász, §1](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=2)

Take \(B^{\otimes k}\) in lexicographic order. Its Gram has triangular factor \(L^{\otimes k}\) and pivots given by products of the corresponding \(d_i\). Each nonzero strict subdiagonal coefficient has a factor strictly smaller than \(1/2\) in magnitude, and every other factor has magnitude at most one. Adjacent indices without a carry reproduce the base Lovász test. Across a carry suppose a digit increases from \(i\) to \(i+1\), with \(t\ge1\) later digits reset from last to first. The bare pivot ratio is

\[
    \frac{d_{i+1}}{d_i}\left(\frac{d_1}{d_{128}}\right)^t
       >(0.99-1/4)\cdot207\cdot218>1 .
\]

Set \(C_n\) to the orthogonal direct sum of \(n/128^k\) copies of the tensor basis. This number of copies is a power of two from 1 to 64. At a boundary between copies the bare ratio is \((d_1/d_{128})^k>1\). Thus the column basis \(C_n^t\) is strictly reduced, has smallest column energy \(m\), largest \(M=453^k\), and spans all of \(\mathbb Z^n\). Write \(H_n=C_nC_n^t\). The physical cube carries the standard negacyclic action \(J_0\). In written coordinates use \(J=C_n^{-t}J_0 C_n^t\). This marks the whole cube even when \(J_0\) moves sites between the displayed blocks.

Both \(C_n\) and its integral inverse have entries bounded by a fixed constant to the power \(k\). The Gram, transported mark and scales below have entries polynomially bounded in \(n\) and are computable in polynomial time from the frozen seed. With the written order, ordinary exact \(.99\)-LLL using centered size reduction and the adjacent Lovász test makes no changes. The inequalities are strict, including the size tests. Other procedures can choose another order or basis.

## Which track the variational calculation selects

In \(R_n\oplus R_n\), \(R_n=\mathbb Z[X]/(X^n+1)\), take the physical squared norm \(q_0(x)+m q_0(y)\), where \(q_0\) is the coefficient norm squared. Present both copies by \(C_n^t\), cheaper copy first. The Gram is \(H_n\oplus mH_n\). The transition between the two bases satisfies strict Lovász by the first-to-last pivot bound. The minimum is one, and the column incumbent is \(m\).

For grid radius \(R\ge1\) put \(s=R(R+1)/3\). The variational ratio for a Gram \(G\) and a linear amplitude with Euclidean unit coefficient vector \(u\) is

\[
 s\operatorname{tr}G+s u^t K(G)u,\qquad
 K(G)=2G-\frac{6+1/s}{5}\operatorname{diag}G .
\]

This follows from the uniform fourth moments in the [full-Gram calculation](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md). Put \(\nu=\lambda_{\min}(K(H_n))\). A nonzero integral coordinate vector \(b\) represents a native unit, so \(b^tH_nb=1\) and \(\|b\|^2\ge1\). Testing \(b/\|b\|\) gives \(\nu\le2-6m/5<0\). The two blocks of \(K(G)\) are \(K(H_n)\) and \(m K(H_n)\). Its lowest eigenvalue belongs entirely to the costlier second track. The first block stays positive definite in the ceiling threshold pencil, since the separation in variational energy is \(s(m-1)|\nu|>1\).

The implementation's rational witness routine uses symmetric elimination. Mixed entries stay zero. A negative pivot, a null pivot paired with a nonzero off-diagonal entry, or a remaining kernel direction must come from the second track. Back substitution also leaves the first track zero. The same reasoning applies if the elimination order interleaves coordinates. Thus this threshold routine and every exact minimizing amplitude give positive mass only to words with \(y\ne0\). Each extracted word, including after coordinate-gcd division, has energy at least \(m\). Retaining the default incumbent returns exactly \(m\). Rerunning with different written columns as incumbents cannot improve this value, since the lower bound holds for every \(R\ge1\). Every nonzero word on the field line of the primitive extracted word also has nonzero second component. If the extractor instead returns its incumbent by comparison, that column can be in the cheaper track.

## A rational least value for every threshold witness

Keep the cheap unary block and use two additional tracks with invariant physical cost

\[
 L\sum_{j=1}^n(7y_j^2-6y_jz_j+7z_j^2),\qquad L=10M .
\]

Use the interleaved coefficient basis on the two added tracks. Each pair has size coefficient \(-3/7\), first pivot \(7L\), second pivot \(40L/7\) and Lovász ratio one. Boundaries between pairs and after the cheaper block pass strictly at \(\delta=.99\). The eigenvalues of each Gram pair are \(4L,10L\). Its least shifted eigenvalue is \(-L(2+7/s)/5\), strictly below the cheaper block's lower bound \(-(6+1/s)M/5\ge-3M/2\). Any word using the additional tracks costs at least \(4L>m\).

Now multiply the entire Gram \(G\) by 15. This preserves the LLL tests and the default radius. At any integer grid radius the new least variational value is

\[
             15s\operatorname{tr}G-3L(2s+7)\in\mathbb Z ,
\]

since \(3s=R(R+1)\). The ceiling pencil is positive semidefinite. Every nonpositive witness belongs to its least eigenspace on the costlier tracks. Every threshold witness and positive-mass extraction therefore gives energy at least \(15m\) after gcd division. The retained incumbent costs \(15m\), against true minimum 15. All three tracks carry the same abstract dyadic scalar action.

## An extraction gap up to linear trial degree

Keep the cheap unary Gram \(H_n\). For the second track use the positive invariant multiplier \(3+X^{n/4}+X^{-n/4}\) in \(R_n\). Group the four coordinates with each fixed exponent modulo \(n/4\). This gives \(N=n/4\) independent four-coordinate quadratic forms with common Gram

\[
 F=\begin{pmatrix}3&1&0&-1\\1&3&1&0\\0&1&3&1\\-1&0&1&3\end{pmatrix}.
\]

Its GS pivots are \(3,8/3,21/8,7/3\), its greatest absolute size coefficient is \(3/8\), and its three Lovász ratios are \(1,9/8,1\). Its least eigenvalue is \(3-\sqrt2>1\). Multiply this whole track by \(L=32(1+\sum_{ij}|(H_n)_{ij}|)\). Together with the cheap basis it is strictly \(.99\)-LLL, and every nonzero expensive component costs more than the cheap column incumbent \(m\). All scales still have polynomially bounded written entries.

Let \(\ell\) be the greatest odd degree admitted by the trial space. On the full uniform integer box of radius \(R\ge1\), the implementation's exact least amplitudes and its rational threshold witness are odd under negating the expensive track alone if \(\ell\le10^{-7}n\). Consequently every positive-mass extraction has a nonzero expensive component, and retains the default incumbent \(m\) after comparison. This is an assertion about the extracted physical word.

Here is an estimate that also handles restrictions. Let \(t\) expensive sites be intact, each with its original uniform box. At first take \(t=N\). On the expensive variables alone write \(H=\sum_i h_i\), with \(h_i(z_i)=z_i^tFz_i\). In its space of polynomials even under simultaneous negation and of degree at most \(\ell-1\), take a unit least amplitude \(p\) of value \(\lambda_e\). All norms and averages below use the product grid measure. Let \(\Pi_i\) average out site \(i\). In a tensor orthonormal polynomial basis each monomial component has at most \(\ell-1\) nonconstant sites. Orthogonality gives

\[
       \sum_{i\ {\rm intact}}\|(1-\Pi_i)p\|^2\le\ell-1 .
\]

Finite grids cause no degree loss here. One-variable interpolation gives a basis of degrees \(0,\ldots,2R\), chosen alternately even and odd by grid symmetry. Reducing by the odd monic polynomial vanishing on the grid preserves parity and never increases total degree.

Select an intact site of squared error at most \(\theta=(\ell-1)/t\). Set \(q=\Pi_i p\), \(e=p-q\), so that \(\|q\|^2\ge1-\theta\). As \(q\) is in the same even trial space, stationarity gives \(\langle q,(H-\lambda_e)p\rangle=0\). For \(j\ne i\), \(h_j q\) is independent of site \(i\) and orthogonal to \(e\). Therefore

\[
 \frac{\langle q,Hq\rangle}{\|q\|^2}
   =\lambda_e-\frac{\langle q,h_i e\rangle}{\|q\|^2}
   \le\lambda_e+20R^2\sqrt{\theta/(1-\theta)} .
\]

The bound uses \(\|h_i\|_\infty\le20R^2\) on its four-coordinate box. On the vacated site multiply \(q\) by the odd linear amplitude with coefficient vector \(c=(1,-1,0,1)\). We have \(c^tFc/\|c\|^2=5/3\). By the fourth-moment identity the new site's expected energy drops from its uniform mean by \(4s/15+3/5\ge4R^2/45\), independently of the other sites. The resulting expensive-odd trial has degree at most \(\ell\). For \(\theta\le10^{-6}\) it has expensive energy at most \(\lambda_e-R^2/16\).

The full odd trial space splits orthogonally into expensive-even and expensive-odd sectors for both mass and physical energy. Every expensive-even trial, on fixing the cheap variables, has expensive degree at most \(\ell-1\). Its expensive energy is thus at least \(\lambda_e\), also after averaging over the cheap variables with their amplitude weights. The pure expensive-odd trial above pays at most \(R^2\sum_{ij}|(H_n)_{ij}|\) for its independent cheap variables. Consequently the cheapest expensive-even variational value exceeds the full least value by at least

\[
             R^2\left(L/16-\sum_{ij}|(H_n)_{ij}|\right)>1 .
\]

The condition on \(\theta\) holds on the full box for \(\ell\le10^{-7}n\). At the ceiling, the expensive-even block is positive definite. The routine eliminates in the parity-pure monomial basis, so the same block argument as at degree one puts its entire rational witness in the expensive-odd sector, in any monomial order. This proof of extraction does not require a rational least value.

**Coordinate flags.** The argument works simultaneously after any choice of written-coordinate pins in the original box that leaves \(t\) complete expensive sites with \(\ell-1\le10^{-6}t\). If an expensive pin is nonzero, all completed words already use that component. Otherwise every expensive pin is zero. Negating that track still preserves the restricted product grid. The projections and the variational stationarity identity above use only intact sites, while \(\lambda_e\) now includes the costs of all partially restricted expensive sites as well. Cheap pins can have either sign because the cheap pointwise upper bound is uniform. Restricted odd monomials can be linearly dependent; discard zero functions and take an independent basis within each expensive-parity sector. The pure expensive-odd competitor belongs to this restriction. Hence any number of adaptively selected flags of this kind has the same lower bound when each trial is recomputed. Removing almost the entire expensive track or imposing dense linear changes of coordinates can defeat these hypotheses.

One cannot infer the same support statement for an arbitrary mixed rational threshold witness if the least value is nonintegral. A strict rational witness in the odd sector can then be perturbed by an arbitrarily small rational multiple of a cheap coordinate function while retaining a negative threshold deficit. This can give positive mass at a cheap minimum. The ceiling separation bounds its *total* expensive-even squared mass fraction by \(1/(\lambda_{\rm even}-\lambda_{\min})\); it does not force that fraction to vanish. The exact least amplitudes, parity-pure elimination, and integer-threshold degree-one variant above have the stated stronger support property.

**A supplied coefficient budget.** Let \(D\) denote the ordinary dimension of both tracks together. Suppose that, after clearing denominators and dividing out the common gcd, every coefficient of a trial polynomial in the written monomial basis has absolute value at most \(A\ge1\). Set

\[
 W=(2R+1)^\ell
        \left[A\binom{D+\ell}{\ell}R^\ell\right]^2 .
\]

For a nonzero expensive-even component, the fraction of squared mass in that component is at least \(1/W\). Indeed it takes integer values, whereas the absolute value of the whole polynomial is at most the bracketed quantity. A nonzero function represented by a reduced integer polynomial of degree at most \(\ell\) is nonzero on at least \((2R+1)^{-\ell}\) of the grid. To see this, expand in any variable on which it depends, of degree \(j\ge1\). Its leading coefficient is a nonzero reduced polynomial of degree at most \(\ell-j\). Wherever that coefficient is nonzero, at least one of the \(2R+1\) values of the chosen variable survives because \(j<2R+1\). Induction suffices. The same proof applies on every pinned grid above: substitution and reduction by the monic grid polynomial preserve integrality, and the pointwise upper bound on the original trial remains valid.

Take \(L=32(1+\sum_{ij}|(H_n)_{ij}|)(W+1)\). The separation of the expensive-even sector from the full least value now exceeds \(W\). The spectral mass upper bound and the integral lower bound force every admissible rational ceiling witness within this stated coefficient budget to be expensive-odd, simultaneously on all eligible flags. This argument does not depend on the method used to choose the witness. There is no circularity in the radius: for \(3L\ge m,\ L\ge1\), the default incumbent stays \(m\) and the maximum inverse diagonal occurs in the cheap block. Its inverse Gram is positive definite integral with diagonal at least one, while the expensive inverse has operator norm at most \(1/[L(3-\sqrt2)]<1\). The extra scale uses \(O(\log A+\ell\log((D+\ell)R)+\log(1+\sum|H_{ij}|))\) bits. Here the numeric budget \(A\) is supplied before this scale is chosen; a computation allowed to write arbitrarily large coefficients from the enlarged scale need not respect it.

## Verification and scope

From the repository root run

~~~sh
python3 research-audits/dyadic-single-row/lll-ritz-cube/verify.py
~~~

The verifier uses standard Python. The 8,283-byte archive stores integers from \(-6\) through 6. The [generator](../../../code/research-audits/dyadic-single-row/lll-ritz-cube/generate.py) reproduces the rows using CPython 3.14.6, python-flint 0.9.0 and FLINT 3.6.0. It multiplies three block shears, shuffles the rows with a named seed and applies LLL. This was a search for a finite witness. The proof uses only the frozen integer rows and exact verification.

The unmodified unary \(128\)-dimensional cube itself also defeats the default degree-one extraction in this order. Its grid radius is 102889 and its exact Ritz floor is 142380554130058. The first 127 pivots are positive at the ceiling and the last is negative. After 2304 binary splits the raw word has gcd one and energy 140837598026727. The retained column costs **163**, against the physical minimum one. The [specialized exact replay](../../../code/research-audits/dyadic-single-row/lll-ritz-cube/check_readout.py) checks the proposed floor and ceiling at consecutive integers, reconstructs the same rational witness by back substitution, and recomputes the final energy in both coordinate systems. The specialization replaces expansion of a general quartic by its conditional moment identity. For independent uniform integer intervals with mean vector \(b\), diagonal variance \(V\), and fourth cumulants \(\kappa_i\), its signed loss is

\[
(\mathbb E q-U)\mathbb E p^2+
4(c^tb)b^tGVc+2(Vc)^tG(Vc)+\sum_i\kappa_iG_{ii}c_i^2,\qquad p(x)=c^tx .
\]

Each interval law is symmetric about its mean. On \(t\) consecutive integers its variance is \((t^2-1)/12\) and its fourth cumulant is \(-(t^4-1)/120\), including singleton pins. This gives the exact sign at each left-half decision.

The finite calculation yields an infinite one-track family with the same loss. At degree \(n=128\cdot4^j\), present the cube by \(4^j\) orthogonal copies of \(B^t\) in contiguous order, using the transported standard mark. All boundaries pass strict \(.99\)-LLL. Its radius stays 102889. At degree one the least variational value increases by \(s(4^j-1)\operatorname{tr}H\), an integer, so its ceiling increases by exactly the same amount. The first-block threshold pencil is a positive scalar multiple of the original one. With all earlier pivots strictly positive, the back-substitution witness at its negative pivot 127 is unchanged and supported on this first block. During its binary extraction steps the other blocks contribute the constant \(s(4^j-1)\operatorname{tr}H\). Thus the entire first raw block repeats exactly, carries gcd one, and already has energy 140837598026727. The returned unary incumbent costs 163 in every such degree; the true minimum is one. The growing extraction gap above is for ring rank two.

The [degree-16 unary power-basis example](affine-orbit-unit-control/README.md) supplies a separate direct comparison. On that \(3/4\)-LLL basis the generic implementation at degree one has grid radius 1, Ritz floor 981 and ceiling 982. Across 32 binary splits it produces a primitive word of energy 786 and retains the column of energy 100. Independent complete enumeration gives true minimum 90.

The cubic family has explicit shortest vectors in physical coordinates. Its reduced written basis and the degree-one readouts miss these witnesses. Approaches using the supplied marking, another basis or the cheaper orthogonal summand remain available. Unrestricted exact SVP in quasipolynomial time remains open.
