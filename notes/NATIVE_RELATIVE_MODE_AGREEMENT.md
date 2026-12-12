# How many native-prime Fourier corrections can match short physical lanes?

Let \(n=mb\) be dyadic, \(X\) a primitive \(2n\)-th root of unity, \(Y=X^b\), and \(F=\mathbb Q(Y)\) of degree \(m\). Write a physical word as \(f=\sum_{j=0}^{b-1} f_j X^j\) with \(f_j\in\mathbb Z[Y]\). Its squared coefficient length is \(q(f)=\sum_j q(f_j)\). Fix an odd prime \(p\) and \(\omega\in\mathbb F_p\) of order \(2n\), and put \(\theta=\omega^b\). The original native test is \(f(\omega)=0\). Given a written reference \(g\), let \(z_j=f_j-g_j\) and take any known upper bound \(H\ge q(f-g)\). At cap \(B\) one may use \(2(B+q(g))\). The estimates below apply to every bounded word, hence also to a shortest native word.

A predictor at the native prime assigns
\[
  g_j(\theta)+\sum_{i=1}^r c_i\omega^{a_i j}\qquad(0\le j<b)
\]
with arbitrary amplitudes in \(\mathbb F_p\) and odd exponents. The ordinary relative Fourier predictors have \(a_i\equiv-1\bmod 2m\). Call a match *nonexact* if the displayed value equals \(f_j(\theta)\) but \(g_j\ne f_j\) as physical coefficient blocks. We bound the number of these matches uniformly over the reference, subject to its energy bound, and over all choices of modes and amplitudes. This argument uses the large native prime. Small auxiliary primes used in relative recurrence discovery have different bounds. [Relative Fourier predictors](RELATIVE_PRONY_PRIME_DISCOVERY.md)

## A pair of matching lanes

For one mode choose the least dyadic \(D\le b\) with \(p^{2D/n}>H\), using \(D=b\) if no such choice exists. There are at most \(D\) nonexact matches. For two distinct such matches \(j,k\) put \(s=2^{v_2(k-j)}\). The element
\[
             z_k-X^{a_1(k-j)}z_j
\]
belongs to \(\mathbb Q(X^s)\), vanishes at the prime over \(p\), and is nonzero. Indeed, \(b\nmid a_1(k-j)\), so its two terms occupy disjoint slots in the basis over \(F\). Their squared coefficient lengths add. The arithmetic-geometric mean over the \(n/s\) embeddings and the field norm give
\[
               p^{2s/n}\le q(z_k)+q(z_j)\le H .
\]
If \(D<b\), no two such matches can be congruent modulo \(D\). The case \(D=b\) is automatic.

## Several modes and a fixed coordinate of a determinant

For \(r\ge1\) and \(H>0\) define
\[
             C=(r+1)r^{r/2}\sqrt{mH}.
\]
Choose the least dyadic \(D\le b\) with \(p>C^{n/D}\), or take \(D=b\) if no choice exists. The number of nonexact matches is at most
\[
                  A=\min\{b,\ D r\,r!\}.
\]
For \(H=0\) there are no nonexact matches. An all-zero correction may be represented by one mode with amplitude zero.

It suffices to prove the bound when \(D<b\). Fix a residue class \(j=j_0+Dk\), with \(0\le j_0<D\). Write \(Z=X^D\) and \(N=b/D\), so \(1,Z,\ldots,Z^{N-1}\) form the power basis of \(E=\mathbb Q(Z)\) over \(F\) and \(Z^N=Y\). On the nonexact matched rows of this class form the matrix of modes \(Z^{a_i k}\) and its reduction at \(X=\omega\). The omitted factor \(\omega^{a_i j_0}\) is absorbed into the amplitude. For a nonempty row set the reduced matrix has rank \(1\le t\le r\), since its entries are nonzero. Select \(t\) independent columns and \(t\) pivot rows with nonzero determinant modulo \(p\), and let \(\Delta\) denote the corresponding determinant in \(O_E\).

The reduced target column \(z_j(\theta)\) belongs to the span of the selected columns over all the matched rows. For any extra row the determinant adjoining this row and the target column thus vanishes modulo \(p\). At each embedding its absolute value is at most \((t+1)t^{t/2}\sqrt{mH}\le C\): expand along the target column, apply Hadamard to its unit-root minors and use \(|\sigma z_j|\le\sqrt{mH}\). If nonzero its absolute field norm would be divisible by \(p\), contrary to \(p>C^{[E:\mathbb Q]}\). Hence every such determinant vanishes in characteristic zero. With the selected exponents relabeled, Cramer's rule gives on every matched row
\[
             \Delta z_j=\sum_{i=1}^t \Delta_i Z^{a_i k},
\]
where \(\Delta_i\) is the pivot determinant with column \(i\) replaced by the pivot entries of \(z\). This identity holds directly on the pivot rows.

Fix any nonzero coordinate \(\ell\) of \(\Delta\) in the power basis over \(F\). At each nonexact match \(z_j\in F\) is nonzero, so the same coordinate of the left-hand side is nonzero. Each \(\Delta_i\) has at most \(t!\) occupied basis positions: each permutation term is one monomial in \(Z\) times one scalar in \(F\). For a given such position \(v\), rotation moves it to \(\ell\) only for \(a_i k\equiv\ell-v\pmod N\). The exponent \(a_i\) is odd, hence invertible modulo \(N\), and \(0\le k<N\). At most \(t\,t!\) rows of the class can therefore match nonexactly. Summing over the \(D\) classes proves the bound. The pivot rows and the matching sites occur only in the proof. The allowance is computed from the input by comparing integers, using \(p^{2D}>((r+1)^2r^r mH)^n\).

On the native interval \(p\ge 2^{n/4}\), for polynomial \(H,m\) and fixed \(r\), this gives \(A=O_r(\log n)\). The estimate remains polylogarithmic when \(r\,r!\) and \(r\log(r+1)\) are polylogarithmic. It can be trivial when \(b\) is small or the references have large coefficient length. In particular polynomial *bit length* alone does not give a polynomial bound on \(H\).

## Recovering the physical majority

Let \(G\) be a finite, written reference list. Suppose an unknown weighted ensemble of the predictors above uses members of \(G\), has total weight one, and gives the true modular value with weight at least \((1+\epsilon)/2\) at every lane except at most \(h\), for some \(0<\epsilon\le1\). Each predictor can have its own amplitudes, exponents, reference, and set of correct lanes. Let \(A\) be a common allowance for its rank and height. Then a list constructor can dispense with all amplitudes and modes.

Summed over the lanes, the total weight of correct predictions with incorrect physical references is at most \(A\). At most \(4A/\epsilon\) lanes can lose more than \(\epsilon/4\) weight when replacing predictions by their physical reference blocks. Thus at all but \(h+\lfloor4A/\epsilon\rfloor\) lanes, the reference marginal itself gives the true physical block weight at least \(1/2+\epsilon/4\). Draw an odd number \(s\ge 8\epsilon^{-2}\log(2b)\) of references independently with this hidden marginal. Hoeffding's inequality and a union bound show that some multiset has the correct strict majority simultaneously at all these lanes. When there is no strict majority, use a fixed fallback block.

Enumerate the multisets from \(G\) to find that candidate among the trials. For each, compute its word of lane majorities and try all locations and affordable physical values of at most \(K=\min(b,h+\lfloor4A/\epsilon\rfloor)\) exceptions. Check the original energy, nonzero condition and native prime on every candidate. The cost is
\[
   |G|^{O(\epsilon^{-2}\log(2b))}\,
   (1+b(2\lfloor\sqrt B\rfloor+1)^m)^{O(K+1)}
   \operatorname{poly}(n,\log p,\text{input bits}).
\]
This lists every covered word up to repetitions, even for unknown ensemble weights and unknown bad lanes. It gives a quasipolynomial shortest-word search on the stated coverage hypothesis when \(B\) is polynomial and \(m,h,A,1/\epsilon,\log(2+|G|)\) are polylogarithmic. An explicitly smaller physical edit budget can be tested directly. A miss at that budget excludes only the tested set. Uniform coverage by the reference inventory remains open.

## Physical tests

The replay uses the first sixteen rows of the exact Gram LLL basis at parameter \(.75\) and their negatives, in the published systematic basis order. All selected references have energy greater than four. The selector constructs every distinct componentwise majority of three different signed references in Gaussian blocks (zero on a three-way tie), then tries zero, one and two changed blocks through the fixed cap four. Repeated references in a triple just give an individual-reference template, which is also checked. For two changes a dictionary joins the two actual native correction values on distinct blocks. The independent enumeration of all physical solutions through four runs afterward. These two cases and cap were taken from previous first-shell fixtures. The measured three-reference and two-edit parameters test a smaller library than the worst-case theorem.

| Native input \((n,p,\omega)\) | Triple templates | Verified words with at most 0, 1, 2 edits | All minima |
|---|---:|---:|---:|
| \((32,5953,2840)\) | 1,199 | 0, 2, 56 | 64 |
| \((64,67073,1266)\) | 1,519 | 0, 0, 12 | 128 |

A uniform choice among the distinct triple templates followed by a two-block completion returns a minimum with probability \(144/1199\) and \(20/1519\), respectively. With one permitted change the probabilities are \(4/1199\) and zero. The tables are prepared before choosing a winning template. The individual-reference templates and the all-zero template return no words under the same two-edit budget on either input. Degree 32 took 473,088 correction trials, including 236,544 pair lookups across the three budgets and controls. Degree 64 took 1,191,936 correction trials, including 595,968 pair lookups. Independent checks exclude all 41,728 and 341,504 nonzero words respectively through grade three. One recovered degree-64 word is \(-1+X^3+X^{23}+X^{41}\). The uniform single-mode allowances from the supplied upper bounds are 8 and 16. Even at margin one and no bad lanes, multiplying those allowances by four exceeds the numbers of lanes, 16 and 32. The successful repairs are measured physical agreements; the general upper bound does not predict their edit counts.

A separate check takes the first returned minimizing word on each fixture and compares it with every unsigned source row. At ranks one and two it tries every choice of relative nodes and computes the largest possible number of nonexact matches over all amplitudes. For two nodes, divide through by the first mode and find the largest weighted set of finite-field points on a nonvertical affine line. Both degree-32 and degree-64 inputs give maxima 1 and 3 for this word and reference set. Their rank-two a priori bounds equal the full lane count.

For a nontrivial higher-rank bound on an explicit input, take \(n=32,\ p=96^{32}+1,\ \omega=96\), with sixteen Gaussian lanes. The replay verifies Proth's primality condition with base five. The evaluation ideal equals \((96-X)\) by its index. For nonzero integral \(u\),
\[
  q((a-X)u)=(a-1)^2q(u)+a q((1-X)u)\ge(a-1)^2+2a .
\]
Here \((1-X)u\ne0\) has even squared length since its coefficient sum is even. Thus \(a-X\) attains the minimum at \(a=96\). The test uses a dense native reference \((a-X)v\), with signs of \(v\) computed from the given root. The certified rank-one and rank-two allowances are 2 and 8. Exhaustive control over all modes and amplitudes gives 1 and 2 actual nonexact matches. This prime has 211 bits and lies outside the native exponential interval used for the other degree-64 test. [Native repairs and mode audit](../code/experiments/native_relative_mode_agreement.py)
