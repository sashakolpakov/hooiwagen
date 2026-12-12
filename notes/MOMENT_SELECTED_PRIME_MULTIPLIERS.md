# Selecting an original prime multiplier from donor moments

Let $p$ be an odd prime and $h=(1,\omega,\ldots,\omega^{n-1})$ modulo $p$. A native word $x\in\mathbb Z^n$ satisfies $h\cdot x=0\pmod p$. Consider all original row lifts
\[
     b\in\mathbb Z^n,\qquad b\equiv t h\pmod p,\qquad t\in\mathbb F_p^* .
\]
This permits arbitrary integer carries in the row. Any zero of $b\cdot x$ passes the original native test.

Let $D$ be a finite, input-priced integer donor record. One choice is the physical difference of two independently sampled words from two specified windows. Write $Q=\|D\|^2$ for coefficient energy and take an integer physical cap $B$. Assume ordinary joint moments through degree six and the same unnormalized moments under recursive address bisection of the donor records. For independent words both prices expand into products of single-donor prices. The number of scalar moments is polynomial in $n$, independent of $p$. The complexity statements below charge these prices, address length, rational bit heights and all explicitly tried donor windows.

If $E Q=0$, this source emits only zero. Otherwise tilt its law by $Q/E Q$ and denote the resulting expectation by $E_\rho$. Set
\[
 C=E_\rho[DD^\top],\quad S=\operatorname{im} C,\quad
 \tau=1-E_\rho[Q]/(B+1).
\]
Here $S$ is the rational span of the nonzero physical support. For every lift define
\[
        G_b(D)= Q\big[B+1-Q-(B+1)(b\cdot D)^2\big].
\]
A positive value yields a nonzero native difference through $B$. A positive expectation is equivalent to $b^\top C b<\tau$. One can descend to a positive record by unnormalized signed prefix sums, keeping the same $b$. Each positive node has a positive child. These arguments also apply when the total positive fraction is arbitrarily small. If $\tau\le0$, every expectation in this family is nonpositive.

## Recovering the multiplier as a rational direction

Choose independent integer probes $v_1,\ldots,v_d\in S$ that span $S$. The probes can come from the actual records or any other explicit basis. Put $r_i=h\cdot v_i\bmod p$, $\ell_i=v_i^\top C^+v_i$, and for $\tau>0$ let $M_i=\lfloor\sqrt{\tau\ell_i}\rfloor$. Cauchy–Schwarz on $S$ proves that every positive lift has integer readings
\[
        y_i=b\cdot v_i\equiv t r_i\pmod p,\qquad |y_i|\le M_i.
\]
The $M_i$ are obtained by rational comparisons. The same argument works for any prescribed loss upper bound in place of $\tau$.

Suppose some $r_i\ne0$ and there is such a pivot $i$ with $2M_iM_j<p$ for every $j\ne i$. If $M_i=0$, no compatible reading exists. Otherwise choose the sign with $y_i>0$. For each $j\ne i$, seek *any* two integers in the rectangle
\[
        1\le v\le M_i,\quad |u|\le M_j,\quad
        r_i u-r_j v\equiv0\pmod p,
        \qquad v\not\equiv0\pmod p .
\]
Every solution has the same rational $u/v$ since the determinant of two solutions is a multiple of $p$ with absolute value at most $2M_iM_j<p$. For $M_j=0$, the only possible ratio is zero, and it requires $r_j=0$. For $M_j\ge1$, the product bound implies $M_i<p$. In this case one may use Euclidean continued fractions. With $c=r_j/r_i\bmod p$ represented in $[0,p-1]$, put $m=(cv-u)/p$. Then
\[
             |c/p-m/v|\le M_j/(pv)<1/(2v^2).
\]
The reduced fraction $m/v$ is a convergent of $c/p$ by the continued-fraction criterion. This includes equality of the two rationals. Test its polynomially many convergents by the displayed rectangle, with $u'=cv'-pm'$ for a denominator $v'$. Reducing a valid $m/v$ also divides $u$ by the same integer. An empty rectangle excludes every positive lift with these bounds.

If all ratios exist, they give one primitive integer vector $w$ for the simultaneous reading line, choosing $w_i>0$. Use Smith form on the following homogeneous integer equations, with $V$ having rows $v_j^\top$:
\[
                    Vb=a w,\qquad b=t h+p z .
\]
Here $a,t\in\mathbb Z$ and $z\in\mathbb Z^n$. An integer representative of $h$ is fixed. Project the integer solution lattice onto $a$ to obtain $a_0\mathbb Z$. If the image is zero, no nonzero-pivot solution exists. Otherwise recover a lift for its least positive generator $a_0$ by the same Smith computation. The multiplier is determined modulo $p$ by $a$, since $t=a w_i/r_i\bmod p$. If $t(a_0)=0\bmod p$, it is zero on the entire image and every compatible nonzero multiplier is excluded. In every other case this generator minimizes $b^\top C b$ on the compatible reading line with nonzero multiplier. Indeed $V$ is injective on $S$, so the restriction of the functional $b\cdot D$ to the entire support scales exactly with $a$. The generator may be tested by its original signed expectation. If a positive lift existed, the recovered lift is positive.

When all $r_i=0$ and $M_i<p$ for each $i$, every positive lift would have $Vb=0$. Test $Vb=0,\ b=h+pz$ directly. Any solution with originally nonzero $t$ could have been multiplied by its inverse modulo $p$ to give this specified multiplier. A solution shows that every physical donor record is native. This reasoning works on a rationally spanning probe basis even when its integral span is unsaturated.

Thus a single tested set of probes can decide existence of **any positive original raw lift on the source**, then read a witness, without testing the $p-1$ multipliers. The permitted absolute widths can be exponential. Only the comparison of their pairwise products with $p$ enters. When widths are small in numerical value there is also a direct option without the product test. Enumerate $t=y_i/r_i\bmod p$ for one pivot, then enumerate the at most $1+\lfloor 2M_j/p\rfloor$ possible integer lifts at every other site. Exact integral consistency and the original moment test still apply.

## Wider multidimensional windows with a fixed number of free readings

The following alternative requires no nonzero pivot. Fix an integer $s\ge1$. For a subset $J$ of independent probe rows let $V_J$ be its row matrix and $H_J=V_J C^+ V_J^\top$. Positive lifts project inside the rational ellipsoid
\[
                 y^\top H_J^{-1}y < \tau .
\]
This follows by minimizing $b^\top C b$ on $S$ subject to $V_J b=y$, or by the orthogonal-projection inequality after whitening $C$. On this ellipsoid impose the local congruences $y_j=t r_j\bmod p$ with one common scalar. For this local step zero multipliers are allowed. Let $W_J$ be the rational linear span of these integer points. Find it by starting at zero and repeatedly using fixed-dimensional integer feasibility. For each integer normal of the current span, test the two inequalities requiring the normal to take a value at least $1$ or at most $-1$. A point found is added as a basis vector. The integer variables are local readings, their wraps and $0\le t<p$. Clear rational denominators to express the strict quadratic inequality on integers. For $|J|\le s+1$ these calls cost $2^{\operatorname{poly}(s)}$ times a polynomial in their bit length. [Hildebrand and Köppe, integer minimization for quasiconvex polynomials](https://doi.org/10.1016/j.disopt.2012.11.003)

For $k=s+1$, any $k$ such reading vectors as columns give an integer matrix whose determinant is divisible by $p^{k-1}$. Its reduction has rank at most one. If a column is nonzero modulo $p$, subtract suitable integer multiples of it from all other columns to make them divisible by $p$; otherwise every entry is already divisible by $p$. On the other hand whiten the ellipsoid by $H_J^{-1/2}$ and use Hadamard's inequality to bound the absolute determinant by $\tau^{k/2}\sqrt{\det H_J}$. Thus
\[
         \tau^{k/2}\sqrt{\det H_J}\le p^{k-1}
         \quad\Longrightarrow\quad \dim W_J\le s .
\]
The endpoint is allowed because the original ellipsoid is open. A weaker sufficient condition from just the coordinate bounds is $k^{k/2}\prod_{j\in J}M_j<p^{k-1}$. In particular widths below $p^{1-1/k}/\sqrt{k}$ suffice.

Process probes in their written order. The current superspace of all surviving readings on processed probes is kept as a graph over a subset $I$ of at most $s$ coordinates on which projection is bijective. Append probe $j$ and compute $W_{I\cup\{j\}}$. Restrict the new coordinates $(y_I,y_j)$ to this space and use the old graph to express every earlier coordinate. Every globally positive lift remains. If the extended space still has dimension at most $s$, choose an independent subset of its current coordinates as the new pivots and continue. At a larger dimension report that the priced projection at this step did not reduce rank. If the determinant test holds whenever $|I|=s$, the larger dimension never occurs. An actual local span can also pass when the determinant test fails.

At full coverage the physical projection $y=Vb$ lies in a computed rational space $W$ of dimension at most $s$. Using Smith or Hermite form, project the full integer equations $Vb\in W,\ b=t h+pz$ onto $(y_I,t)$. Keep a lift of its integer image generators. In a basis of this image lattice, impose $1\le t\le p-1$ and the *original* quadratic loss strictly below $\tau$, expressed on $W$ by the full $V$. This convex integer problem has dimension at most $s+1$ and returns a lift whenever any signed-positive row exists. Restricting to the scalar interval loses no nonzero residue since $t$ can be changed by $p$ with an adjustment to $z$. There is one local span computation per new probe. Store rational constraints on the original processed coordinates when updating graphs. Each step adds equations from an at-most-$(s+1)$-dimensional local calculation; row reduction of the cumulative system keeps bit lengths polynomial in the input and number of probes. Both the small-rank promise and failure of that promise are checked on the given source.

## Acquiring the probes from the same source

Put $\ell(D)=D^\top C^+ D$ and $C_4=E_\rho[\ell(D)DD^\top]$. Both matrices are determined by the stipulated moments. Choose a rational $K$ such that $K C-C_4$ is positive definite on $S$. Rational elimination tests this condition. One may double $K$ to find it. The trace of $C^+C_4$ plus one is also an upper bound. If a current list spans a proper subspace $L\subset S$, choose rational $v\in S\cap L^\perp\setminus\{0\}$. Then
\[
            E_\rho[(v\cdot D)^2(K-\ell(D))]
                      = v^\top(K C-C_4)v >0 .
\]
Unnormalized prefix descent with the weight $Q(v\cdot D)^2(K-\ell(D))$ returns an actual integer $D\notin L$ with $\ell(D)<K$. Repeating at most $d$ times produces a basis of attained readings. This construction does not require a lower bound on the probability of the selected record. If $2\tau K<p$, the single recovered basis meets the rational reconstruction conditions at all sites. More generally its actual $M_i$ may pass the pivot test even when this uniform estimate fails.

The criterion concerns the distribution of the donor records and their original energy. It does not ask for a successful multiplier to occupy any specified fraction of the $p-1$ choices. A large measured fourth moment can obstruct this basis construction. Independently, the signed witness expectation may be nonpositive for every raw lift. The argument supplies no all-input bound on either quantity.

## Simultaneously recovering an original carry and integer corrections

On a single donor window form the integer feature vector
\[
       Z=(D,1,\psi_1,\ldots,\psi_m),\qquad h'=(h,0,\ldots,0),
\]
where the $\psi_j$ are input-written integer functions of the same record. Keep the *physical* $Q=\|D\|^2$ in the source tilt and signed score. Replace $D$ by $Z$ just in the fitted reading, its covariance and its probes. A coefficient vector congruent to $t h'$ has reading
\[
         b\cdot D+p(c_0+c_1\psi_1+\cdots+c_m\psi_m).
\]
Its zero enforces the original prime condition with an unknown affine carry. All coefficient heights for the intercept and the corrections enter the Smith computation together. Given the moments $E[QZ^{\otimes j}]$ through $j=4$, $E[Q^2]$, and the required prefix restrictions, the previous proof applies verbatim to this fit. In particular the pricing cost can be independent of the numerical height of the carry. The test optimizes over one *fixed written dictionary* and all its integer parameters. Different dictionaries require their own costs.

If the cube coordinates of $D$ have degree at most $s_D$ and the entries of $Z$ degree at most $s_Z$, apply the Walsh bound below to $D_l(v\cdot Z)$ of degree at most $s_D+s_Z$. The factor is $N_{s_D+s_Z}E Q$. This supplies the same basis and multiplier guarantee in the augmented feature space wherever the prime exceeds twice $\tau$ times this factor. The rotation estimate for an uncorrected linear row at the end of this note does not apply to these path-dependent carries.

## A uniform tap price for independent switches and fixed-size allocations

Suppose the donors are driven by a uniform $m$-bit cube and each physical coordinate of $D$ is a multilinear polynomial of degree at most $s$ in these bits. Put
\[
                     N_{2s}=\sum_{j=0}^{\min(2s,m)} {m\choose j}.
\]
At any cube point, the squared value of a polynomial $F$ of degree at most $2s$ is at most $N_{2s}E[F^2]$. Indeed its Walsh coefficient vector has squared norm $E[F^2]$ and the evaluation vector has $N_{2s}$ entries of modulus one. Apply this to each $F=D_l(v\cdot D)$ and sum. For every nonzero record this gives
\[
       (v\cdot D)^2
          \le \frac{N_{2s}\,E Q}{Q(D)}\,v^\top C v
          \le N_{2s}\,E Q\,v^\top C v.
\]
Taking the supremum over $v$ in the support span gives $\ell(D)\le N_{2s}E Q$. Consequently the tap selector covers **every positive lift on every such cube** when $2\tau N_{2s}E Q<p$. In particular this holds at exponentially large native primes for affine physical switches with polynomial size and energy. A representation of $D$ by its explicit degree-$s$ coefficients prices the required moments and their bit-prefix restrictions in $m^{O(s)}\operatorname{poly}(n,\text{bit heights})$ by multiplication in the multilinear Walsh basis. The construction does not choose a favorable switch setting.

The same bound holds under a uniform transitive family of allocations when its symmetries preserve the space of degree-at-most-$2s$ functions. For any orthonormal basis of that function space its sum of squared evaluations is invariant under the group, hence constant and equal to the dimension. Fixed-size subsets, products of such slices, and uniform permutations of a prescribed digit multiset all have this property for their ordinary coordinate polynomials. Use the dimension of that polynomial space, bounded by the number of written monomials. On fixed-size binary slices one can price each monomial without a table of allocations. The expectation of a product of $j$ distinct coordinate bits on the slice of size $k$ among $m$ sites is $(k)_j/(m)_j$ using falling factorials. A consistent prefix gives a smaller slice with the known remaining size. Product slices factor.

For an affine fair-bit cube at a constant nonzero physical grade, the existence of a positive lift is restrictive. Write $D=d_0+\sum_i \xi_i d_i$ with $\xi_i\in\{0,1\}$. Since $\rho$ is now the ordinary law, positivity gives
\[
        \tfrac14\sum_i(b\cdot d_i)^2
          =\operatorname{Var}(b\cdot D)
          \le E_\rho(b\cdot D)^2 < \tau \le 1 .
\]
At most three increments have a nonzero integer reading. Four increments with nonzero original prime residues exclude positivity for the whole family at this constant grade. The multiplier search theorem therefore addresses a different issue from the existence of a useful donor window.

## Why averaging the donor window over all rotations loses this certificate

In the native cyclotomic coefficient metric, take $R=\mathbb Z[X]/(X^n+1)$, $n$ a power of two, and $p$ split with $\omega$ of order $2n$. Every polynomial whose coefficient vector $b$ is congruent to $t h$, $t\ne0$, vanishes at all but one of the $n$ prime sites because the finite geometric sum vanishes unless $\omega\$ times the site equals one. Therefore $p^{n-1}\mid N(b)$. For every nonzero integral $D$, the squared correlations with its $n$ rotations sum to $q(\bar bD)$. Parseval and arithmetic-geometric mean give
\[
   \frac1n\sum_{j=0}^{n-1}(b\cdot J^jD)^2
       =\frac{q(\bar bD)}n\ \ge\ \frac{|N(\bar bD)|^{2/n}}n
       \ \ge\ p^{2-2/n}/n .
\]
On a rotation-averaged source this exceeds the necessary loss $\tau\le1$ whenever $p^{2-2/n}>n$. The non-invariant covariance measured on the specified donor window is essential here.

## What affine graphs observed on the foreign records determine

There is a separate exact extrapolation when the donor observables are an additive integer defect $e$ and a reading $T$. Here $e=0$ must already enforce the desired original prime condition on the specified chart. For instance $e=h\cdot x-pj$ tests a single written raw carry $j$; all other required carries and physical caps must be charged separately. Assume the full source and its address prefixes price polynomial moments in $e,T$ through degree $2s+2$.

Seek a polynomial $P(e,T)$ of total degree at most $s$, monic of degree $s$ in $T$, whose coefficients satisfy
\[
                        E[e^2 P(e,T)^2]=0 .
\]
Compute the kernel of the rational moment Gram of the monomials with weight $e^2$, then impose the monic constraint. If all attained foreign observations lie on at most $s$ nonvertical affine graphs, such a polynomial exists by multiplying their affine equations, with extra monic factors if necessary. Conversely a found fit vanishes on every foreign observation by positivity. Compute the full unweighted $E[P^2]$. A positive value locates a genuine $e=0$ record by signed prefix descent (and that record has $P(0,T)\ne0$). If this value is zero, every genuine target present on this same source belongs to the at most $s$ roots of the explicit monic polynomial $P(0,T)$. An ensuing window at any such root still requires a physical price. No foreign fit alone constrains an unobserved target outside the support on which the unweighted test was performed.

For scalar $e$, if a particular graph $T=\lambda e+b_0$ contains more than $s$ distinct attained foreign defect values, $P(e,\lambda e+b_0)$ vanishes identically by univariate interpolation. Thus this affine factor, including its multiplier, occurs in any fit and ordinary polynomial factorization finds it. For a vector defect, the corresponding statement requires that evaluation on that component detect every nonzero degree-$s$ polynomial in the defect coordinates. Replace the Gram weight by $\sum_i e_i^2$. Larger populations with only a few distinct defect values do not by themselves identify an affine continuation.

For additive readings on a finite-field donor DAG, replace the positive rational Gram by an attained evaluation span. Translate the vector of all monomials in $(e,T)$ of degree at most $s+1$ through each edge by the binomial theorem. At each node retain an actual-history basis over the field; additive translations give the exact span at the terminal. Solve for coefficients with $e P(e,T)=0$ on that span, monic as above. A full terminal basis history with $P\ne0$ is then an actual zero-defect exception. If all basis histories give zero, every genuine reading on the source satisfies the named polynomial. This finite-field formulation needs the same charged native equivalence of the zero defect. It does not infer support from cancellations of a Gram in positive characteristic.
