# Acquiring multipliers from an integer lift

On a native split-prime energy and score slice let \(h_i\) be the centered
representatives of \(\omega^i\bmod p\). Set \(d_x=\sum_i h_i x_i-pj\), and
scan the carries \(|j|\le B/2\) at squared energy at most \(B\). Write
\(\phi(x)=(1,\text{digit bits of }x)\), \(D=\dim\phi\),
\(A=\sum_x\phi(x)\), and \(F(t)=\sum_{|d_x|=t}\phi(x)\) on \(t>0\).
The [energy and score search](RECIPROCAL_FEATURE_SELECTION.md) reaches
a singleton central bin with constant isolation probability.

Suppose that on all positive distances

\[
 F(t)=\sum_{a=1}^r c_a H(t/s_a)
\]

for a nonzero signed finite atomic measure \(H\) on the positive reals
(written as its atom weights), distinct \(s_a>0\), and independent real
vectors \(c_a\). None of these data are supplied. The following search is
polynomial in \(D\), the numerical energy and score ranges, and input bits,
independently of the size of the support of \(H\).

Compute \(y_k=\sum_x\phi(x)d_x^{2k}\) for \(1\le k\le D+2\). A transfer
indexed by digit, energy and score applies the binomial theorem on each
digit and on the final carry translation. An entry has
\(O(\log(1+A_0)+k\log(2+\max|d_x|))\) bits.
Write \(v_k=\sum_a c_a s_a^{2k}\), \(b_k=\sum_t H(t)t^{2k}\).
Then \(y_k=b_kv_k\), and the unknown off-center total is \(T=b_0v_0\).
Whenever any word lies off center, \(T\) and all the \(y_k\) have positive first
coordinate, so no needed \(b_k\) vanishes. Vandermonde makes every \(r\)
consecutive \(v_k\) a basis. The shift \(S c_a=s_a^2c_a\) takes \(v_k\)
to \(v_{k+1}\). Its characteristic polynomial has no zero coefficients
since the roots are positive.

The first dependent moment determines \(r\). Use \(y_1,\ldots,y_r\) and
\(y_2,\ldots,y_{r+1}\) as domain and image bases. Let \(\alpha,\beta\)
give the coordinates of \(y_{r+1},y_{r+2}\) in the respective bases.
All their coordinates are nonzero by the characteristic polynomial.
Set \(P y_i=(\beta_i/\alpha_i)y_{i+1}\), checking the spans and divisions.
The last image fixes all relative multipliers on the first basis, so \(P\)
is proportional to \(S\). Now \(P^{-1}y_1\) gives the direction of \(T\).
At a singleton \(f\), fix \(T_0=A_0-1\) and recover \(\phi(f)=A-T\).
For \(A_0=1\) use \(A\) directly. Verify any proposed word physically.

Each dilated template lies in the span of the channels by independence.
For any atom \(u\) of \(H\), all \(us_a\) are therefore integer distances
at most \(L=\max_x|d_x|\). The eigenvalues of rational \(P\) have positive
rational ratios \((s_a/s_1)^2\) and nonzero rational sum. Consequently
they are rational. Factor the characteristic polynomial, take exact
positive square roots of the ratios and clear denominators. The resulting
integer scales \(u_a\) proportional to \(s_a\) have \(O(r\log(2+L))\) bits.
Check these conditions on arbitrary fits.

## Checking the cut on every distance

Evaluate by digit transfer the columns
\[
 G_{ai}(X)=\sum_x\phi_i(x)(X^{u_a d_x}+X^{-u_a d_x}-2).
\]
A relation \(\sum m_{ai}G_{ai}=0\) gives a source row
\(\sum_a m_{a,\cdot}\) annihilating \(T\), by the constant coefficient.
This cut applies even when the fitted projective model was spurious.
For \(N=rD\) columns of Laurent radius \(K=L\max u_a\), evaluate at \(N\)
independent nonzero points of an odd prime field of size \(\ell\). The
kernel is the full polynomial kernel over that field except with probability
at most \(2NK/(\ell-1)\). After a common monomial shift, \(h\) independent
polynomials of degree at most \(2K\) have a nonzero determinant on \(h\)
independent indeterminates. This follows by changing basis to distinct
lowest exponents. Its total degree is at most \(2hK\).
To preserve rational ranks as well, take \(\ell>(\sqrt N(2A_0+1))^N\).
This bounds the minors of the coefficient matrix and of that matrix
stacked with the source-sum map. Their rank difference gives the rank of
the projected kernel. All field and exponent sizes are polynomial in bits.

Under the hypothesis these rows span \(T^\perp\). In the convolution
algebra on positive scales let \(W_i=\sum_a(c_a)_i[s_a]\). Then
\(F_i=W_i*H\), so \(W_l*F_i-W_i*F_l=0\). The resulting source row is
proportional to \(T_l e_i-T_i e_l\). These rows span the hyperplane since
\(T_0>0\). Rescaling the entire dictionary preserves the identities.
The defining bin and projection matrices are rational, so their ranks over
the reals and rationals agree. This pays for finding the multipliers as
well as applying them. A uniform bound on winning charts remains open.

## Exact search using integer moments of each prefix

Fix a squared energy \(e\), ordinary score \(s\), and carry \(j\). For a
physical digit prefix \(\pi\), let \(X_\pi\) be its ordinary completions
at this energy and score. For any integer \(k\ge1\) compute
\[
 U_k(\pi)=\min_{\deg P\le k,\ P(0)=1}
       \sum_{x\in X_\pi}P(d_x^2)^2 .
\]
Every native word in this chart has \(d_x=0\), so its multiplicity is
at most \(U_k(\pi)\). Partition the sum by the next digit and minimize
separately to get \(\sum_b U_k(\pi b)\le U_k(\pi)\). The same argument
underlies the [Fourier shell search](FOURIER_SHELL_SELECTION.md). Here
the transfer uses integer moments and exact rational optimization. The
cost is polynomial in the numerical degree \(k\) and the bit length of
the centered coefficients.

Compute \(m_i=\sum_{x\in X_\pi}d_x^{2i}\) for \(0\le i\le 2k\). Cache
raw suffix moments through order \(4k\) by digit, remaining energy and
remaining score. A binomial translation accounts for the prefix and
carry. Use \(l\le k\) maximal with \(H_l=(m_{a+b})_{1\le a,b\le l}\)
nonsingular, allowing \(l=0\). The powers \(t,\ldots,t^l\) on distinct
positive support points have Vandermonde rank equal to the smaller of
\(l\) and the support size. Consequently lowering \(k\) to this \(l\)
keeps the minimum. The Schur complement gives
\[
 U_k(\pi)=\det(m_{a+b})_{0\le a,b\le l}/\det H_l,\qquad \det H_0=1 .
\]
An empty slice has bound zero. If \(L\) bounds all absolute displacements
including suffix and prefix translations, each moment has
\(O(\log(2+A_{\rm box})+k\log(2+L))\) bits, with
\(A_{\rm box}=(2\lfloor\sqrt B\rfloor+1)^n\). The determinants add a
factor \(O(k)\) to this height and \(O(k\log(2+k))\) bits by Hadamard's
inequality.

Retain a queried prefix when \(U_k\ge1\). At each depth at most
\(\lfloor U_k(\varnothing)\rfloor\) survive. At a full word the price is
exactly its target indicator, since \(P(t)=1-t/d_x^2\) annihilates a
nonzero displacement. Thus the search returns every native word in the
chart and certifies emptiness when none survive. Through a cutoff \(B\)
the total number of bound queries is at most
\[
 |\mathcal C_B|+
 n(2\lfloor\sqrt B\rfloor+1)
 \sum_{c\in\mathcal C_B}\lfloor U_{k,c}(\varnothing)\rfloor ,
\]
where \(\mathcal C_B\) includes all tested energies, scores and carries,
including the lower shells. All root bounds are computable before
branching. The per-query and suffix costs are polynomial in \(n,k,B\),
the numerical partial-score range and the input bit length. Scores with
weights \(1,\ldots,n\) have polynomial range at polynomial \(B\).
An unrestricted bound on the displayed sum for a useful choice of
charts and degree is open.

To compare lifts, first sum each one's bounds over its carries for the
same energy and score. This gives a bound \(V_g(\pi)\) for the same
native event in each gauge \(g\) obtained by multiplying the modular
weights by a nonzero scalar. Then
\(\sum_b \min_g V_g(\pi b)\le \min_g V_g(\pi)\) by using a parent's
minimizing gauge on all its children. A child can add gauges while
retaining its ancestors' choices. The cost includes every price tried.

A bounded-error search only needs an estimate on the **minimum shell**.
At fixed energy sum all score and carry bounds to obtain \(V(\pi)\);
gauges may be minimized after these sums. At each prefix of positive
bound give child \(b\) probability \(V(\pi b)/V(\pi)\) and terminate
the trial with the remaining probability. Telescoping gives probability
exactly \(1/V(\varnothing)\) for each native word, since its leaf bound
is one. Exact rational choices use fair bits in expected polynomial time
by rejection from a binary grid onto a common denominator. The
denominator bit length is at most the sum of the individual bit lengths.
A trial makes at most \(n\) digit choices.

Given \(R\ge1\), run \(\lceil R\log(1/\delta)\rceil\) independent trials
at each positive energy through the collision cutoff and return the least
physically verified word found. If \(V_\mu(\varnothing)/M_\mu\le R\),
where \(M_\mu\) is the number of minima, this succeeds with probability
at least \(1-\delta\), irrespective of the bounds on the empty lower
shells. The ratio depends on the original input; its uniform
quasipolynomial bound remains open.

## Replays

The [moment search](../code/experiments/lifted_moment_selection.py) uses Python
and python-flint. From \(n=4,p=73,\omega=10\) it derives \(B=16\), tries
177 nonempty scores and 333 carries, and recovers all eight minima at
squared norm nine. It uses 22,388 digit transitions, each updating several
integer moments. On \(n=16,p=97,\omega=28\), the rank-five trial through
energy three finds no frame on any of the 42 singleton minimum carry
bins, after 185 scores and 367 carry trials. Independent enumeration
checks the digit moments in both fixtures. A failed fit leaves a slice
unresolved.

The [global relation check](../code/experiments/lifted_dilation_cut.py) selects a
degree-four slice by the input-only search. It extracts integer scales
\(2,6,17,19,27\). Combined they give 16 independent source equations on
17 features, compared with 12 on one scale. Fixing the constant feature
recovers \((2,0,1,-2)\). Independent integer binning checks the projected
rank over the rationals and over the test field. The large-field check
uses 371,025 digit updates in addition to the moment search.

The [exact prefix search](../code/experiments/lifted_moment_tree.py) uses \(k=3\)
and the collision cutoff \(B=nb^2\) for the least positive \(b\) with
\((b+1)^n>p\). On the degree-sixteen input above it certifies that
energies one and two are empty, then lists all 64 words at energy three.
The largest root budget is 37, and at most nine prefixes survive in any
one chart at any depth. It uses 11,697 bound queries and 8,941 cached
suffix transitions. On the degree-four input it recovers all eight
minima using 519 queries and 2,069 transitions. For both cases full
enumeration after the search checks each lower shell and the entire
minimum shell.
