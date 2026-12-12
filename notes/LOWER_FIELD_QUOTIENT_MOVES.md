# Native child targets from a lower-field correction to a longer row

Let $R=\mathbb Z[X]/(X^n+1)$ for dyadic $n$, let $\omega$ have order $2n$ modulo the prime $p$, and let $P=\{f:f(\omega)=0\pmod p\}$. Write $q(f)=\sum_i f_i^2$. For $e\mid n$ put $Y=X^{n/e}$. Given two input-generated native rows $s,g$, every word
\[
                    f=s+g\,u(Y),\qquad u\in\mathbb Z[Y]/(Y^e+1)
\]
is native. An attained short word gives the actual pair of conductor targets. In $f=a(X^2)+Xb(X^2)$, return $r=b(\omega^2)$ and $a(\omega^2)=-\omega r\pmod p$. If $f$ is a minimum and both parts are nonzero, each part is shortest in its indicated affine child. Replacing either by a shorter word keeps the other nonzero and would shorten $f$.

For a fixed work parameter $t$, try every support of $u$ of size at most $t$. The vectors $gY^j$ on the support are rationally independent because multiplication by $g\ne0$ is invertible in the field. Each support gives an integral CVP with at most $t$ variables and target $-s$. Squared-energy threshold feasibility uses a positive-definite ellipsoid in these variables. For an original nonzero-word requirement use the union of the $2n$ signed nonzero-coordinate inequalities. This prices arbitrary coefficients on the support in $n^{O(t)}2^{\operatorname{poly}(t)}\operatorname{poly}(\text{input bits})$, including the native check. It charges the chosen source pair and does not enumerate the $[P:gR]$ classes. The following smaller replay uses just signed two-term coefficients.

There is also a test that prices the **entire lower field** before selecting a multiplier. Let $G$ have the coefficient vectors of $gY^j$ as rows, let $D=GG^\mathsf{T}$ and $v=Gs$. Orthogonal projection gives an exact residual budget
\[
       b=B-q(s)+v^\mathsf{T}D^{-1}v .
\]
If $b<0$ the affine space is empty through $B$. For $b\ge0$, the remaining problem is list decoding on $gO_E$ at center $-D^{-1}v$. The coefficient rotation $Y$ is a rationally irreducible isometry of this direction lattice. Its least normalized determinant squared is therefore $(\det D)^{1/e}$. Whenever $b\le(9/16)(\det D)^{1/e}$, the rank-one list decoder at parameter $4/3$ returns every integral multiplier through the original cap in bounded-error quasipolynomial time. The gate is an exact rational comparison after taking the $e$th power. Scan the input row pairs in a fixed order, checking only $n/e$ anchor rotations per pair since $YgO_E=gO_E$. Charge one comparison for every attempted coset and one list for every passing gate. A failure of the gate leaves that coset unresolved. The finite replay prices passing gates by exact rational LDL enumeration and verifies physical membership and energy before accepting. [List-decoding theorem](PUBLISHED_BOUNDARY.md)

## Exact degree-64 comparison

The search input is $n=64,p=110849,\omega=1416$. Its full native basis uses the last site as pivot, the other diagonal entries equal to one, and pivot entries in $[0,p-1]$. Reduce by FLINT with $\delta=0.75,\eta=0.51$ and exact Gram arithmetic. The least reduced-row energy is $C=5$. Use as anchors all signed rotations of the 45 rows with $C<q(s)\le C+4$. For each $e=4,8,16$ and every odd $1\le j\le n/(2e)$, reduce the native basis on the union of the two slots supporting $O_E+X^jO_E$, where $O_E=\mathbb Z[Y]$. Keep its rows with $q(g)>C$. All these directions are primitive over $\mathbb Z$.

On every line $s+mg$, price the two integers adjacent to $-\langle s,g\rangle/q(g)$. Primitivity makes this complete even for rational $m$ subject to integral physical output. If an optimum is zero, every nonzero point on that line has squared norm at least $q(g)>C$. Simultaneous signed rotations account for directions $gY^h$ and both anchor signs. There are 276,480 tested lines up to this symmetry. None reaches $C$.

Next try $s\pm g(1\pm Y^h)$ for $1\le h\le e/2$. Simultaneous rotations and negacyclic signs cover every relative position of two unit coefficients. The 5,160,960 trials attain two distinct signed rotation orbits at cost five. The same direction works in both,
\[
                      g=1+X^4-X^5+X^8-X^{25}-X^{29},\qquad
                      [P:gR]=2{,}247{,}007{,}234.
\]
The index is the absolute resultant against $X^{64}+1$ divided by $p$. The correction itself has $Y=X^4$.

| Anchor of cost seven | Correction | Minimum | Even target | Odd target |
| --- | --- | --- | ---: | ---: |
| $1+X^4-X^5+X^9-X^{12}-X^{19}-X^{24}$ | $-(1-X^4)g$ | $X^4-X^{19}-X^{24}+X^{25}-X^{33}$ | 80915 | 22097 |
| $-1-X^2-X^3+X^5-X^7-X^9+X^{25}$ | $(1-X^4)g$ | $-X^2+X^3-X^7-X^{12}+X^{33}$ | 77893 | 4094 |

To certify minimality independently, list the 8,193 signed unit words on at most two distinct coordinates, including zero. No equal-residue pair with disjoint supports and nonzero difference occurs. Every signed unit word of cost at most four could be partitioned into two such halfwords with opposite coefficients on the second half. A digit of absolute value two through that bound occurs alone and has nonzero residue. These checks exclude all costs one through four.

This fixture was identified in an exploratory scan of the 89 eligible primes in $2^{16} \le p < 2^{17}$. The full unreduced input and the stated row rules alone generate the two winning targets in the replay. The full LLL basis already gives the true energy five. The experiment tests what a lower-field correction adds when the source rows used in the correction are all strictly longer. General coverage by such source pairs is open. [Executable comparison](../code/experiments/lower_field_quotient_moves.py)

Independently of the two-term trials, the complete lower-field scan reaches its first minimum after checking 35,358 cosets and pricing 2,305 lists. For the two displayed anchors the Gram determinant is 2,243,727,424 and the remaining squared budgets are $12257/5921$ and $8052/5921$. Both pass the $4/3$ test. Exact enumeration returns one word in each full rank-16 affine coset.

## Strict improvement on a second input

Take $n=32,p=1390913,\omega=624588$, identified in a separate exploratory scan beyond the degree-32 benchmark interval. Retain **all** 32 rows of the full native basis as anchors and all directions in the restricted reduced bases. The same reduction and degree menu give an incumbent seven. Try the input-defined improvement cap six. All 65,536 rational-scalar lines miss. The 1,441,792 two-term trials reach a single minimum orbit. One word and its native child targets are
\[
 f=-X^3-X^{12}+X^{13}-X^{17}+X^{27}-X^{30},\qquad
 \bigl(a(\omega^2),b(\omega^2)\bigr)=(1243646,545119).
\]
It comes from an anchor of energy eight and a direction of energy nine with $[P:gR]=1{,}770{,}817$. Here the full lower-field scan reaches a rotated representative after 4,149 coset checks and 510 complete list calls. Its first attaining pair has $e=8$, $b=7126/3007$ and $\det D=9{,}042{,}049$. Exactly one multiplier works there. To prove optimality, the independent check compares signed supports of size at most two against those of size at most three, requiring disjointness. It also checks all double digits alone or with one unit digit. These cases exhaust every possible word through five. Thus the improvement from seven to six holds for the original lattice. The family still requires an input source pair whose affine lower-field coset reaches the optimum.

## Recovering an affine space from a written inverse center

A separate criterion prices many inverse classes together. Let $g\in R\setminus\{0\}$, $c\in R\otimes\mathbb Q$, and let $E_1,\ldots,E_r\in R$ be linearly independent over $\mathbb Q$, with $r<n$. All are given. Consider candidate physical words
\[
 f=g(c+z+\textstyle\sum_j\lambda_jE_j),\qquad z\in R,\quad
 \|z\|_1\le Z,\quad\lambda_j\in\mathbb Q,\quad q(f)\le B.
\]
Assume $Z,B\ge1$. For an odd residue $u\bmod 2n$, let $v_u=v(\zeta_{2n}^u)$. Choose $r$ evaluation sites $I_0$ so the $E_j$ evaluation minor there is nonsingular. They exist by invertibility of the full Fourier matrix. For each other site append it to $I_0$ to form $I$. Define the linear reading
\[
       D_I(v)=\det[(E_1)_u,\ldots,(E_r)_u,v_u]_{u\in I}.
\]
For integral $v$, this is an algebraic integer in $R$. Put $C_r=(r+1)^{(r+1)/2}\prod_j\|E_j\|_1$, and choose any positive rational spectral threshold $A$. Call the conjugation indexed by odd $a$ good for $I$ if every $u\in I$ has $|g_{au}|\ge A$. Write $b_I$ for the number of other conjugations. Hadamard and the disappearance of all the $E_j$ columns from the last-column correction give
\[
 \begin{array}{ll}
 |\sigma_a D_I(z)+\sigma_a D_I(c)|\le D_0=C_r\sqrt{nB}/A, &a\text{ good},\\
 |\sigma_a D_I(z)|\le D_1=C_r Z, &a\text{ otherwise}.
 \end{array}
\]
Here $(f/g)_{au}$ is bounded on good sites by Cauchy–Schwarz on the physical coefficients of $f$. No lower bound on an individual bad eigenvalue enters the test.

Whenever $D_0^{1-b_I/n}D_1^{b_I/n}<1/16$ for every needed $I$, these readings determine a computable affine physical space of dimension at most $r$ containing every displayed candidate. For each $I$, use the coefficient lattice $R$ with the weighted norm $n^{-1}\sum_a |x_a|^2/D_a^2$, where $D_a=D_0$ or $D_1$ as above. Use Fourier target $-\sigma_aD_I(c)$ on good sites and zero elsewhere. This weighted norm gives the integral candidate distance at most one. Parseval and the Fourier determinant give normalized lattice covolume $(\prod_a D_a)^{-1/n}>16$. The negacyclic scalar rotation is isometric and rationally irreducible, so its invariant canonical first filtration space is full. The least normalized determinant equals the full normalized covolume. The rank-one list decoder with parameter three therefore returns the unique admissible reading if one exists. The lattice metric and center can be made rational before invoking the decoder. Both arrays respect complex conjugation. Round the real coefficients of the corresponding symmetric negacyclic convolution matrix with entry error less than $1/(4n\max D_a^2)$, maintaining that symmetry. The quadratic form then lies between $3/4$ and $5/4$ of the ideal form. Round the real inverse Fourier center in physical coordinates with Euclidean error below $\min D_a/4$. The candidate distance is then below two and the normalized covolume remains above $8$, sufficient for parameter three. Ties in the good-site tests can be decided by exact cyclotomic arithmetic. The numerical precisions just specified have polynomial bit length in the input and bounds. Amplify the bounded-error calls over the at most $n-r$ required readings. [Decoder and filtration](PUBLISHED_BOUNDARY.md)

Expand each returned algebraic integer reading into $n$ rational linear equations on the physical coordinates of $z$. All readings together have common kernel $W=\operatorname{span}_{\mathbb Q}\{E_1,\ldots,E_r\}$: the pivot sites uniquely interpolate the coefficients of the $E_j$, and the remaining determinants force the predicted evaluation everywhere. The rational matrix $E$ then makes those coefficients rational for a rational $z$. An inconsistent system excludes the branch. Otherwise a rational solution $z_0$ gives the promised space $g(c+z_0+W)$. Intersect it with the original native lattice by integer normal form and price all its words of the required cost in dimension at most $r$. This prices a containing space, which suffices to find a native word when the inverse chart covers a minimum.

For an ordinary polynomial of degree $k<n$ and maximum coefficient $H$, at most $k$ sites have $|g_u|<H/n^k$. For each root of $g$ exclude its nearest sample site in angle. At every other site, after dividing the corresponding factor by $\max(1,|\alpha|)$, its distance is at least $\sin(\pi/n)\ge2/n$. Mahler's coefficient bound gives $H\le2^k M(g)$. Hence the threshold $A=H/n^k$ has $b_I\le k(r+1)$. For a support in a consecutive arithmetic progression with unit stride modulo $2n$, use the corresponding signed isometric change of coordinates, including its action on the frame and center. A general lower-field block may have more bad sites. The exact good-site test still applies.

When $c=0$, all targets for the determinant decoder are zero, so every candidate lies in $gW$. A chart centered at $c=g^{-1}s$ for a written short word $s$ has the same conclusion after replacing $f$ by $f-s$ and $B$ by $(\sqrt B+\sqrt{q(s)})^2$. In that case it gives $s+gW$. The ability to price a nonzero written center leaves the choice of an affine space that contains an original minimum as the remaining problem.
