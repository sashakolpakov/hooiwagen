The full quasipolynomial quantum exact-SVP target remains unproved. The result
below is an exact scalar-divisor reduction, applicable mathematically to every
input field of degree at least eight and to every module rank. It does not
require a free module or an orthogonal coefficient metric.

Let \(n=2^k\ge8\), \(R=\mathbb Z[\zeta_{2n}]\), and
\(z=\zeta_{2n}^{n/8}\). Thus

\[
z^8=-1,\qquad\bar z=-z^7.
\]

Let \(L\) be an integral positive Hermitian \(R\)-module, with integer pairing
\(B\) satisfying \(B(rx,y)=B(x,\bar r y)\), and \(q(x)=B(x,x)\).
Put

\[
\begin{aligned}
a&=1+z+z^3,\\
s_1&=1+z^2-z^6,\\
s_2&=1-z^4-z^5-z^6-z^7,\\
s_3&=-z-z^4.
\end{aligned}
\tag{1}
\]

There is an exact norm identity in \(\mathbb Z[z]\):

\[
\boxed{\quad
8a\bar a=s_1\bar s_1+2s_2\bar s_2+4s_3\bar s_3+3.
\quad}
\tag{2}
\]

Hence, for **every** \(y\in L\),

\[
8q(ay)=q(s_1y)+2q(s_2y)+4q(s_3y)+3q(y).
\tag{3}
\]

The comparison vectors are nonzero whenever \(y\ne0\). Indeed,

\[
\begin{aligned}
(-1+z^2-z^6)s_1&=1,\\
(z^2-z^5+z^7)s_2&=1,\\
(-1-z+z^2+z^3+z^4-z^5-z^6+z^7)s_3&=2.
\end{aligned}
\tag{4}
\]

An integral lattice has no additive 2-torsion. The positive weights on the right
of (3) sum to ten, while the multiplier on the left is eight. Therefore

\[
\boxed{\quad
y\ne0\Longrightarrow
\exists w\in\{s_1y,s_2y,s_3y,y\}:\quad
w\ne0,\quad5q(w)\le4q(ay),\quad q(w)<q(ay).
\quad}
\tag{5}
\]

In particular,

\[
\operatorname{SVP}(L)\cap aL=\varnothing.
\tag{6}
\]

The same statements hold after replacing \(z\) by any odd power of \(z\).
Thus there are eight explicit conjugate divisor tests. These statements use
only the module action and the balanced positive pairing, so they apply to
nonfree modules as well.

The scalar has algebraic norm 17 in \(\mathbb Q(\zeta_{16})\), as checked by its
integer multiplication determinant. An explicit inverse numerator is

\[
b=7-4z-5z^2-2z^3+6z^4-z^5+3z^6-9z^7,\qquad ba=ab=17.
\tag{7}
\]

Consequently, on an integral lattice,

\[
x\in aL\iff bx\in17L,\qquad y=bx/17\text{ when the test succeeds}.
\tag{8}
\]

The test in (8) is ordinary coordinatewise exact division in the input integer
basis. It supplies the actual preimage \(y\); no closest-vector or
shortest-vector subroutine is assumed. Evaluate the four energies in (5) and
return the least. Repeating any applicable conjugate rule shortens energy by a
factor at most \(4/5\) at each step. Thus the number of successful steps is
\(O(\log q(x_0))\).

For a matrix input with scalar action \(J\), the required action is
\(S=J^{n/8}\). Every polynomial above has fixed degree at most seven. Its
evaluation, division by 17, and the energy comparisons have polynomial bit
cost in the input and current vector. Each step increases coordinate bit
length by at most a polynomial in the input length; together with the geometric
energy decrease this gives polynomial preprocessing. These bit-operation
estimates are mathematical, not a Lean complexity theorem.

[Prime17.lean](../formalization/Prime17.lean) checks the inverse identities, (2), transport
to the arbitrary module energy in (3), nonzeroness, the exact membership
equivalence, (5), (6), and the odd-power variants. It uses a commutative ring
with a conjugation homomorphism, a module with no 2-torsion, and an integer
pairing additive in the second argument with the displayed balance and
positivity conditions. The formal theorem imposes no rank or freeness bound.

The matrix presentation in [Problem.lean](../formalization/Problem.lean) mathematically
provides this structure: polarize the symmetric Gram form, and let the
cyclotomic generator act by \(J\). Construction of that quotient-ring module
and pairing as Lean definitions from the matrix input has not been supplied.
The algebraic norm-17 interpretation is also outside the Lean statement; the
checked inverse and shortening identities do not require it.

The source of the candidate coefficients was linear programming. The proof
uses explicit integer polynomial identities, independently checked by Lean.
[prime17_descent.py](../code/experiments/prime17_descent.py) also checks the identities
with exact integers and evaluates them on nonorthogonal integral bases,
invariant metrics with cross terms, ranks one and two, and field degrees
8, 16, 32, and 64. All 384 shortening instances pass. The
[retained output](../code/experiments/prime17_descent.json) includes the full integer
certificate and membership-check counts.

The script's reusable `normalize` routine performs the exact division and
shortening loop. Eight additional chains start with three forced divisor
factors and finish with vectors passing all eight tests. These checks concern
the scalar normalization routine, not global shortest-vector optimality.

This reduction excludes specified scalar divisors of a shortest vector. It
does not find a shortest vector among vectors passing all those tests. The
remaining primitive-vector optimization, and its quasipolynomial quantum cost,
are still unresolved. The free rank-one dyadic-unit hypothesis in
[ARITHMETIC_ROUTE.md](ARITHMETIC_ROUTE.md) is not assumed by this result; a
subsequent [degree-sixteen counterexample](DYADIC_COUNTEREXAMPLE.md) disproves it.
