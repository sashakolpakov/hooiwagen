# Selecting a Gaussian fiber from bounds on the original coefficients

Consider the native split-prime ideal of words \(x\in\mathbb Z^n\) with
\(\sum_j x_j\omega^j=0\bmod p\), with squared coefficient norm. Its
quadratic extension gives an integral linear map \(x\mapsto T x\) into
the Gaussian integers. For a specified label, two signed-cycle
minimizations compute a least-energy **nonzero** preimage. Every preimage
of a native label satisfies the original congruence. The problem here is
to choose the label from the input. [Terminal map and price](NATIVE_TARGET_SELECTION.md)

## A matrix upper bound from the shell

Let \(X\) be the ordinary integer shell of energy \(e\) and fixed linear
score. Write \(b_x=(1,x)^t\). Let \(B\) have rows \(b_x^t\), and \(C\)
have the native-vanishing carry-polynomial columns on the same rows.
Let \(\Pi_C\) denote orthogonal projection onto the column space of \(C\).
The following matrix can be computed without listing \(X\):
\[
 H=B^t(I-\Pi_C)B
   \succeq \sum_{x\in X\ {\rm native}} b_x b_x^t .
 \tag{1}
\]
Indeed, each native row of \(C\) is zero, so that row of the projected
residual \((I-\Pi_C)B\) is unchanged. Squaring the residual gives (1).
To form \(H\), compute the three Gram blocks for \(B,C\), and solve on
independent columns of \(C\). The entries involving digits need at
most two digit marks or one digit mark and one power of a lift.
The usual energy/score recurrence prices them. The cost is polynomial
in \(n,e\), the score range, the number and degrees of the columns, and
the bit lengths of the lifts. [Carry-polynomial transfers](JOINT_CARRY_SELECTION.md)

Every native \(b=b_x\) is in the ellipsoid
\(\mathcal E=\{H^{1/2}u:\|u\|^2\le1\}\). In fact, \(H\succeq bb^t\)
is equivalent to \(b\in{\rm range}(H)\) and \(b^tH^+b\le1\).
This statement includes singular \(H\). Its intercept-only consequence
is the scalar bound \(H_{00}\) on the number of native words.

## Projecting a prefix to its affordable labels

Fix the intercept, score and a prefix of physical digits by \(Ab=v\).
Set \(D=AHA^t\). If \(v\notin{\rm range}(D)\), discard the prefix.
Otherwise put
\[
 c=HA^tD^+v,\qquad R=1-v^tD^+v,\qquad W=H-HA^tD^+AH.
 \tag{2}
\]
Discard the prefix if \(R<0\). Extend \(T\) by a zero intercept column.
The exact continuous label projection of this section is
\[
              Tc+(TWT^t)^{1/2}\{u:\|u\|^2\le R\}.
 \tag{3}
\]
To prove it, impose \(AH^{1/2}u=v\) on the unit ball. Its least-norm
solution has squared norm \(1-R\). The remaining freedom is an
orthogonal ball in the kernel. Mapping this ball by \(TH^{1/2}\)
gives (3). Independent rows suffice in computing all the rational
centers and Gram matrices.

In parallel solve the integral linear equations for the given digits,
score, rational annihilators of \({\rm range}(H)\), and the original
congruence, using an extra integer for its multiple of \(p\). Map one
particular solution and its full integer kernel by \(T\). This gives
the actual affine image lattice of these linear constraints. Keeping
its index matters. If it is nonempty, its rational affine span is the
span of the unrestricted linear section after mapping by \(T\), since
the congruence has finite index. Intersect this lattice with (3).

For a positive cap \(C_0\), this intersection can be enumerated in
\((C_0+1){\rm poly}(\text{bit size})\) time or reported to exceed the
cap. Rank zero and zero budget require a single point-membership test.
Rank one gives a rational quadratic interval. In rank two, transform
to the lattice coordinates and Gauss-reduce in the inverse shape
metric. In its Euclidean picture the reduced basis has a shortest
vector of length \(l\) and transverse row spacing at least
\(\sqrt3\,l/2\). Enumerate parallel rows meeting the disk. A row
whose chord has length at least \(l\) contains a point. For disk radius
\(r\ge l/2\), each boundary strip of thinner chords has thickness at
most \(r-\sqrt{r^2-l^2/4}\le l/2\). Each such strip contains at most
one row. For \(r<l/2\) at most two rows meet the disk. Rational interval
endpoints are tested by integer square roots. The row count before an
overflow is thus \(O(C_0+1)\), independently of the magnitude of the
Gaussian coordinates.

If the list fits, price every label and verify its returned word. The
terminal solver may choose a different score or prefix. Its word still
has the tested native label and its energy is no greater than the
energy of any word in the fiber. If the cap is exceeded, branch on
the next physical digit. At a full prefix the image contains at most
one label. A native word of energy \(e\) therefore either reaches a
priced fiber or the search has already found a native word of energy
at most \(e\). Searching increasing energies, with all scores up to
negation, gives the exact first shell. An inconclusive capped search
must keep its unexamined prefixes open.

Let \(V\) count visited overflow prefixes across all tested energies
and scores, and \(N_0\) count root slices. Through energy \(B_0\) there
are at most \(N_0+(2\lfloor\sqrt{B_0}\rfloor+1)V\) nodes, including
the rejected children. The cap cost above, rational arithmetic,
suffix feasibility, and terminal prices are charged per node. The
individual label coordinates have polynomial bit length by the terminal
recurrence; at each halving its coefficients grow at most quadratically
in magnitude, over \(\log_2 n\) levels. The bound gives a
quasipolynomial algorithm when the numerical shell parameters are
polynomial and \(C_0,V\) are quasipolynomial. A uniform bound on \(V\)
for the native family is open.

## A sufficient spectral test that dispenses with prefix branching

Condition only on the intercept and score in (2) and drop the intercept
coordinate from \(c,W\). For any rational \(\delta\ge0\), let \(d\)
be the number of eigenvalues of \(W\) strictly above \(\delta\), and
put \(s=\min(n,\lfloor4R\delta\rfloor)\). There is an exact selector for
this slice in
\[
 \big(2+n(1+\sqrt e)\big)^{O(1+d+s)}{\rm poly}(\text{bit size}).
 \tag{4}
\]
For optimization, one cheap minimum-attaining slice suffices under a
proved coverage bound. Fix a total cap per slice and visit all scores
and energies through a known upper bound. Return the least energy of
the physically verified outputs. If even one minimum-attaining slice
finishes within the cap, this returns the exact minimum. The total
work is at most the number of slices times the cap, plus setup. This
scheduling argument gives no optimality certificate if coverage is
unknown and some cheaper slices timed out.

Rational symmetric elimination gives \(W-\delta I=G_+-G_-\), with
\(G_\pm\succeq0\) rational and \({\rm rank}(G_+)=d\). This follows by
diagonalization by congruence; a nonzero off-diagonal entry with both
diagonals zero gives a nonzero rational pivot by adding two coordinate
vectors. On the orthogonal complement of \(L={\rm range}(G_+)\), the
quadratic form of \(W\) is bounded above by \(\delta I\). Hence every
true \(x\) has squared distance at most \(R\delta\) to \(c+L\), by the
projected-ball formula. The affine flat is rational even when the
spectral subspace of \(W\) is irrational.

In this flat, enumerate the cells, including their faces, cut out by
the coordinate half-integers between the allowed integers
\(-\lfloor\sqrt e\rfloor,\ldots,\lfloor\sqrt e\rfloor\). Each cell
defines one coordinatewise nearest integer word, with a fixed tie
convention and clipping to this range. There are
\((2+n(1+\sqrt e))^{O(1+d)}\) such cells. For an explicit enumeration
insert the hyperplanes one at a time, testing both open sides and the
equality face of each current cell by rational linear programming.
Strict feasibility uses a common positive slack bounded above by one.
The arrangement count follows by restricting newly split cells to
the inserted hyperplane and inducting on dimension. Coincident
hyperplanes and flats contained in a hyperplane retain their equality
constraints.

Apply this to the orthogonal projection of \(x\) onto the flat. Every
digit that still disagrees after rounding costs at least \(1/4\) in
squared projection error. Correct up to \(s\) digits of each listed
word, and verify energy, score and the physical congruence. This proves
(4) without any assumption on the size of the leading eigenvalues.
For \(R\delta<1/4\) no digit corrections are needed. All choices can
be input-determined: when \(R>0\), try
\(\delta=j/(4R)\) for \(j=0,\ldots,n\) and use the least certified
cost among these tests and direct enumeration. A computational upper
bound on the best exponent follows from the computed inertia. This is
an alternative sufficient condition; an all-input bound on this exponent
is also open.

## Choosing a few physical digits

For the same conditioned ellipsoid let \(S\) be a subset of physical
coordinates. Predict the other coordinates linearly from \(x_S\) and
the known center, using (2) with the rows that select \(S\). If all
remaining diagonal entries of the conditional shape, times the original
budget \(R\), are strictly below \(1/4\), each feasible assignment to
\(x_S\) determines the rest by rounding. Enumerating assignments in
their coefficient energy ball and testing the reconstructed word costs
at most \((2\lfloor\sqrt e\rfloor+1)^{|S|}{\rm poly}(\text{bit size},n)\).
Choosing the largest remaining conditional variance gives a computable
value of \(|S|\) before visiting any assignment.

There is also a constructive bound \(|S|\le\min(n,2d)\) when
\(R\delta\le1/8\). For \(d=0\) round the center. For \(2d\ge n\)
take all coordinates. Otherwise choose a rational matrix \(U\) whose
columns form a basis of the flat \(L\) above. Start with any \(k=2d\)
rows containing a basis. For their index set \(S\), write
\(G=U_S^tU_S\), and regard each row \(u_i\) as a column in the formulas
below. Swap a selected row with an omitted row whenever the ratio
of the new determinant of \(G\) to the old exceeds \(1+1/(4d)\).
All candidates are computable. The determinants have polynomial bit
length by clearing denominators and bounding the minors. Each accepted
swap increases the log determinant by at least \(\log(1+1/(4d))\), so
the number of accepted swaps is polynomial in the input size and \(d\).

At termination put \(\ell_i=u_i^tG^{-1}u_i\). The determinant change
divided by the old determinant on exchanging selected \(j\) for omitted
\(i\) is
\[
 \ell_i-\ell_j-\ell_i\ell_j+(u_i^tG^{-1}u_j)^2.
\]
Summing over \(j\in S\) gives \((k-d+1)\ell_i-d\le k/(4d)=1/2\).
Here \(\sum_j\ell_j=d\) and \(\sum_j(u_i^tG^{-1}u_j)^2=\ell_i\).
Thus each omitted row has \(\ell_i<1\). Its least-squares predictor
from the selected coordinates has an error functional orthogonal
to \(L\), with squared coefficient norm \(1+\ell_i\). Its worst-case
squared error on the ellipsoid is at most \(R\delta(1+\ell_i)<1/4\).
The optimal conditional predictor from (2) does at least as well.
This supplies an input-only way to select the digits even when the
orientation of the useful flat is unknown. The largest-variance
choice need not choose this same set.

## Exact replay

Run the [selector](../code/experiments/gaussian_target_ellipsoid.py) with Python
and python-flint. Optional positional arguments give the degree, split
prime and root, in that order. On \(n=8,p=337,\omega=191\) it starts at energy one,
uses multipliers \(1,\ldots,7\), degree-two cofactors, even positions
first, and label cap eight. The first success is at energy six and
score \(-21\), where the scalar upper bound is between 2.788 and 2.789.
After five digits, two ordinary continuations remain. The ellipse and
lattice intersection contain just the label \((-2203381,-728910)\).
Its terminal price returns \((-1,0,0,-1,0,0,0,-2)\).

The search tested 136 scores, computed 1,526 affine images, and priced
17 distinct Gaussian labels. A separate enumeration checked all 3,728
words of smaller positive energy and found none satisfying the original
congruence. Exact checks cover singular images and nontrivial indices.
These counts are for the projected-ellipse algorithm.

With the same input and score schedule, the optional `--method pivots`
uses six physical coordinates on the winning slice. Of 1,341 bounded
assignments, nine lie inside the projected ellipsoid. Exactly one
rounds to a word with the required energy and score, and it passes the
original prime congruence. Across all scores before this success, the
method tested 29,183 pivot tuples and made one final terminal price
check. It selects the largest remaining conditional variance. The
arrangement bound (4) and the determinant-swap bound are separate
algorithms.
