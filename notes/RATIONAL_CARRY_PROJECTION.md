# Pricing native windows from rational child expressions

A conductor join can have all \(p\) residues occupied on each side and still have cost polynomial in \(\log p\). A sufficient condition is that each child polynomial has a low-degree rational expression in some \(Y=X^a\) over \(k(X^p)\). The children can use different \(a\)'s. Given a list of exponents to try, the transfer circuits supply the coefficients.

### Reading one child

Let \(k\) be a finite extension of \(\mathbb F_p\), \(z=X^p\), and \(1\le a<p\). The first \(p\) powers of \(Y\) are a basis over \(k(z)\). Test for \(D(Y)F=N(Y)\) of degrees at most \(d<p\) using the columns \(Y^jF,Y^j\) for \(0\le j\le d\) and the derivative rank test for \(X\partial_X\). A nonzero relation has \(D\ne0\). Charge all tried exponents, degree budgets and sample confidence. For \(p\le2d+2\) a direct residue table is already polynomial in \(d\) at the numerical grades in question. [Differential rank test](JOINT_EULER_WINDOWS.md)

At a regular \(x_0\ne0\) set \(y_0=x_0^a\) and specialize \(z=x_0^p\). Avoid poles, rank drops and \(D(y_0)=0\). The canonical representative is the degree-below-\(p\) polynomial \(Q\) equal to \(N/D\) modulo \(Y^p-y_0^p\). For nonconstant \(D\) compute

\[
 U=-N(Y^p-y_0^p)^{-1}\bmod D,\qquad DQ=N+U(Y^p-y_0^p).
\]

Binary powering modulo \(D\) and Euclid take polynomial time in \(d,\log p\). If \(D=Y^vD_0\) with \(D_0(0)\ne0\), the coefficient of \(Y^c\) in \(Q\) is the sum of the Taylor coefficients of orders \(c+v\) in \((N-y_0^p U)/D_0\) and \(c+v-p\) in \(U/D_0\), with negative orders zero. Linear recurrence powering reads both without expanding \(Q\). A constant denominator gives \(Q=N/D\) immediately. Multiplication by \(y_0^c\) gives the contribution of all raw exponents congruent to \(ac\bmod p\). Interpolate at regular samples using the raw carry bounds. [Carry-isolated preparation](CARRY_ISOLATED_PREPARATION.md)

### Pricing a logarithmic derivative

A separate test for a dense scalar polynomial uses logarithmic derivatives. With \(E=X\partial_X\) and any nonzero input rational function \(g\), one has \(P_0(Eg/g)=(Eg/g)^p\). For a proof, factor \(g\) formally over an algebraic closure into powers of linear factors. Each term of its logarithmic derivative is an integer multiplicity times \(X/(X-\theta)\). For \(\theta\ne0\), multiply numerator and denominator by \((X-\theta)^{p-1}\). The only exponent divisible by \(p\) in the numerator is \(p\), giving \(X^p/(X^p-\theta^p)\). The factor at zero contributes a constant in \(\mathbb F_p\). Additivity proves the identity. The computation uses the given rational circuit and its first derivative. A Wronskian fit of \(F\) by a collection of such columns and exact derivatives over \(k(z)\) therefore evaluates \(P_0F\) at regular points by projecting each column separately. This permits input-dependent rational functions of large written degree. A small fit has to be found and checked.

### Joining different child coordinates

At the same sample \(x_0\), use polynomial division and partial fractions on each child's numerical \(N/D\). Polynomial monomials give singleton indices. A pole \(Y^{-t}\) at zero gives a singleton too, since \(Y^{-t}=Y^{p-t}/y_0^p\). For a nonzero pole \(\theta\) of order \(t\le d<p\), use \((Y-\theta)^{-t}=(Y-\theta)^{p-t}/(y_0^p-\theta^p)\) in the specialized ring. At index \(0\le r<p\) its contribution is

\[
 \frac{(-\theta)^{p-t}}{y_0^p-\theta^p}(y_0/\theta)^r {r+t-1\choose t-1}.
\]

The binomial formula includes the zero tail for \(r>p-t\), since \({p-t\choose r}=(-1)^r{r+t-1\choose t-1}\) mod \(p\). Multiply by the partial-fraction coefficient. Compute each principal part in its own pole field, using Frobenius for conjugates. Each left/right pole pair needs an extension of relative degree at most \(d_Ld_R\).

For fixed grades, native check \(c\bmod p\), child exponents \(a_L,a_R\), and a nonwrapping window \([l,h]\subseteq[0,p-1]\), impose

\[
 0\le i,j<p,\quad a_Li+a_Rj=c+pu,\quad l\le t_0a_Li+b-pv\le h .
\]

The integer wraps \(u,v\) are unique on accepted pairs. Singleton terms pin their index. Products of child evaluations preserve both original raw carries. Both representations must refer to the actual child polynomials over the common field \(k(X^p)\). For the isolated root readout omit the window and its wrap.

Compute the signed unimodular-cone generating function in the intrinsic affine lattice of this bounded polytope, of dimension at most four. The geometric weights \(\alpha^i\beta^j\) are direct substitutions. For the binomial weights scale those characters by \(1+s_L,1+s_R\), multiply by \((1+s_L)^{t_L-1}(1+s_R)^{t_R-1}\), and extract degrees \(t_L-1,t_R-1\) in the marks. At removable poles perturb every intrinsic lattice character by \(1+c_i\epsilon\). Each cone denominator vanishing at the characters acquires a simple zero for generic \(c_i\), since its integer ray is primitive and has a nonzero entry mod \(p\). Verify this on all rays over a sufficiently large extension. Expand in the marks over \(k((\epsilon))\) and take the constant term in \(\epsilon\) after summation. Through total mark order \(2d\) the pole order grows by at most \(2d\), so polynomial precision suffices. The original finite sum is regular. [Fixed-dimensional generating functions](https://arxiv.org/abs/math/0211146) · [Finite-characteristic specialization](TOWER_WINDOW_AFFINE_HULL.md)

The price per regular sample is polynomial in the child degrees and written data at fixed dimension. Interpolation gives the original joint count or its raw carries. The hypothesis concerns the child transfers at the requested grades and physical marks. No uniform bound on the required child degrees or on the cost of selecting their coordinates is known.

### Reading every individual binary bit from the unmarked expression

For the independent binary leaves of the full validator there is a saving at the root. At a regular sample, denote the evaluated contributions of its unmarked polynomial by \(A_r\), indexed by the original residue \(r\). Marking a bit whose two choices supply the factor \(1+X^h\) multiplies the polynomial by \(X^h/(1+X^h)\). Work in the cyclic algebra by evaluating the remaining exponents at \(x_0\) and retaining their classes. Write \(V=-x_0^h\). For \(h\ne0\bmod p\), \(\nu=-h^{-1}\bmod p\), the marked zero contribution is

\[
 A_0-\frac{\sum_{r=0}^{p-1} A_r V^{(\nu r\bmod p)}}{1-V^p}.
\]

Indeed the inverse of \(1+x_0^h U^h\) in \(U^p=1\) is the geometric sum with powers \(0,\ldots,p-1\) divided by \(1-V^p\). For \(h=0\bmod p\) use the scalar \(x_0^h/(1+x_0^h)\). Avoid zeros of the denominator. For a child gauge \(a\) indexing the unmarked sequence, replace \(\nu\) by \(-a h^{-1}\bmod p\). The pole terms above give a constant linear recurrence in that index, and the singleton terms are handled directly.

For a recurrence term \(A_r=bM^r c\), evaluate the weighted sum by walking from \((0,0)\) to \((p,\nu)\). Before the \(r\)th horizontal step the height is \(\lfloor \nu r/p\rfloor\). The horizontal operation adds the current observation to a running total and advances the state by \(V^\nu M\). Each vertical operation scales the state by \(V^{-p}\). Their augmented matrices can be multiplied in Euclidean time. In the path with \(m\) horizontals and \(a\) verticals, if \(a=qm+s\), replace each horizontal of the \((m,s)\) path by a horizontal followed by \(q\) verticals. If \(m=qa+s\), replace each vertical of the \((s,a)\) path by \(q\) horizontals followed by a vertical. The identities follow by taking successive differences of \(\lfloor ra/m\rfloor\) and, for the vertical crossings, \(\lceil jm/a\rceil\). A path along one axis is an ordinary matrix power. This prices all single-bit marks from the same unmarked recurrence with work polynomial in its order, number of bits and \(\log p\). No success hypothesis on separate marked rational fits is needed. Random tags on the independent bits still alter the unmarked polynomial whose recurrence is tested.

### Replays

The rational reconstruction replay uses two integer registers with their low bits fixed and a translated binary register. At \(p=2^{61}-1\) it found numerator and denominator degrees five and four from 42 jet calls on more than \(10^{36}\) allowed records. Independent triangle counts checked eight targets, and enumeration checked all residues at \(p=31\). On the native grade-five shell at \(n=4,p=17,\omega=2\), with the first digit negative, the same solver counted two native words and matched all 17 residue counts at degree eight. The distinct-coordinate cone contraction is a proved algorithm without an accompanying timing. [Rational projection replay](../code/experiments/carry_rational_projection.py)

In a separate \(p=2^{61}-1\) test, the binary register with weights \(1,2,\ldots,2^{60}\) has \(2^{61}\) physical assignments. All 61 single-bit projections from its rank-two unmarked recurrence equalled seven at \(x_0=7\), as expected since only the all-ones assignment has a set bit and score divisible by \(p\). The run used 7,681 augmented matrix products in total. The small controls compared 302 cyclic systems and 187 marked binary inputs with independent calculations. This checks the cost of adding marks to an acquired recurrence. [Single-bit transfer replay](../code/experiments/marked_carry_recurrence.py)
