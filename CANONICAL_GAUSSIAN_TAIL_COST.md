# Exact short continuations of a canonical Gaussian carry

Let $n=2L$ be dyadic. Group the coefficient word into Gaussian packets $f_j=f_j^{(0)}+i f_j^{(1)}$, with the two entries at sites $j,j+L$. At the native place let $i$ reduce to $\omega^L$. The input acquires the actual Gaussian prime generator $H$ by two-dimensional reduction. It has norm $p$. A signed Galois reordering is allowed. In the resulting order write $a/b=\omega\bmod H$, where $a>b>0$ and $\gcd(a,b)=1$.

For each odd root, Gauss-reduce the rank-two lattice of $(a,b)$ with $a=b\omega\bmod p$. Choose a reduced basis $x,y$ with $\|x\|\le\|y\|$ and $|\langle x,y\rangle|\le\|x\|^2/2$. The smallest maximum-coordinate norm is attained on one of the nine combinations with coefficients $-1,0,1$. Indeed a best candidate has length at most $\sqrt2\|x\|$. The projection of $y$ off $x$ has length at least $\sqrt3\|x\|/2$, so its coefficient has absolute value at most one. The bound on the projection onto $x$ then also makes the first coefficient at most one. A vector with a zero mod-$p$ denominator cannot be shortest, since it then has length at least $p$. Divide any common content and account for the signed and inverse root rotations when enforcing $a>b>0$. This selects the useful rational relation without a numerical numerator scan.

## Exact projection and a norm cut

Project the paired chart to the residue of its carry in $S=\mathbb Z[i]/(H)$. Start at zero, use $r'=a^{-1}(br+f_j)$ in $S$, and require end residue zero. Multiplying the last reading by $a^L$ gives the actual native evaluation up to a nonzero scalar. Every physical word has one residue path. There is no need to enumerate the integer carry representatives, the two payload boxes, the redundancy $p$, or the canonical integer terminal endpoints. This projection is a sparse native residue transfer and its state count can still be large.

At a reached residue $r$, let $m$ packets remain with cost allowance $D$. Their raw Gaussian sum and radius satisfy
\[
 S_f=\sum_{j=0}^{m-1} a^j b^{m-1-j} f_j,\qquad
 S_f\equiv-b^m r\pmod H,\qquad
 |S_f|^2\le R=D\frac{a^{2m}-b^{2m}}{a^2-b^2}.
\]
The nearest representative in the Gaussian coset is obtained by dividing by $H$ and rounding both ordinary real coordinates. If its squared length exceeds $R$, reject this state. Otherwise the total list of raw representatives in the disk has size $O(1+R/p)$ by enumerating its divided coordinate box. The cutoff compares $R$ to $p$ using exact input integers. No residue range of size $p$ is enumerated by this operation.

## What to do with a named raw sum

Take a concrete allowable $S_f$. Obtain one unconstrained integral representative $t_0,\ldots,t_{m-1}$ by reducing the remaining sum modulo $a$, dividing by the unit $b^{m-1-j}$ there, subtracting the selected Gaussian digit and dividing by $a$ successively. The last remaining sum is $t_{m-1}$. Every exact lift is
\[
 f_j=t_j+a h_j-b h_{j-1},\quad h_{-1}=h_{m-1}=0
\]
for a unique integral open carry. To see coverage, reduce the homogenized zero evaluation of $f-t$ modulo $a$. The first coefficient is divisible by $a$ since $b$ is a unit modulo $a$. Subtract its multiple of $a-bX$, divide the remaining polynomial by $X$, and repeat. No congruence approximation enters the lift.

Set $\gamma_{-1}=0$ and $\gamma_j=(b\gamma_{j-1}-t_j)/a$. Cauchy–Schwarz applied to the contractive recurrence proves
\[
 |h_j-\gamma_j|^2\le D/(a^2-b^2).
\]
Thus a translate of a small disk contains each carry, independent of the bit size of the written raw target. Retain only its integer points and transfer the exact emitted energy and physical marks. With the same paths, min-plus, multiplicity and marked moments on minimizing edges avoid numerical dependence on $D$ if the desired output is the first shell. A Boolean tracks the nonzero requirement. All matrix-state arithmetic has polynomial bit length when $n,\log(D+a+b+p)$ do.

At the root the raw target bound is $O(1+B(a^n-b^n)/(p(a^2-b^2)))$. In particular a sufficient quasipolynomial bound for this entire root readout is $B/(a^2-b^2)$ and $B(a^n+b^n)/(p(a^2-b^2))$ both quasipolynomial. For the hybrid when the root has more targets, run the residue transfer until the actual parent radius has an affordable number of lifts. The raw lift and integer-cost transfer then replace that whole remaining suffix. This is exact for counts, prescribed energies with a priced counter, and any fixed digit marks attached to the emitted transitions. The hybrid still depends on the number of earlier reached residue states.

## Exact minimum of a named raw target at arbitrary numerical height

For minimization of one named raw lift, remove the radius-budget condition completely. The real and imaginary Gaussian coordinates separate. In one coordinate write $z$ for the $m-1$ open carry variables and $z_*$ for their continuous minimizer, computed by an exact tridiagonal solve. The energy has quadratic matrix $M=(a-b)^2 I+abL_0$, where $L_0$ is the path Laplacian with end values fixed at zero.

Every integer minimizer satisfies $\lVert z-z_*\rVert_\infty\le(m-1)/2$. Otherwise suppose the largest positive coordinate of $v=z-z_*$ exceeds $(m-1)/2$. The consecutive gaps from zero to its positive levels include a gap greater than $1/2$. Let $S$ be the superlevel set above that gap. Then $v_i>1/2$ on $S$, and every edge leaving $S$ has $v_i-v_j>1/2$, including edges to fixed boundary zeros. Therefore
\[
 2v^T M\mathbf{1}_S>\mathbf{1}_S^T M\mathbf{1}_S.
\]
Replacing $z$ by $z-\mathbf{1}_S$ would improve the integer minimum. Use the same argument on $-v$ for the opposite bound. Thus $O(m)$ choices at each scalar site suffice for the min-plus transfer and its exact multiplicities and marked moments. It has polynomial bit cost, with no numerical bound on the coefficients, raw target or minimum. For raw target zero, when zero must be forbidden, the nonzero open kernel minimum is $a^2+b^2$. The identity $\lVert(a-bX)h\rVert^2=(a-b)^2\lVert h\rVert^2+ab\lVert(1-X)h\rVert^2$ and the two nonzero end jumps give it. Signed unit monomials in the open carry attain it. Consequently an affordable root raw target count alone suffices for first-shell price, while enumerating all prescribed energies still needs a cost or width budget.

An independent optimality audit checks that no $\pm\mathbf{1}_S$ improves the reported carry. Any integral perturbation is a sum of its positive nested level sets and negative nested level sets, with the two signs disjoint. Two nested same-sign indicators have nonnegative $M$ pairing, and two opposing-sign disjoint signed indicators also have nonnegative pairing, by the signs of the Laplacian off-diagonals. Thus the total energy change is at least the sum of the tested unit-set changes. A separate scratch control with $a=2^{160}+1,b=2^{160}$, 11 packets, and a 1,763-bit raw target uses 1,840 min-plus transitions and obtains one minimum of bit length 323. The preceding energy-radius bound has 162 bits even when evaluated at this minimum. Both independent level-set audits pass. Replay with `python3 experiments/open_gaussian_minimum_bit_height.py`.

## Reproducible traces

The separate scratch replay stores no initial words. It selects the rational row from the actual input root orbit, derives a cap from the original reduced basis, and computes every grade and the two signed statistics $\sum f_0^2$ and $\sum f_0^2 f_2 f_{L+3}$. It compares the plain sparse residue transfer, the nearest-lift rejection, and the hybrid which switches at $R\le2p$. It then independently enumerates the capped original lattice in exact Gram–Schmidt coordinates and confirms all counts and marks after undoing the stride.

| $p$ | Minimum grade and count | Pivot / signed cross mark | Plain residue steps | Hybrid residue steps | Open carry states | Raw lifts |
|---:|---:|---:|---:|---:|---:|---:|
| 641 | 4, 96 | 24 / 4 | 22,231 | 4,825 | 1,758 | 1,170 |
| 1777 | 9, 16 | 18 / 2 | 32,456 | 430 | 222 | 165 |
| 3041 | 5, 64 | 20 / -2 | 111,490 | 4,337 | 6,667 | 2,905 |
| 4801 | 6, 96 | 36 / -2 | 273,639 | 31,509 | 15,178 | 10,986 |

The hybrid visits 2,839, 431, 3,830 and 19,507 original residue states respectively, and expands only 765, 22, 589 and 4,273. These are operation counts on the reported fixtures. The independent enumeration is an audit, not a data source. Replay with `python3 experiments/canonical_gaussian_tail_cost.py`.

## An obstruction for full-field narrow linear tapes

Consider any order of the physical Gaussian packets and any local linear relations over the native residue field, with an $r$-dimensional state on each boundary. The equations at a step have coefficient representatives in $\mathbb Z[i]$ of absolute value at most $H_0$. The order, coefficients, the initial and terminal acceptance rule may all depend on the input prime and root. The local relation can be singular or multivalued. Suppose the tape recognizes exactly the native linear hyperplane on the entire field input. This last condition is essential.

Assume $2r+1<L$. Choose any consecutive block of $m=2r+1$ sites. Every assignment to that block extends to a native word over the field by adjusting one unobserved coordinate. Thus the local homogeneous relation on this block projects onto the whole block input space. Pin both boundary states of this block to zero. The projection still has dimension at least $m-2r>0$, by taking a linear section onto the input coordinates and then restricting its two boundary coordinates to zero.

Each such local zero-boundary perturbation extends the accepting all-zero input path by adding it on that block and zero elsewhere. This keeps its terminal states fixed even when the endpoint predicate is nonlinear. Its projected nonzero packet vector therefore vanishes under the original native row. To bound the height of one witness, use pivot minors of the local equation matrix modulo $p$. There are only $O(r^2)$ local variables. At each free coordinate, its coefficient can be set to the pivot determinant and the pivot coefficients to the corresponding Cramer numerators, all written as exact Gaussian integers. These vectors span the modular kernel. Choose one with nonzero projection to the packet variables. Its coordinate bound is $(rH_0)^{O(r^2)}$ by Hadamard, and the resulting supported field word is nonzero over the rational cyclotomic field. The latter follows because $1,X,\ldots,X^{L-1}$ is linearly independent over $\mathbb Q(i)$ and the physical packet indices are distinct. Its nonzero absolute norm is divisible by $p$.

For polylogarithmic $r$ and quasipolynomial $H_0$, these certificates lie in a quasipolynomial-size prime-independent set, even with arbitrary chosen packet order. Each norm excludes only quasipolynomially many primes in $[2^{n/4},2^{1+n/4})$. Thus only quasipolynomially many hard primes admit any exact full-field tape of this kind, even with position-dependent parameters or singular transitions. The argument does not apply to an exact physical grade-only tape or to a nonlinear local relation. A sensible next question is what extra coupling an affordable grade-only transfer can exploit, since broad linear local recognition must fail there.
