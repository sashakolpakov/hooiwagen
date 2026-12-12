# Exact search in a weighted strip of a dyadic graph

Let $R_n=\mathbb Z[X]/(X^n+1)$, with $n$ a power of two, and let $q$
be squared coefficient length on $R_n^r$. Suppose $M,Q$ are positive
powers of two with $4\mid M\mid Q$, and
\[
H=I+MP,\qquad P\in\operatorname{Mat}_r(R_n),\qquad
\Gamma_H(Q)=\{(x,e):e\equiv Hx\pmod Q\}.
\]
Put $a=M/2$, $h=Q/M$, and $d=rn$. There is a deterministic exact SVP
algorithm with bit cost
\[
\operatorname{poly}(S)\sum_{j=0}^{\min(d,\kappa)}
 \binom dj(2\lfloor\sqrt\kappa\rfloor)^j,\qquad
\kappa\le\left\lfloor(2Q/M^2)^2\right\rfloor,                 \tag{1}
\]
under either hypothesis below.

* $r=1$, with arbitrary $P$;
* arbitrary $r$ with $\det P$ a unit modulo $\pi=1-X$.

Here $S$ is input bit length. The polynomial includes the lattice and
affine arithmetic described below. In particular, fixed $Q/M^2$ gives
polynomial time, and $Q/M^2=\operatorname{polylog}(S)$ gives
quasipolynomial total time. The algorithm does not enumerate residues
modulo $Q$ or repeat a whole-scale recursion. It is a theorem about the
displayed graph class, not a uniform algorithm for all dyadic graphs.

## The exact directional change

Every graph point has integral coordinates
\[
w=(e-x)/M,\qquad u=x+aw,\qquad x=u-aw,\quad e=u+aw.
\]
Direct substitution gives the exact bijection
\[
(x,e)\in\Gamma_H(Q)
\quad\Longleftrightarrow\quad
(I+aP)w\equiv Pu\pmod h,                                   \tag{2}
\]
and
\[
q(x)+q(e)=2\bigl(q(u)+a^2q(w)\bigr).                        \tag{3}
\]
Conversely, any integral pair satisfying (2) reconstructs a graph point.
The change is scalar-linear and preserves nonzero points. Its image
need not be a direct product: (2) is retained exactly.

Let $K=(hR_n^r:P)=\{u:Pu\in hR_n^r\}$. For $w=0$ the minimum nonzero
energy in (3) is $2g$, where $g=\mu(K)$. Always $g\le h^2$, since
$he_0\in K$. Retain an actual shortest vector of $K$. A strict
improvement must satisfy
\[
q(u)+a^2q(w)\le g-1,\qquad
0<q(w)\le\kappa:=\left\lfloor(g-1)/a^2\right\rfloor.         \tag{4}
\]
Thus (1) can use this sharper, computable $\kappa$. Enumerate precisely
the integer coefficient vectors $w$ in that ball. Each has at most
$\kappa$ nonzero coefficients, and each coefficient has magnitude at
most $\lfloor\sqrt\kappa\rfloor$. Prefix ball enumeration takes
polynomial work per emitted vector. Integer bit lengths remain
polynomial in $S$, including when $\kappa$ is numerically large.

For each nonzero $w$, solve (2) by integer linear algebra. An empty
solution set is skipped. Otherwise it is exactly $u_w+K$; find its
closest point to zero, reconstruct $(x,e)$, and compare its actual
energy with the retained witness. No zero-exclusion is needed in these
affine CVPs because $w\ne0$. Every improving point is visited by (4);
the retained witness covers equality.

## The affine oracle is explicit

If $\det P$ is a $\pi$-unit, then $P$ is invertible over $R_n/hR_n$,
and $K=hR_n^r$. An inverse and each residue representative are computed
with polynomial-bit integer arithmetic. Center the coefficients of
$P^{-1}(I+aP)w$ modulo $h$ independently. This is an exact closest
point, and $g=h^2$.

For $r=1$, write $h=2^k$. Since $(2)=(\pi)^n$,
\[
K=\pi^jR_n,\qquad
j=\max\{nk-v_\pi(P),0\},                                   \tag{5}
\]
where the valuation is truncated at $nk$. This pure dyadic ideal and
an affine representative are computable by HNF or capped divisibility
tests. Feasibility is equivalent to
$w\in PR_n+hR_n$: the extra term $aPw$ in (2) is already in the image.

Here is an exact polynomial-bit CVP algorithm for every translate of
(5). Write $j=bn+s$, $0\le s<n$, so $K=2^b\pi^sR_n$. Translate and
scale the target to a rational coefficient vector $t$. Membership in
$\pi^sR_n$ is precisely the condition that its coefficient parity word
lies in
\[
C_s^{(n)}=((1+X)^s)\subseteq\mathbb F_2[X]/((1+X)^n).
\]
For each coordinate and each parity, find the nearest integer of that
parity to $t_i$ by exact rounding. These give two rational local costs
and their witnesses.

For length $2\ell$, write a binary word as $(A,B)$. If $s<\ell$, its
constraint is $A+B\in C_s^{(\ell)}$; minimize each paired local cost
over the two bits with prescribed XOR. If $s\ge\ell$, the constraint
is $A=B\in C_{s-\ell}^{(\ell)}$; add the two costs for the same bit.
Recurse to length one and backtrack. There are fewer than $n$ paired
merges, with constant-size local tables and polynomial-bit arithmetic.
This handles arbitrary rational targets.
[Repeated-root recursion](RAMIFIED_BLOCK_TRANSFER.md)

The needed $g$ is also computable in polynomial time. After the factor
$2^b$ is removed, $2e_0\in\pi^sR_n$ gives squared-length cap $4$.
Enumerate that integer coefficient ball, containing $O(n^4)$ vectors,
test the binary divisibility condition, and retain its nonzero minimum.
Scale its energy and witness back by $4^b$ and $2^b$.

For nonunit matrix $P$ at higher ring rank, the kernel can couple its
coordinates. Formulae (2)--(4) still hold, but no polynomial affine CVP
oracle for that general kernel is established here.

## A specified primitive coset

Use the actual free graph coordinates $(x,z)$, where
$z=(e-Hx)/Q$. For nonzero
$\delta=(\delta_1,\delta_2)\in(\mathbb F_2^r)^2$, the specified coset
is given by $x\equiv\delta_1$, $z\equiv\delta_2\pmod\pi$.
Choose integral lifts of these two flags. Since
\[
z=((I+aP)w-Pu)/h,
\]
its exact conditions in the strip are
\[
u\equiv\delta_1+aw\pmod\pi,\qquad
Pu\equiv(I+aP)w-h\delta_2\pmod{h\pi}.                       \tag{6}
\]
These preserve both free-coordinate residue flags.

For scalar $P$, a nonempty solution set in $u$ has homogeneous kernel
\[
K_\delta=(h\pi R_n:P)\cap\pi R_n
 =\pi^{\max\{1,n\log_2h+1-v_\pi(P)\}}R_n.
\]
Truncate the valuation at $n\log_2h+1$. HNF tests feasibility and
produces a representative; the same pure-ideal decoder solves its CVP.
If $\det P$ is a $\pi$-unit, invert $P$ modulo $h\pi$: the second
congruence of (6) gives a coset of $h\pi R_n^r$. Check its representative
against the first congruence, which is constant on this coset. If it
passes, decode each row in that pure dyadic ideal. This includes $h=1$,
when both consistency tests are modulo $\pi$.

Assume the primitive promise $\mu(\pi\Gamma_H(Q))>B$, with $n\ge2$.
The retained hole witness has energy $2g$. Multiplying it by
$1-X^{n/2}$ gives a nonzero kernel vector of energy $4g$, since this
scalar lies in $\pi R_n$ and doubles squared coefficient length. Hence
\[
B<4g,\qquad
q(w)\le\kappa_\delta:=
\left\lfloor\frac{B}{2a^2}\right\rfloor
 <\frac{2g}{a^2}.                                        \tag{7}
\]
If $B\ge4g$, this explicit kernel vector instead certifies a violated
promise; such an input need not start an unbounded enumeration.

Enumerate the ball in (7), **including $w=0$**, solve (6), and retain
the least actual energy. Because $\delta\ne0$, no feasible pair is
zero, even when $w=0$. This computes a minimum in the specified coset
if its energy is at most $B$, and otherwise certifies infeasibility at
that threshold. The non-strict cutoff includes every boundary tie.
Bound (1) applies with $\kappa_\delta$ in place of $\kappa$. In
particular $Q=M^2$ gives $\kappa_\delta\le7$: the promised primitive
problem also has polynomial total bit cost on this graph class.

## Dense graphs at square-root scale

Take $Q=M^2$ and $4\mid M$. Then $h=M$ and (4) gives $\kappa\le3$.
Consequently every scalar $P$, or every matrix $P$ satisfying the unit
condition above, is handled directly in polynomial-bit time, even with
arbitrarily many modulus bits and dense coefficients. The corresponding
unweighted block-support bound can have parameter $h^2$; the directional
weight $a^2$ is what makes this search small.
[Unweighted support search](BLOCK_SUPPORT_SEARCH.md)

A dense family has an explicit global minimum. Let $n\ge2$,
$a=M/2$, $a^2>n-1$, and set
\[
S_n=X+\cdots+X^{n-1},\qquad
P=(S_n-a)^{-1}\pmod h,\qquad H=1+MP.
\]
The inverse exists. Modulo two, $S_n=1+(X+1)^{n-1}$ and $S_n^2=1$.
Thus $P\bmod2=S_n$, so at least $n-1$ coefficients of $P$ are odd:
the tail is dense. Its coefficients and inverse are computed in
polynomial bit time.

Condition (2) becomes $u\equiv S_nw\pmod h$. When $q(w)=1$, the
centered representative is a signed rotation of $S_n$, of energy
$n-1$. When $q(w)\ge2$, (3) is at least $4a^2$, and $w=0$ costs at
least $2h^2=8a^2$. Therefore
\[
\mu(\Gamma_H(Q))=2(a^2+n-1),
\]
attained by
\[
w=1,\quad u=S_n,\quad x=S_n-a,\quad e=S_n+a.
\]
Both original vectors have dense coefficient support; their exact
recovery uses the sparse directional residual.

## Lean scope

[WeightedGraphStrip.lean](../formalization/WeightedGraphStrip.lean) proves the
scalar and dense-row graph remainder identities, finite-sum energy
identities, the algebraic strip-image criterion, and the integer
strict-incumbent bound. The pure-ideal oracle, enumeration complexity,
primitive-coset extension and dense-family minimum are mathematical
proofs in this note. An independent finite replay compares the affine decoder and strip enumeration against a search in the original coordinates. [Exact replay](../code/experiments/weighted_graph_strip.py)

## The same difference on the compiled prime ideal

Take the native index-$p$ ideal $I_\omega$ for $2^{n/4}\le p<2^{1+n/4}$, $B=n/4+1$. In the free graph construction write $H=A+a_0$, $E=A-QU$, with $C\ge\|E\|_{\rm op}$, $a_0\ge16C(B+2)$. The separation condition is
\[
 Q>p^{1/n}(1+a_0+C)\sqrt{(1+a_0^2)(B+1/2)} .
\]
The native check has coefficients $U_j\equiv c\omega^{-j}/p\pmod1$ for a nonzero multiplier $c\bmod p$. [Graph construction and exact thresholds](DYADIC_GRAPH_LIFT.md)

Suppose $M\mid Q$ and $H\equiv1\bmod M$, as required by (2). Set $m=n/2$. All odd coefficients of $A$ are divisible by $M$. Consequently the vector of odd coefficients of $E/M$ lies in the coefficient dual of the degree-$m$ evaluation ideal at $\omega^{-2}$. Indeed its fractional part is a nonzero mod-$p$ multiple of $(1,\omega^{-2},\ldots,\omega^{-2(m-1)})/p$, since $p$ is odd and $Q/M$ is dyadic. This dual is a fractional ideal of covolume $1/p$. Each of its nonzero elements has absolute field norm at least $1/p$, hence coefficient length at least $p^{-1/m}$ by AM–GM. Applying $E$ to the constant basis vector gives
\[
 C\ge M p^{-2/n},\qquad
 Q/M^2>256 p^{-3/n}(B+2)^2\sqrt B .
\]
This applies even if the compiler deliberately rounds on an $M$-spaced grid.

The bound also holds at the level of the witness. Every compiled minimum is $(f,(a_0+E)f)$ for an original minimum $f$. Thus
\[
 \|(e-f)/M\| \ge (a_0-1-C)\|f\|/M
 \ge 8(B+2)p^{-2/n}\sqrt{\mu(I_\omega)}.
\]
For the primes with $\mu(I_\omega)>n/64$, the actual squared length of the difference is $\Omega(n^3)$. Its normalized version $M w/(a_0-1)$ differs from $f$ by at most $C\sqrt B/(a_0-1)\le1/(16\sqrt B)$, within the autocorrelation rounding margin. For typical native primes the difference therefore has $\Omega(n/\log n)$ nonzero coefficients as well. [Prime-ideal minima](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum) · [Autocorrelation rounding and packing](ORBIT_PROFILE_RIGIDITY.md#the-actual-graph-lift-preserves-the-profile-to-rounding-precision)

The cancelling choice $w'=e-a_0x$ admits an efficient conditional reconstruction. In the published graph $A\equiv1\bmod2$, so $x\equiv A^{-1}w'\bmod Q$. For fixed $w'$, completing the square gives
\[
 q(x)+q(e)=(1+a_0^2)\left\|x+\frac{a_0w'}{1+a_0^2}\right\|^2+
                 \frac{q(w')}{1+a_0^2}.
\]
Coordinate rounding in the specified residue class minimizes this energy. For $w'=0$ the nonzero vector condition is handled separately. On the intended line $w'=Ef$, so choosing a useful $w'$ still requires information about the original ideal. The ideal-class count gives a worst-case limit on choosing such values by searching a small coefficient ball. [Integral scalar maps on ideals](SCALAR_RESIDUAL_CLASSES.md)
