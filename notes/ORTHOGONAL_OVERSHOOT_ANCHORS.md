# Orthogonal displacement gives a smaller named fiber

Let \(L=\ker\sigma\subseteq\mathbf Z^n\) with the ordinary squared coefficient norm \(q\). Fix \(h\ge0\) and an ordered coordinate split at \(i\). The first half \(x\) is supported on coordinates through \(i\), while the opposite half \(v\) is supported on coordinates starting at \(i\). Fix both pivot digits \(x_i=a\) and \(v_i=b\). The search requires \(q(x),q(v)\le h\) and \(\sigma(x)=\sigma(v)\). Fix an integral anchor \(u\) on the first block with \(u_i=a\), and an integer squared radius \(T\).

## A complete neighborhood with a linear overshoot

Price one complete named fiber
\[
       Y(u)=\{y\in\mathbf Z^n:q(y)\le h+T,\quad \sigma(y)=\sigma(u)\}.
\]
For any admissible pair with \(q(x-u)\le T\), put \(d=x-u\) and \(y=v-d\). By the pivot pin and the two supports, \(d\) and \(v\) are orthogonal. Therefore
\[
       \sigma(y)=\sigma(u),\qquad
       q(y)=q(v)+q(d)\le h+T,\qquad x-v=u-y .
\]
This removes the \(2\sqrt{hT}\) term of a general transport. Conversely, each \(y\) in the named list gives the unique prospective pair
\[
       x_{<i}=u_{<i}-y_{<i},\quad x_i=a,\quad x_{>i}=0,\qquad
       v_{<i}=0,\quad v_i=b,\quad v_{>i}=y_{>i}.
\]
Keep it precisely when \(y_i=b\), \(q(x),q(v)\le h\), \(q(x-u)\le T\), and the requested conditions on \(x-v\) hold. These tests ensure \(y=v-(x-u)\) exactly. Consequently one complete list and polynomial work per output prices the entire neighborhood, including an exact rejection when no admissible nonzero difference survives. It requires no enumeration of the possible first words. The named oracle can itself restrict to \(y_i=b\), \(q(y_{<i})\le T\), and \(q(y_{\ge i})\le h\), with the same guarantee.

The pivot and its two digits can be chosen from a polynomial-size input menu that covers every word of energy at most \(2h\). If \(q(f)\le h\), simply take \(x=f,v=0\) and the final pivot. Otherwise take the first coordinate where the cumulative squared energy exceeds \(h\). The strict prefix and suffix energies are each at most \(h\). If their remaining capacities are \(A,C\), their sum is at least the square of the pivot magnitude \(m\), because \(q(f)\le 2h\). Then \(\lfloor\sqrt A\rfloor+\lfloor\sqrt C\rfloor\ge m\). To see this, if the sum of the floors were at most \(m-1\), set \(a'=\lfloor\sqrt A\rfloor+1\), \(b'=\lfloor\sqrt C\rfloor+1\). They would be positive integers summing to at most \(m+1\), so \(A+C\le(a')^2+(b')^2-2\le m^2-1\), a contradiction. Allocate two signed pieces of the pivot under these two capacities. This constructs a legal split with just that common coordinate. Trying the \(n(2\lfloor\sqrt h\rfloor+1)^2\) pivot choices covers the unknown split of a shortest word. The choice of an anchor within a given chart remains a separate issue. [Balanced integer splits](BALANCED_SPLIT_SHELL_COUNT.md) · [General overshoot transport](PHYSICAL_OVERSHOOT_CUTS.md)

## Radius up to order \(n^{1/4}\) with a polynomial-size answer

Let \(\mu\) be the squared first minimum of \(L\) and set \(h=\lceil\mu/2\rceil\). If \(T\le\mu/(8\sqrt n)\), then every list through \(h+T\) has at most \(4n^{3/2}+1\) points. Distinct points of one fiber have squared distance at least \(\mu\). Hence their integral inner product is at most \(\lfloor h+T-\mu/2\rfloor=T\). At most one point has squared norm strictly below \(\mu/4\). For all remaining points, normalize to unit norm. Their off-diagonal inner products are at most \(s=4T/\mu\le 1/(2\sqrt n)\).

For \(a_0=1/\sqrt n\), use the polynomial
\[
 F(t)=(t-s)(t+a_0)^2
     =t^3+(2a_0-s)(t^2-1/n)
        +(a_0^2-2a_0s)t+2(a_0-s)/n .
\]
The first three kernels on unit vectors are positive semidefinite, using the cubic tensor, the trace-free quadratic tensor, and the original unit vector. Their displayed coefficients are nonnegative. The constant is at least \(n^{-3/2}\). Off the diagonal, \(F(t)\le0\), and \(F(1)\le4\). Summing all entries gives at most \(4n^{3/2}\) normalized points. Add back the omitted point. This is the same cubic estimate that bounds enlarged balanced half balls. The orthogonal displacement puts a larger first-half neighborhood within its range. [Cubic bound for the narrow half shell](BALANCED_SPLIT_SHELL_COUNT.md#allowing-a-narrow-energy-interval)

For \(\mu=\Theta(n)\), the squared radius can thus be of order \(\sqrt n\). At a first block of linear size with many unused coordinates, its neighborhood can contain \(\exp(\Theta(\sqrt n\log n))\) admissible first words. For example take a ternary anchor of weight \(h-T\) on part of the block, then add \(T\) signed units on distinct unused coordinates. The complete named output is still polynomial. This is an output-size bound and does not make the complete fiber oracle affordable by itself. At hard native primes the cap \(h+T\) stays in the range where a prime-independent distribution of anchors is exponentially unlikely to give a useful list. [Prime dependence of the anchor](NATIVE_ANCHOR_INFORMATION.md)

The exact orthogonal transport also works with different caps \(h_L,h_R\) for the two blocks. Its named cap is \(h_R+T\), independently of \(h_L\) or of \(q(u)\). Thus a chart with \(h_R\) strictly below \(\mu/2\) can spend the difference on a larger neighborhood before increasing the named output bound. In particular a saving of order \(n\) on one of the blocks permits a squared radius of order \(n\) while the complete list remains polynomial. This observation requires covering a minimum with that lighter second block and obtaining a suitable lifted anchor on the other block.

## A neighborhood certificate requiring no fiber query

Suppose a certified lower bound \(\mu_0\le\mu\) and one explicit small point \(y_0\) at the key of \(u\) are available. The complete named list at cap \(E\) is already known to be \(\{y_0\}\) if
\[
      q(y_0)\le E,\qquad
      E+q(y_0)+2\lfloor\sqrt{E q(y_0)}\rfloor<\mu_0 .
\]
Any other \(y\) in the list would give a nonzero lattice difference \(y-y_0\) below \(\mu_0\), by Cauchy–Schwarz and integrality. In the orthogonal chart take \(E=h_R+T\). A region through squared radius \(T\) now has only the prospective difference \(u-y_0\), which can be checked directly against the target energy and both support and radius guards. In particular anchors of the form \(u=s+y_0\) with a known native \(s\) give these cuts without a new decoder call.

One simple use is \(y_0=0\) and \(h_R+T<\mu_0\). An input-derived native anchor \(s\) supported in the first block excludes the whole radius-\(T\) candidate neighborhood whenever \(q(s)\) exceeds the requested cap on the difference. Such anchors may themselves be overbudget. The argument gives individual regions without a bound on how many suffice, or how much of an unrestricted search they exclude.

## Using a named second moment instead of a list

Let \(Y\) be the named fiber, optionally with the displayed coordinate and energy guards. Suppose one can price the exact centered matrix
\[
                        C=\sum_{y\in Y}(u-y)(u-y)^\mathsf T.
\]
It is enough to compute its positive-weight version with every \(y\) receiving strictly positive weight. The rational range is precisely the span of the prospective differences. If it is zero, no nonzero difference occurs anywhere in the covered first-half neighborhood. In general every such difference lies in this certified subspace, even if the output points were never enumerated.

When the subspace rank is \(r\), select \(r\) physical coordinates on which the coordinate projection is injective on its range. For a requested energy cap \(B\) on the original difference, enumerate these integer coordinates within \(\lfloor\sqrt B\rfloor\), solve for the remaining coordinates by the rational subspace equations, and check integrality, the original syndrome, and the reconstructed split and neighborhood guards. There are at most \((2\lfloor\sqrt B\rfloor+1)^r\) queries. This prices the whole neighborhood if \(r\) is polylogarithmic and the numerical cap is polynomial. If the named fiber is nonempty and has at most \(M\) points, every entry of its uniform normalized matrix has denominator at most \(M\). Errors below \(1/(3M^2)\) can therefore be rounded to those exact entries by rational reconstruction. Determining emptiness or obtaining normalized moments on the named enlarged fiber remains a separate price.

## Exact finite replay

At \((n,p,\omega)=(8,3217,279)\), fix \(h=6,T=1\). The replay scans the interior pivots and the nonzero first pivot digits, keeping only left anchors whose ordinary fiber through six is a singleton. It requires a genuinely shared pivot and a nonzero strict block on either side when comparing transported and direct pairs. The two methods agree on all 408 tested anchors. At zero-based pivot two, the anchor \(u=(0,-1,-1,0,0,0,0,0)\) has one named point at cap six and two at cap seven. The other point is \(y=(1,0,1,0,2,0,0,1)\), with opposite pivot digit \(+1\). Orthogonal transport recovers \(u-y=(-1,-1,-2,0,-2,0,0,-1)\), of energy eleven. An independent enumeration certifies eleven as the lattice minimum. The general-radius cap \(6+1+2\lfloor\sqrt6\rfloor=11\) would supply 19 named points at this anchor. The replay uses complete finite fiber tables and does not test a large-input fiber pricer. [Exact replay](../code/experiments/orthogonal_overshoot_anchor.py)
