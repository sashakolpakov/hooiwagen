# Two characteristic-two traces for the signed integer cycle

The orbit parity of a dyadic signed cycle can be computed from two traces with one distinguished transition. Both are ordinary homogeneous powers over characteristic two. Each trace also has an exact expression with **no carry-state loop** as two arithmetic-progression sums of an unrestricted digit polynomial. These formulas remove the normalized division and the separate orientation mark. Computing the structured sums at binary energy for arbitrary inputs remains open. [Cycle reduction](../../../HOMOGENEOUS_INTEGER_CYCLE.md) · [Earlier characteristic-two mark](PERIODIC_SYMBOLIC_ROUTE.md)

## The integral identity

Write $Z$ for the energy variable. Let $n\ge2$ be a power of two, $t\ge2$ integral, and use the same even nonnegative integer digit cost $\phi$ at each site, with $\phi(0)=0$. The rank-one target has $\phi=\phi_h$ and $M=1+h^2$. Through squared energy $T$, every step $z=tu_j-u_{j-1}$ satisfies $|z|\le\sqrt{MT}$. The signed wrap forces every state to have magnitude at most
$$
 U=\left\lfloor\frac{\sqrt{MT}}{t-1}\right\rfloor .
$$
Indeed take a site of maximal state magnitude and apply the triangle inequality to its digit. The same bound works for a nonzero fixed row $w$ with $M=\|w\|^2$ and for either choice of wrap sign. Work modulo $Z^{T+1}$ throughout. On integer states $-U,\ldots,U$, set $K_{ij}=Z^{\phi(tj-i)}$, and let $S$ negate a state. The signed-cycle theta series is $\Theta=\operatorname{tr}(S K^n)$. The sign operator commutes with $K$. Its even and odd subspaces over the rationals yield the difference of two integral matrix traces.

In detail, take $i,j$ to be state magnitudes. Define $A_{00}=1$, $A_{0j}=0$, $A_{i0}=K_{i0}$ for $i,j>0$ as applicable, and $A_{ij}=K_{ij}-K_{i,-j}$ for $i,j>0$. Put $B_{i0}=0$ and $B_{ij}=K_{i,-j}$ for $i\ge0,j>0$. On even functions $K$ acts by $A+2B$. On odd functions it acts by the lower right block of $A$. Since $A$ is block triangular,
$$
 \Theta-1=\operatorname{tr}((A+2B)^n)-\operatorname{tr}(A^n).
$$

**Single insertion.** For any two square matrices $A,B$ over $\mathbb Z[Z]$ and dyadic $n\ge2$, put $H_\ell=\operatorname{tr}(BA^{\ell-1})\bmod2$. Then
$$
 \boxed{\frac{\operatorname{tr}((A+2B)^n)-\operatorname{tr}(A^n)}{2n}
           \bmod2 = H_n+ H_{n/2}^{\,2}.}
$$
Expand the numerator as binary words with $j>0$ letters $B$. Group words by cyclic rotation, which preserves the trace without assuming the matrices commute. An orbit that is a $2^a$-fold repetition has length $n/2^a$, and $2^a$ divides $j$. Its contribution after division has multiplier $2^{j-1-a}$. Only $j=1,a=0$ and $j=2,a=1$ survive modulo two. The first gives $H_n$. The two occurrences in the second are antipodal, giving $\operatorname{tr}((BA^{n/2-1})^2)=H_{n/2}^2$ in characteristic two. This proves coefficientwise integral divisibility as well. For the scalar cube $A=1$, this gives the familiar $B+B^2$. Denoting by $\operatorname{pref}_T$ the sum of coefficients through grade $T$, the requested bit is
$$
 \operatorname{pref}_T H_n+\operatorname{pref}_{\lfloor T/2\rfloor}H_{n/2}\pmod2.
$$
The use of a free signed scalar orbit of size $2n$ is valid for nonzero words at dyadic degree. A tied minimum physical lift of a digit is counted once here because $K$ counts cycle words. To transfer a physical ball count one needs the injectivity through the cap established by the separated rows in the reduction.

The primary Witt-vector literature gives the relation of characteristic polynomials to traces of powers, including for noncommutative coefficients, and the identification of cyclic orbit counts with necklace and Witt coordinates. For example the formal series $-\log\det(I-YA)$ has $n$th coefficient $\operatorname{tr}(A^n)/n$. These identities explain the normalized trace. They supply no complexity bound for the coefficients of the particular binary-weighted cycle. The rotation calculation above gives the exact additional reduction needed here and requires no choice of a primitive root in a large finite extension. [Dotto, Krause, Nikolaus and Patchkoria, §2](https://www.cambridge.org/core/journals/compositio-mathematica/article/witt-vectors-with-coefficients-and-characteristic-polynomials-over-noncommutative-rings/26F8B8A6E4C4EBFAE28DB8B0B88F02C3) · [Dress and Siebeneicher, cyclic Burnside and necklace rings](https://www.sciencedirect.com/science/article/pii/0001870889900273)

## Eliminating the carry-state trace

Let $m=\ell-1$, $D(X,Z)=\sum_{d\in\mathbb Z}X^dZ^{\phi(d)}$ and $P_m(Y)=\prod_{i=0}^{m-1}D(Y^{t^i},Z)$. Truncation in $Z$ makes these finite. Write $p_s(Z)=[Y^s]P_m(Y)$ and take all arithmetic in characteristic two. Then
$$
 H_\ell =
 \sum_{d>0}Z^{\phi(d)}
 \left(
 \sum_{\substack{-d/t\le s<t^m d\\ s\equiv t^m d\bmod(t^\ell+1)}}p_s
 +
 \sum_{\substack{d/t<s<t^m d\\ s\equiv t^m d\bmod(t^\ell-1)}}p_s
 \right).
 \tag{1}
$$
This includes $\ell=1$, when $P_0=1$.

**Unfolding proof.** The distinguished transition entering the trace has cost $\phi(d)$ with $d=i+tj$ for $i\ge0,j>0$. Reduction modulo two identifies $A$ with $A+2B$, the restriction of $K$ to even functions. Thus $(A^m)_{ji}$ is $(K^m)_{j,i}+(K^m)_{j,-i}$ for $i>0$. For $i=0$ use $(K^m)_{j,0}$ once. Along an unrestricted path with start $j$ and endpoint $i$, the weighted sum of the $m$ emitted digits is $t^mi-j$. Conversely, that sum and the endpoints determine the intermediate integer states uniquely by backward substitution. The path enumerator is $p_{t^mi-j}$. Sign symmetry gives $p_{t^mi+j}$ for the other endpoint. Using unrestricted paths here is legitimate after the distinguished edge is attached. Either endpoint choice closes the magnitudes into a cycle, so the same maximum-magnitude argument used above bounds every state by $U$ whenever the total energy is at most $T$.

For the first endpoint put $s=t^mi-j$. Solving for the two state indices gives
$$
 j=(t^m d-s)/(t^\ell+1),\qquad i=(d+t s)/(t^\ell+1).
$$
The integers $i\ge0,j>0$ give the first window in (1). For the other endpoint, put $s=t^mi+j$. Here $j=(t^m d-s)/(t^\ell-1)$ and $i=(t s-d)/(t^\ell-1)$. Requiring $i,j>0$ gives the second window. This proves the strict endpoints, including the removal of the duplicated zero endpoint.

An equivalent constant term has a kernel of constant description size. Set $a=X^{-1}Y^{-t^m}$, $b=X^{-t}Y$ and $c=X^{-t}Y^{-1}$. Then
$$
 H_\ell=\operatorname{CT}_{X,Y}
 \ D(X,Z)P_m(Y)
 \left(\frac{b}{(1-a)(1-b)}+
       \frac{ac}{(1-a)(1-c)}\right).
 \tag{2}
$$
Expand the geometric factors in nonpositive powers of $X$. Their exponents enumerate $i\ge0,j>0$ and $i,j>0$, respectively, so each relevant constant term has only finitely many contributing monomials at the given cap. The prefix in energy is $[Z^T]H_\ell/(1-Z)$.

## Bit cost and the remaining extraction

For the two-track cost, a point query to $\phi(d)$ uses integer arithmetic in polynomial bit time. The product in (2) has at most $n$ copies of a unary theta series. Its exponent multipliers have $O(n\log t)$ bits. This describes the input to the constant-term operation succinctly. Even the special case $h=0$ allows order $\sqrt T$ different unary grades. The short formula for each leaf and the two displayed rational kernels do not turn the full product into a polynomial-size explicit rational function. Scanning every leaf grade, every residue class, or every endpoint can have exponential bit cost. A quantum Fourier transform alone supplies neither an exact coefficient nor a lower bound on its sampling probability.

A binary-cap subclass does have a priced algorithm. Let $k=1+U$ and let $\mathcal I$ be the input bit size with the degree $n$ charged. Construct the $k$-state matrices over characteristic two from at most two explicit energy monomials per entry. Use the homogeneous-power expansion of the adjugate and determinant to enumerate the surviving terms of $A^{\ell-1}$, append the single $B$ monomial and test the total grade. For $\ell=1$ take the trace of $B$ directly. With $L=1+\lfloor\log_2 n\rfloor$, the bit cost, including sparse term assembly, is bounded by
$$
 \big((6k)^{O(k)}(L+1)\big)^{O(1+L)}\operatorname{poly}(\mathcal I,L).
$$
It is quasipolynomial when $k$ is polylogarithmic in $\mathcal I$, even for a binary cutoff much larger than $\mathcal I$. Unbounded $k$ remains a separate case. Equations (1) and (2) are exact there, but their bit complexity is open. [Homogeneous-power algorithm](../../../NATIVE_TENSOR_CONTRACTION.md)

The unrestricted problem of returning a *specified* $p_s$ at a specified grade already contains parsimonious three-dimensional matching. In the two-track fixed-endpoint reduction, $h>2\sqrt K$ makes each feasible digit string's physical lift unique, all accepting lifts have exact grade $K$, and $s=c$ is the arbitrary supplied target. If a length $m=2^u-1$ is required, take the first such $m$ above the padding bound and move the high copy to $m-1-F$. All occupied intervals remain disjoint and the degree argument still applies. A uniform quasipolynomial individual-coefficient algorithm would therefore put parity three-dimensional matching in quasipolynomial time. Neither prescribed-target hardness nor this padding argument implies hardness of the two correlated progression sums in (1). The outer digit, residue, sign and interval endpoints there are tied to one another. [Fixed-endpoint construction and checking assumptions](CYCLE_DECIMATION_AUDIT.md) · [Bosboom et al., Lemma 2.1 and Theorem 2.2](https://erikdemaine.org/papers/PathPuzzles_GC/paper.pdf#page=3)

## Frozen finite checks

The replay compares 108 deterministic noncommuting integer matrix examples with direct division of traces. Eight complete native balls in degrees 2, 4 and 8 compare three independent computations at every individual energy and every prefix. The reference enumerates the physical two-track ball, keeps one minimum per emitted word, tests the native congruence, and divides the nonzero shell by $2n$. Both the folded transfer matrices and the scalar windows in (1) agreed throughout. These are classical exact integer checks. All configurations, code, and SHA-256 pins were recorded before the first run. [Protocol](../../../../code/research-audits/original-target-2026-12-05/continuation/cycle-necklace-replay/protocol.json) · [Source](../../../../code/research-audits/original-target-2026-12-05/continuation/cycle-necklace-replay/replay.py) · [Manifest](../../../../code/research-audits/original-target-2026-12-05/continuation/cycle-necklace-replay/manifest.json) · [Output](../../../../code/research-audits/original-target-2026-12-05/continuation/cycle-necklace-replay/results.json)
