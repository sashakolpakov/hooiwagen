# Which dyadic digits does one Hermitian value determine?

Let $K=\mathbb Q(\zeta)$, where $\zeta$ has order $2n$, and let $n\ge4$ be a power of two. In the dyadic completion write $\pi=1-\zeta$, $v(\pi)=1$, and $\delta=\pi\bar\pi$. Then $v(2)=n$, $\bar\pi=-\zeta^{-1}\pi$, and the residue field is $\mathbb F_2$. Conjugation throughout is complex conjugation. We consider unit residues up to multiplication by a power of $\zeta$.

For a rank-one ideal with Hermitian value $b=\alpha x\bar x$, choose a dyadic local generator $a$ of the ideal. The value determines $s=v(b/(\alpha a\bar a))/2$. The unit $u=x/(a\pi^s)$ has
$$
 b_0=u\bar u=\frac{b}{\alpha a\bar a\,\delta^s}.
$$
The exact value determines the rotation class of $u\bmod\pi^6$. At precision $\pi^7$ there are already two compatible rotation classes even for the exact value $b_0=1$. More generally we count the compatible classes of local units at every precision. The scalar squared length gives only the normalized trace of $b$. The independent first-digit experiment includes a fixed lattice with both first digits attained at the same shortest length and valuation. [First-digit arithmetic and results](research-audits/dyadic-norm-digit/RESULTS.md) · [Connection with shortest-vector acquisition](DYADIC_MINIMUM_RESIDUES.md)

## Two digits and their required precision

For $i=3,5$ put $N_i=(1+\pi^i)(1+\bar\pi^i)$. Each unit has a unique expression
$$
 u\equiv\zeta^j(1+\pi^3)^e(1+\pi^5)^f\pmod {\pi^6},
 \qquad 0\le j<8,\quad e,f\in\{0,1\}.
$$
Indeed $\zeta,\zeta^2,\zeta^4$ first differ from one at depths $1,2,4$. Together with the two displayed units they give one pivot at each depth from one to five. Successively removing the occupied digits proves the assertion. This works also in degree four, where $\zeta^4=-1$.

A factor congruent to one modulo $\pi^h$ has norm congruent to one modulo $\pi^{h+1}$, for $h\ge1$. The two conjugate leading digits add to zero in the residue field. Direct expansion using $v(2)\ge4$ gives
$$
 N_3\equiv1+\pi^4+\pi^6,\qquad
 N_5\equiv1+\pi^6\pmod {\pi^7}.
$$
For the first identity, $\pi^3+\bar\pi^3=\pi^3(1-(1-\pi)^{-3})\equiv\pi^4\bmod\pi^7$, since the coefficients through degree three in the parentheses are $-3,-6,-10$. The product $\pi^3\bar\pi^3\equiv\pi^6\bmod\pi^7$. For the second identity only the leading term of $1-(1-\pi)^{-5}$ contributes. Hence
$$
 b_0\equiv 1+e\pi^4+((e+f)\bmod 2)\pi^6\pmod {\pi^7}.
$$
Read $e$ by testing $b_0-1\bmod\pi^5$, then read $f$ by testing $b_0/N_3^e-1\bmod\pi^7$. Each precision is sharp, as comparison with $u=1+\pi^3$ and $u=1+\pi^5$, respectively, shows. In the real completion these are precisions $\delta^3$ and $\delta^4$, since the real valuations in the $v$ convention are even. Before normalization the absolute $\pi$-precision adds $v(b)$ to the indicated exponent.

An independent exact PARI check used the 32 representatives $1+\sum_{i=1}^5 c_i\pi^i$, $c_i\in\{0,1\}$, for each $n=4,8,16$. Taking the ordinary 2-adic valuation of the absolute field norm computes $v$, since the unique prime over two has residue degree one. In each degree eight representatives gave each of the four decoded pairs. All 32 matched exactly one of the eight rotations at precision $\pi^6$. The depth-seven counterexample below attained maximum agreement six over all $2n$ roots in each of the three checks.

## Exact local phase count

Let $P_h$ be the image modulo $\pi^h$ of the local units with exact norm one. For $h\ge2$,
$$
 |P_h|=2^{1+\lfloor(h-1)/2\rfloor},\qquad
 |P_h/\langle\zeta\rangle|=
 2^{1+\lfloor(h-1)/2\rfloor-\min\{\log_2(2n),\,1+\lfloor\log_2(h-1)\rfloor\}}.
$$
These are also the sizes of the residue fiber, respectively the fiber modulo rotations, of any attained exact local unit norm. Divide by one chosen solution to identify the fiber with $P_h$.

To prove the first count, write $O^+$ for the integers of the real completion. The polynomial $T^2-\delta T+\delta$ of $\pi$ is Eisenstein there, so every local integer is $c+\pi d$ with $c,d\in O^+$. For a unit, $c$ is a unit. After dividing by $c$, its ratio to its conjugate takes the form
$$
   \frac{1+\pi r}{1+\bar\pi r},\qquad r\in O^+.
$$
Two such ratios differ by a unit multiple of $(\pi-\bar\pi)(r-r')$. Since $\pi-\bar\pi=2\pi-\delta$ has valuation two and $v(\delta)=2$, their number modulo $\pi^h$ is $2^{\lfloor(h-1)/2\rfloor}$. All are one modulo $\pi^2$. Every norm-one element $v_0$ is $t/\bar t$, since one may take $t=1+v_0$ except at $v_0=-1$, when $t=\pi-\bar\pi$ works. An even valuation of $t$ can be removed by a real power of $\delta$. The odd case contributes one other coset represented by $\pi/\bar\pi=-\zeta$, which differs from one at depth one. This proves the first formula. For the second, $v(1-\zeta^j)=2^{v_2(j)}$ for $0<j<2n$.

In particular, the norm-one element
$$
 w=\frac{1+\pi^5}{1+\bar\pi^5}
$$
has $v(w-1)=6$, since $1+\zeta^{-5}$ has valuation one. No root has its first deviation from one at depth six. Thus the exact norm loses a phase at precision seven. This example is a local unit and a global field element. Every *globally integral* unit with $w\bar w=1$ is a root of unity by Kronecker's theorem.

## Distinct slopes over the half-degree field

Let $n\ge8$, $E=\mathbb Q(\zeta^2)$, $S$ its dyadic integers and $\lambda=1-\zeta^2$. Here $E$ is the lower cyclotomic field and is distinct from the real field. For $\ell\ge2$, the norm-one units modulo $\pi^{2\ell}$ give exactly
$$
                 2^{\lfloor\ell/2\rfloor}
$$
lines in $\mathbb P^1(S/\lambda^\ell S)$, or half that number up to scalar root rotations. A local unit is a primitive vector over $S$, and two such vectors give the same line exactly when their ratio belongs to the image of $S^\times$.

We verify that $P_{2\ell}\cap\operatorname{im}(S^\times)$ equals the image of the exact norm-one units of $E$. For $z\in S^\times$ in this intersection, $z\bar z\equiv1\bmod\lambda^{\ell+1}$, by the extra digit in the norm at precision $\pi^{2\ell}$ and $v(\lambda)=2$. In $E$ there is an exact phase with first digit at depth one given by $\zeta^2$, at depth two by $\zeta^4$, and at every even $t\ge4$ by the ratio of $1+\lambda^{t-1}$ to its conjugate. After removing any such leading digit, an odd leading depth $3\le j<\ell$ is impossible. Indeed, for a unit $c\in S$, the norm of $1+c\lambda^j$ differs from one at depth exactly $j+1$. Conjugation fixes $c\bmod\lambda^2$, the factor $1-(1-\lambda)^{-j}$ has depth one, and the quadratic term has depth $2j>j+1$. This proves the intersection statement by induction on the depth. Dividing the count for $K$ at precision $2\ell$ by that for $E$ at precision $\ell$ gives the displayed formula. The rotations induce exactly two different projective actions on these lines, since $\zeta^2\in E$ but $\zeta$ cannot coincide with an $E$-unit even modulo $\pi^2$.

For modulus $2^k$ this leaves $2^{\lfloor nk/4\rfloor-1}$ projective classes after rotations when $\ell=nk/2\ge2$. All can simultaneously occur for integral words of a single common exact value $b=q^2$. Use the global phase generators above with $\pi$ in place of $\lambda$, at depths below $2\ell$. Multiplying by the same odd positive integer $q$, the product of the absolute field norms of their denominators, clears the denominator of every subset product. Each generator is needed at most once by digit elimination. As $|\sigma(\pi)|\le2$, this gives $\log q=O(n\ell^2)$. These words have the indicated projective slopes since $q$ is a unit in $S$. This common-value example places no shortest-vector condition on the words. The count measures the size of a slope menu inferred from the algebraic reading alone. It leaves open ways to use global minimality or the given ideal. [Slope recovery from a supplied menu](DYADIC_MINIMUM_RESIDUES.md)

For an independent finite check in degree 16, take $2\ell\le16$. The quotient in the upper field is then $\mathbb F_2[\pi]/(\pi^{2\ell})$, with $\lambda=\pi^2$. Multiplying the explicit phase pivots gives all upper phases. Write each as $A(\lambda)+\pi B(\lambda)$ and deduplicate the slopes $B/A$. For $\ell=2,3,4,5,6,7,8$, the observed numbers of upper phases were $4,8,16,32,64,128,256$, and the numbers of distinct slopes were $2,2,4,4,8,8,16$.
