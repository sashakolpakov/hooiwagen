# A closed-cycle minimum from two integer coordinates in the cyclotomic ring

Let $n\ge2$ be dyadic, $R=\mathbb Z[X]/(X^n+1)$, $q(x)$ the squared ordinary coefficient norm, and $Q=t^n+1$ for integer $t\ge2$. Consider the homogeneous two-track lattice
\[
 \Gamma_A=\{(x,y)\in R^2:x(t)+Ay(t)=0\bmod Q\}.
\]
Write $\mu$ for its first positive squared norm. Suppose that for some positive integers $H,K$ and nonzero $\rho\in R$,
\[
        A=H\rho(t)\bmod Q,\qquad t=HK+\delta,\qquad
        \|\rho\|_1\le S,\quad 1+|\delta|\le D .
\]
Only $A,t,n$ and upper bounds $S,D$ are needed. There is no subfield restriction on the positions of the coefficients of $\rho$. For $C\ge1$, a deterministic algorithm computes $\mu$, a witness, and every occupied grade with its multiplicity through $C\mu$ in $(4n+1)^{O(CD^2S^2)}\operatorname{poly}(\beta)$ bit operations, where $\beta$ includes the written parameters. It may use a sparse list of grades when the first grade itself is exponentially large. In particular fixed $C,D,S$ give polynomial time, and $CD^2S^2=O(\log n)$ gives $n^{O(\log n)}\operatorname{poly}(\beta)$. The same bound holds for the nonzero signed integer cycle with local prices $\phi_A$.

## Exact coordinates and a finite price

Put $J=X-\delta$. Every graph word has unique integer coordinates $u,v\in R$ satisfying
\[
           x=Hv-Ju,\qquad \rho y=Ku-v .                          \tag{1}
\]
Indeed $x+H\rho y=(t-X)u$ gives $u$ by exact division, and $v=Ku-\rho y$. Conversely use any integer $u,v$ for which $\rho$ divides $Ku-v$ in $R$. Division takes place in the cyclotomic field followed by a test of coefficient integrality. Equation (1) then gives exactly one graph word. In particular no boundary or aggregate evaluation has to be guessed.

Multiplication by $\rho$ has operator norm at most $S$ and multiplication by $J$ has norm at most $D$. Set $P=DS$ and $\eta=\min(H^2,K^2/S^2)$. Expanding the first term and the lower bound on the second gives
\[
\begin{split}
 q(x)+q(y)
 &\ge q(Hv-Ju)+S^{-2}q(Ku-v)\\
 &\ge \big(1-DS/K-1/(HS)\big)
              \big(H^2 q(v)+(K^2/S^2)q(u)\big).
\end{split}
\]
The cross terms have magnitude at most $2(HD+K/S^2)\sqrt{q(u)q(v)}$; the stated inequality follows by the arithmetic–geometric mean. The choices $(u,v)=(0,\rho)$ and $(\rho,0)$ supply two nonzero physical words of energies $1+H^2q(\rho)$ and $q(J\rho)+K^2$. Thus the explicit incumbent
\[
       E=\min(1+H^2q(\rho),\ K^2+q(J\rho))\le S^2\eta+P^2.
\]
If $K\le4DS$ or $HS\le4$, then $E\le17P^2$, and direct enumeration of the ambient physical ball through $CE$ suffices. Otherwise $\eta\ge1$ and the lower bound is at least $\eta(q(u)+q(v))/2$. Every word through $CE$ therefore has $q(u)+q(v)\le4CP^2$. Enumerate all such integer pairs, divide and test as in (1), and retain words through $CE$. One sparse-energy enumeration suffices both to find the minimum and then to restrict the collected grades to $C\mu$. Integer vectors of energy $E'$ have $\ell_1$ norm at most $\lfloor E'\rfloor$, and hence belong to the set of sums of $\lfloor E'\rfloor$ signed coordinate units or zeros. This proves the time bound, with duplicate-free generation or deduplication of the pairs. All arithmetic, including the inverse of $\rho$ via rational linear algebra, uses polynomially many bits in the input and the binary cap.

To recover a usable chart, form the centered representative of $A\bmod Q$ and try its ordinary centered base-$t$ expansion of length $n$, checking literal equality after division. If $K>4DS$, then $t-1=HK+\delta-1\ge HK-D>2HS$, so the coefficients of $H\rho$ are strictly interior centered digits, and $|H\rho(t)|<Q/2$. The expansion must recover $g=H\rho$ in this case. For each allowed $\delta$ with $t-\delta>0$, take $H'=\gcd(t-\delta,g_0,\ldots,g_{n-1})$, set $K'=(t-\delta)/H'$ and $\rho'=g/H'$, and test all the displayed chart conditions. For the genuine shift, $H'$ is a multiple of $H$ and $\|\rho'\|_1\le S$. Any verified chart works. If none is found, the original promise forces $K\le4DS$, so $\mu\le17P^2$ and the ambient ball through $17CP^2$ suffices. The bound is a promise running time; a low-energy answer obtained by exhaustive enumeration or an acquired chart is independently checkable.

For the signed cycle take $A$ to be the actual integer weight, $M=1+A^2$, and $C_0=\phi_A(t)+1$ the cost of a signed unit carry. If $C_0<M$, a vertical physical word $(x,y)$ with $x+Ay=0$ costs at least $M$ unless zero. The physical and positive-cycle minima are then equal. Enumerate all physical words through the required cap and key them by the emission $x+Ay$. Taking the least cost per key and excluding the zero key gives the exact cycle grades, including ties between distinct carries. If $C_0\ge M$, the centered-square formula implies $t^2\ge3M^2/4-M$ and hence $M/t\le2$. Moreover $\phi_A(t)\le t^2/M+M/4$. The rotation is an isometry, so every cycle through $C C_0$ satisfies $q(u)\le MC C_0/(t-1)^2=O(C)$. Enumerate these carries directly, compute their site prices, and restrict the histogram through $C$ times the resulting first grade. [Cycle and reverse reduction](../../../HOMOGENEOUS_INTEGER_CYCLE.md)

## An explicit separation from projective rows in proper standard subfields

Let $n\ge8$, $H\ge 16$, $K=4H+1$, $\delta=-1$, and $\rho=1+2X+X^3$. Then $D=2,S=4$ are fixed. All nonzero physical words have energy at least $H^2/2$ by the lower bound, and $\mu\le1+6H^2$. The algorithm consequently prices shells at growing, potentially exponential, minima. For *every* proper standard subfield $E=\mathbb Q(X^e)$ with $e\mid n$, $e\ge2$, and every relative rotation $j$, the only graph word satisfying
\[
       x\in E,\qquad y\in X^j E,\qquad q(x)+q(y)<H^4/1000
\]
is zero.

Indeed the lower bound gives $\max(\|u\|_\infty,\|v\|_\infty)<H/\sqrt{500}<H/20$. Off the $E$ coefficient positions, $Hv=(X+1)u$. Each coefficient of the right side has magnitude strictly below $H$, so $v,(X+1)u\in E$. Put $w=\rho X^j$ and $W=wE$. Write $w=\sum_{a<e}X^a w_a$ and $z=\sum_{a<e}X^a z_a$ with coefficients in $\mathbb Z[X^e]$ for integral $z,w$. The maps $M_{ab}(z)=w_a z_b-w_b z_a$ have common kernel $W$ over $E$. Every coefficient of $M_{ab}(v)$ has magnitude at most $2S\|v\|_\infty<K$. Since $Ku-v=\rho y\in W$, we have $K M_{ab}(u)=M_{ab}(v)$, and integral divisibility forces both sides to vanish. Thus $u,v\in W$. Both $\rho$ and $(X+1)\rho$ have coefficients on both parity classes. No shift of either can belong to $E$, whose positions are all multiples of $e$. Hence $W\cap E=0$ and $(X+1)W\cap E=0$, forcing $v=u=0$.

In a degree-$d$ standard subfield a projective row certificate of height $h$ gives a nonzero word of the above form of energy at most $dh$: apply Minkowski to the saturated row line and use the rotated congruence. Consequently every such certificate has $h/t\ge H^4/(1000dt)=\Omega(H^2/d)$. Taking $H$ exponentially large in $n$ excludes all quasipolynomial height windows in proper standard subfields, even while the new running time stays polynomial. Unit multipliers are available if needed. Choose $H=(2^n+1)$ times the odd part of $|N_{K_n/\mathbb Q}(\rho)|$, with $K_n=\mathbb Q(X)$. Then $t$ is even and $Q$ is odd. Every prime dividing $H$ has $Q\equiv2$ modulo that prime. Any prime dividing both $\rho(t)$ and $Q$ divides the resultant $|N(\rho)|$, hence also $H$ because it is odd. This proves $\gcd(A,Q)=1$. [Projective height and the saturated line](../../../SUBFIELD_HEIGHT_CYCLE_CVP.md#recover-the-row)

## The first coefficients for a balanced multiplier at the crossover

Take $n\ge4$, $i=X^{n/2}$, $\rho=1+i$, $\delta=0$, and $H,K\ge10$. Here $A=H(1+t^{n/2})$ modulo $Q$, and the least squared *rational* slope over all relative rotations lies between $(Q-1)/16$ and $2(Q-1)$. The balance proof uses $H\mid t$ and applies on both sides of the crossover. [Arithmetic balance proof](../../../SUBFIELD_HEIGHT_CYCLE_CVP.md#a-balanced-integer-slope-and-its-first-theta-coefficient)

In (1) one now has the exact second cost $\tfrac12 q(Ku-v)$ with $v\equiv Ku\bmod(1+i)R$. Using the same cross-term bound with $S=\sqrt2$ and $D=1$ gives cost at least
\[
  (1-\sqrt2/K-1/(\sqrt2 H))\,\eta_0(q(u)+q(v)),\qquad
             \eta_0=\min(H^2,K^2/2).
\]
The parenthesis exceeds $3/4$. At all grades $T<9\eta_0/4$, only $q(u)+q(v)\le2$ can occur. This interval contains the first positive grade since the two pure witnesses cost at most $2\eta_0+2<9\eta_0/4$.

The complete theta polynomial through this strict cutoff is obtained by discarding out-of-range terms in the following expressions. Write $a=1+2H^2$.

- If $K$ is even, put $b=1+K^2/2$. The polynomial is $1+2n z^a+2n z^b+2n(n-1)z^{2b}$, and $\mu=\min(a,b)$.
- If $K$ is odd, put $b=2+K^2$ and $d=1+H^2+(K-1)^2/2$. The polynomial is
\[
       1+2n(z^a+z^b+z^d+2z^{d+K}+z^{d+2K}),\qquad
                         \mu=\min(a,b,d).
\]
Coincident exponents add their multiplicities.

For $u=0$, the nonzero $v$ through the digit bound has the form $(1+i)$ times a signed monomial. When $v=0$ and $K$ is even, $q(u)=1$ or $2$. When $v=0$ and $K$ is odd, $u$ is divisible by $1+i$, and its only possible nonzero grade is two. All remaining pairs have $u,v$ signed monomials. For even $K$ the residue rule excludes these. For odd $K$ the residue rule gives $v=u,-u,iu,-iu$, since reduction modulo $1+i$ preserves the index of the power basis over $\mathbb Z[i]$. The index of $Xu$ is different when $n\ge4$. Thus $v\perp Xu$, and the four costs are $d,d+2K,d+K,d+K$, respectively. This proves both theta formulas. The same coefficients count cycle words on this interval for the positive representative $A=H(1+t^{n/2})$: two unequal physical lifts of the same emission differ by a nonzero word of squared length at least $1+A^2>4T$.

For infinitely many strict mixed minima take $K+H\sqrt2=(3+2\sqrt2)^j$ with $H\ge10$. Then $K$ is odd, $K^2=2H^2+1$, and the first squared length is $d=2H^2+2-K$, with exactly $2n$ words from $v=u$ a signed monomial. The pure witnesses have costs $2H^2+1$ and $2H^2+3$. Here the simple lower bound forcing the literal equation $x=-H(1+i)y$ fails, and the minimum really uses both variables in (1). A small subfield row already gives a polynomial dynamic program on this Gaussian family. The formula determines its first coefficients directly, while the general algorithm above also allows $\rho$ with terms in arbitrary top-field positions. [Prior subfield algorithm](../../../SUBFIELD_HEIGHT_CYCLE_CVP.md)

## Exact finite checks

An independent rational LDL enumeration used only $(n,t,A)$ to form the full index-$Q$ physical graph lattice. At $(n,H,K)=(4,12,17)$ it found the nonzero grade–multiplicity pairs $(273,8),(289,8),(290,16),(291,8),(307,8)$ through 323. At $(8,10,20)$ the two pure branches contributed 32 first vectors at 201 through cutoff 224. At $(8,15,20)$ there were 16 words at 201 and 112 words at 402 through 449. All three histograms agree with the complete polynomials above.

On a separate degree-four instance the public base was 1,172. The chart procedure recovered $H=17$, $K=69$, $\delta=-1$, and $\rho=1+2X+X^3$. The exact digit bound was six. Testing 6,865 integral $(u,v)$ pairs recovered the same individual physical words as the independent LDL ball, including eight words at 1,073 and eight at 1,735. [Runnable GP replay](../../../../code/experiments/near_divisor_cycle_return.gp)
