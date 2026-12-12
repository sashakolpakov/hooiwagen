# Short polynomial denominators and offsets in a closed radix graph

Write $R=\mathbb Z[X]/(X^n+1)$ for dyadic $n\ge2$, $q$ for squared coefficient norm, $t\ge2$, $Q=t^n+1$, and $\Gamma_A=\{(x,y)\in R^2:x(t)+A y(t)=0\bmod Q\}$. Let $\mu$ be its first positive squared norm. Suppose that
\[
       A w(t)=H\rho(t)+s(t)\pmod Q,\qquad t=HK+\delta ,
\]
for positive $H,K$, nonzero $w,\rho\in R$, and $s\in R$. Assume $\|w\|_1,\|\rho\|_1,\|s\|_1\le S$ and $1+|\delta|\le D$, where $S,D\ge1$. The residues of $w$ and $\rho$ may be nonunits. From just $A,t,n,S,D$, a deterministic algorithm finds a minimum word and counts every grade through $C\mu$, $C\ge1$, in
\[
              (4n+1)^{O(CD^2S^4)}\operatorname{poly}(\beta)
\]
bit operations for input length $\beta$. The analogous statement holds with the minimum and grades of the nonzero signed integer cycle whose integer weight is $A$. The running time is polynomial for fixed $C,D,S$ and $n^{O(\log n)}\operatorname{poly}(\beta)$ when $CD^2S^4=O(\log n)$. The witness polynomials may use arbitrary powers of $X$.

## Bound the two integer coordinates

Set $J=X-\delta$. A physical word gives unique $u,v\in R$ by
\[
  wx+(H\rho+s)y=(t-X)u,\quad v=Ku-\rho y,\qquad
  wx+s y=Hv-Ju,\quad \rho y=Ku-v .                          \tag{1}
\]
Existence of $u$ uses the evaluation kernel $(t-X)R$. Conversely solve the last two identities by field division, test that both $x,y$ are integral, and verify the original congruence. This last test matters when $w(t)$ is a nonunit. A given pair $u,v$ supplies at most one word since $w,\rho$ are nonzero in the field. Two explicit nonzero words are $(H\rho+s,-w)$ and $(-J\rho-Ks,Kw)$. Their congruences follow directly from the public identity even when multiplication by $w(t)$ cannot be cancelled.

Let $E$ be the cheaper of these two words. Multiplication by each short polynomial has operator norm at most $S$. The sum $q(wx+sy)+q(\rho y)$ is at most $3S^2(q(x)+q(y))$. On the right of (1), expanding and bounding the two cross terms gives
\[
 q(Hv-Ju)+q(Ku-v)\ge(1-D/K-1/H)\big(H^2q(v)+K^2q(u)\big).
\]
In particular for $K>4D$ and $H>4$ let $\eta=\min(H^2,K^2)$. The witness energies give $E\le5S^2\eta$, while every graph word costs at least $\eta(q(u)+q(v))/(6S^2)$. Enumerate $q(u)+q(v)\le30CS^4$ using (1), retaining the physical words through $CE$. This contains the full first shell and every grade up to $C\mu$. For $H\le4$ or $K\le4DS$, the witnesses instead give $E\le41D^2S^4$ and it suffices to enumerate the physical ball. Counting signed coordinate units in either space bounds the number of trials as in the theorem, including deduplication. The cyclotomic divisions, residue checks and sparse grade histogram use polynomial bit arithmetic per word.

## Recover the chart

Enumerate all $w\ne0$ and $s$ of coefficient $\ell_1$ norm at most $S$. For each pair center $Aw(t)-s(t)$ modulo $Q$ and extract its $n$ centered base-$t$ digits, testing the resulting integer expansion. When the genuine chart has $K>4DS$, one has $t-1>2HS$. Consequently its centered residue is literally $H\rho(t)$, and the digits are precisely those of $g=H\rho$. For every trial $|\delta|\le D-1$, $t-\delta>0$, take
\[
     H'=\gcd(t-\delta,g_0,\ldots,g_{n-1}),\qquad
     K'=(t-\delta)/H',\qquad \rho'=g/H'.
\]
Test the bounds, the nonzero entries and the original polynomial-residue identity. A returned chart always suffices for (1). For the genuine shift $H'$ is a multiple of $H$, so $\|\rho'\|_1\le S$. If none succeeds the promise implies $K\le4DS$ in the original chart and the physical ball through $41CD^2S^4$ suffices. The extra search over two short polynomials and the integer shift fits the stated bound.

For the integer cycle, let $C_0=\phi_A(t)+1$, $M=1+A^2$. If $C_0<M$, the minimum cycle energy equals the physical graph minimum. Group all affordable physical words by their integral emissions $x+Ay$, keep the least energy per emission, and exclude the zero key. Otherwise the centered-square formula gives $M/t\le2$, and all cycles through $CC_0$ have ordinary carry energy $O(C)$; enumerate their carries directly. This transfers the bound to cycle multiplicities even when several physical lifts give the same cycle. [Details of the cycle conversion and earlier unphased chart](NEAR_DIVISOR_CYCLE_RETURN.md)

## A balanced example whose two first grades require the offset

Let $n\ge4$, $H\ge32$ be even, $K=H+1$, $t=H(H+1)$, $m=t^{n/2}$, and $i=X^{n/2}$. Take the public positive multiplier $A=(H+1)+Hm$, coming from $G=H(1+i)+1$. The entire theta polynomial of the graph through $3H^2/2$ is
\[
             1+2n z^{H^2+1}+2n z^{H^2+2H+3}.                      \tag{2}
\]
Both sets of words have nonzero $u,v$ in (1).

Use $w=s=1$, $\rho=1+i$. The residue rule gives $v=u+(1+i)r$ for $r\in R$, since $K-1=H$ is even. Put $a=u$ and $b=u+2r$. Then the actual physical vector is
\[
   (x,y)=\big(H(1+i)b/2,\ H(1-i)a/2\big)+(-Xu+r,-r),
          \qquad a\equiv b\bmod 2R .
\]
For $L^2=q(a)+q(b)$ the leading vector has length $HL/\sqrt2$ and the remainder has length at most $\|a\|+\sqrt2\|r\|\le2L$. Thus $L^2\ge4$ has energy at least $4(H/\sqrt2-2)^2>3H^2/2$. The integer $L^2$ is even. At $L^2=2$, the residue condition forces $a$ to be a signed monomial and $b=\pm a$, because the only nonzero squared length below four in $2R$ is absent and equal unit residues have the same power-basis index. The choices $r=0,-a$ give the displayed two energies; $Xa$ is orthogonal to both $a$ and $ia$ since $n\ge4$. Each choice gives $2n$ words, and $v=a$ or $-ia$ is nonzero. This proves (2).

All relative rotations are balanced in the same real planar sense as in the earlier Gaussian example. They have scalar multiplier $d(s_0m+r_0)\bmod Q$, where $d=t^j$, $0\le j<n/2$, and $(s_0,r_0)=(H,H+1)$ or $(H+1,-H)$. Both $s_0$ divide $t$, so $d s_0\mid m$. Suppose $|a|,|b|<m/4$ and $d(s_0m+r_0)a=b+kQ$. Since $1/2\le|r_0|/s_0\le2$, one has $|k|\le d s_0/2$. Then
\[
           b+k-dr_0a=m(ds_0a-km)
\]
is divisible by $mds_0$ and has magnitude strictly below $mds_0$. Therefore $ds_0a=km$ and $b=(r_0m/s_0-1)k$, forcing $k=a=b=0$. Conversely at rotation zero the pair $(m/H,(H+1)m/H-1)$ is primitive. Hence the least squared length of a primitive rational row over all rotations lies between $(Q-1)/16$ and $2(Q-1)$.

An example with a polynomial denominator comes from taking $H$ a positive multiple of $2(2^n+1)$ and replacing $A$ by its reciprocal $A'$ modulo $Q$. In fact $G\bar G=2t+1$. An odd prime dividing $2t+1$ and $Q$ would divide $2^n+1$, hence $H$ by choice, contradicting $2t+1\equiv1$ there. Here $Q$ is odd because $t$ is even. Thus $G(t)$ and $2t+1$ are units and
\[
             A'(1+2t)=H(1-m)+1\bmod Q .
\]
This chart has $w=1+2X$, $\rho=1-i$, $s=1$. Swapping the physical tracks gives the same full theta polynomial and the same balance over reciprocal rotations. In either orientation (2) also counts the nonzero cycle grades through its cutoff after removing the constant term. For $A$ the vertical lattice has first squared length $1+A^2>6H^2$. For $A'$ the modular identity gives $|A'|\ge[H(m-1)-1]/(2t+1)$ for every integer representative, since the numerator is below $Q/2$. Its vertical minimum also exceeds $6H^2$. Two affordable physical lifts of the same emission would have a vertical difference of squared length at most $6H^2$.

There is a strict separation from the unphased near-divisor condition, even if it tests a relative rotation or interchanges the tracks. Suppose an unphased chart $H'\tau(t)$ represents any rotation of either $A$ or $A'$ and $t=H'K'+\delta'$, with $s_1=\|\tau\|_1$ and $d_1=1+|\delta'|$. Its two pure witnesses and (2) imply $H's_1\ge H$ and $(K')^2+(d_1s_1)^2\ge H^2+1$. Take $H$ exponentially large in $n$ and $d_1,s_1$ bounded by fixed powers of $\log n$. Then $K'\ge H/2$ and $H'\le3H$ for large $n$. In the first orientation $H'\tau-X^jG$ is in $(t-X)R$ and has coefficient length at most $3Hs_1+2H+1<t-1$. Thus it vanishes exactly. In the reciprocal orientation apply the same argument to $(1+2X)H'\tau-X^j\bar G$, of length at most $9Hs_1+2H+1<t-1$. Multiplication by $t-X$ expands length by at least $t-1$, justifying both exact equalities. But $\operatorname{content}(X^jG)=\operatorname{content}(X^j\bar G)=1$, forcing $H'=1$, contrary to $H's_1\ge H$. These bounds hold for every $j$, including signed rotations. Thus both reciprocal unit slopes are outside the previous unphased class at these parameter sizes, and the new algorithm still prices their first coefficients in polynomial time.

## Independent physical graph checks

Rational LDL enumeration of the full index-$Q$ graphs, using only $n,t,A$ or its reciprocal, verified both the word-by-word track swap and (2). At $n=4,H=34$, there were eight words at each of 1,157 and 1,227, and no other nonzero words through 1,734. At $n=8,H=514$, there were sixteen words at each of 264,197 and 265,227, and no other nonzero words through 396,294. A degree-four exhaustive search over $\|w\|_1\le3$, $\|s\|_1\le1$, $\delta=0$ recovered 16 charts from the reciprocal input including $w=1+2X$, $s=1$. At $n=4,t=3,A=42$, the nonunit $w(t)=4\bmod82$ left eight candidates through energy four which passed integral division but failed the original congruence. Checking that congruence retained exactly the 25 physical words independently enumerated. [Runnable GP replay](../../../../code/experiments/phased_near_divisor_return.gp)
