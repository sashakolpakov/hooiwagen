# Compatibility at an orthogonal half-degree split

Put $n=2m$, where $m\ge2$ is a power of two. Let $X$ have order $2n$, $Y=X^2$, $F=\mathbb Q(Y)$ and $S=\mathbb Z[Y]$. Fix $p$ prime and $\omega\in\mathbb F_p$ of order $2n$. Write $\theta=\omega^2$ and $\mathfrak q=(p,Y-\theta)\subset S$. In the coefficient splitting $x=u+Xv$, the native lattice is
$$
 L=\{(u,v)\in S^2:u(\theta)+\omega v(\theta)=0\}.
$$
It has index $p$ in $S^2$, and the coefficient energy is $m^{-1}\operatorname{Tr}(u\bar u+v\bar v)$.

For two complementary orthogonal $F$-linear coordinates, independently rescaling their values does not change the additive gluing index. After such scalings their matrix has the form
$$
 A=\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix},\qquad
 h=a\bar a+b\bar b,\qquad D=aS+bS .
$$
Indeed rational trace orthogonality of two $F$-lines forces their Hermitian product to vanish, by varying the scalar in one line and using nondegeneracy of the trace. The displayed second row spans the orthogonal complement of the first. In the new coordinates the energy is the orthogonal sum with weight $1/h$ on both axes.

Let $J_1,J_2$ be the actual projections of $AL$, and let $d_1=[D:J_1]$, $d_2=[\bar D:J_2]$. The projections of $AS^2$ are $D,\bar D$, respectively. Each $d_i$ is one or $p$, since each quotient is an $S$-linear image of $S^2/L\simeq S/\mathfrak q$. Put
$$
 C=(h)/(D\bar D),\qquad
 \Delta=[J_1\oplus J_2:AL]=\frac{p\,NC}{d_1d_2}.
$$
The ideal $C$ is integral since $h\in D\bar D$. The index formula follows by taking covolumes, using $\det_F A=h$ and $N\bar D=ND$. It applies to fractional ideals, with their positive rational norms. Clearing a common denominator of $a,b$ multiplies $h$ by $c\bar c$ and $D$ by $(c)$, leaving $C$ unchanged. No principal generator of $D$ is required.

* When neither projection absorbs $p$, $\Delta=p\,NC\ge p$.
* When exactly one absorbs $p$, $\Delta=NC$. A coordinate axis gives $d_1=d_2=1$ since either source coordinate lifts freely, so this case requires $ab\ne0$. Embeddingwise AM–GM gives
  $$|N_Fh|\ge 2^m |N_Fa|\,|N_Fb|\ge 2^m(ND)^2.$$
  The second inequality follows from $(a),(b)\subseteq D$. Thus $\Delta\ge2^m$.
* When both absorb $p$, localize at $\mathfrak q$ and divide each row by a local generator of its entry ideal, respectively $D$ and $\bar D$. Each normalized row is nonzero modulo $\mathfrak q$ and vanishes on the native line, hence both are proportional to $(1,\omega)$ there. Their determinant vanishes, which means $\mathfrak q\mid C$. Since $C=\bar C$, also $\bar{\mathfrak q}\mid C$. These primes are distinct since $\theta$ has order $2m\ge4$. Thus $p^2\mid NC$ and $p\mid\Delta$. More precisely the obstruction at $\bar{\mathfrak q}$ survives in the gluing quotient. At this prime $L=S^2$ locally and the projection ideals are unchanged, while the locally normalized determinant is still nonunit.

Consequently for $p\le2^m$ the minimum possible gluing index over **all** such orthogonal charts is exactly $p$, attained by the original axes. This includes the native interval $2^{n/4}\le p<2^{1+n/4}$. An exact additive congruence on the product of the full projection ideals therefore has image of order at least $p$. An algorithm can still operate on the congruence implicitly. For $p>2^m$ the one-absorbed case only gives the stated $2^m$ bound. The conjugate-prime argument excludes $m=1$.

### Strict penalty for a mixed chart in the native interval

In the both-absorbed case the local units $r=b/a$ and $\bar r$ satisfy $r=\omega$ and $\bar r=-\omega^{-1}$ in the residue field at $\mathfrak q$. In particular $r\bar r\ne1$ in $F$, since $p$ is odd. Hence $t=a\bar a-b\bar b$ is nonzero, with $(t)/(D\bar D)$ an integral ideal. At each embedding
$$
 h^2=4|a|^2|b|^2+t^2 .
$$
The geometric mean of sums of nonnegative coordinates is at least the sum of their geometric means, by Hölder. Taking geometric means over the $m$ embeddings and dividing by $(ND)^{4/m}$ gives
$$
 (NC)^{2/m}
 \ge 4\left(\frac{|N_Fa|\,|N_Fb|}{(ND)^2}\right)^{2/m}
      +\left(\frac{|N_Ft|}{(ND)^2}\right)^{2/m}
 \ge 5.
$$
Thus $\Delta/p\ge5^{m/2}/p^2>(\sqrt5/2)^m/4$ in the stated native interval. With one absorbed projection the ratio is at least $2^m/p>2^{m/2-1}$, and with neither absorbed a mixed row gives ratio at least $2^m$. Every genuinely mixed orthogonal chart incurs an exponential relative increase for sufficiently large $m$. These bounds concern the full gluing index.

### Affordable labels when one projection remains full

Suppose $\mu(L)>n/64$ and at least one $d_i=1$. In that projection ideal, choose a nonzero projected coefficient unit $w$ of energy at most one. In a mixed row, the two choices have energies summing to one under the weight $1/h$, so the smaller costs at most $1/2$. On a coordinate axis the nonzero choice costs one. The elements $wY^j$, $0\le j<m$, are rationally independent and have the same energy. For each subset of $k=\lfloor m/1024\rfloor$ sites, a uniformly signed sum has mean energy $kq(w)\le m/1024$ by cancellation of cross terms. At least half the signs have energy strictly less than $\mu(L)/4$, since $\mu(L)/4>m/128$. The comparison holds also in the axis case.

These points on that axis, with zero opposite coordinate, represent distinct classes modulo $AL$. If two had the same class, their nonzero difference would be an original lattice word of norm strictly smaller than $\sqrt{\mu(L)}$, by the triangle inequality. Distinct supports and signs give distinct points by independence. For $m$ large this gives at least $2^{k-1}\binom{m}{k}=\exp(\Omega(m))$ different affordable labels. The bound counts individual child candidates at the true minimum scale. Finding a compatible sibling of low energy is a separate operation. When both projections absorb $p$, only the index result above is being claimed.

The sibling replay checks integral HNF projection indices, the conjugate residue obstruction in the two-absorbed case, and a signed family of affordable labels on the degree-32 native instance $(32,257,81)$. All examples use the original coefficient norm. [Index replay](../code/experiments/orthogonal_conductor_index.py)
