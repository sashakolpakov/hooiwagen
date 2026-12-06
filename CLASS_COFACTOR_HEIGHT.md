# A height bound for relations among norm allocations

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), ring of integers \(R\), and maximal real field \(M\). Write \(I\) for a fractional \(R\)-ideal and \(h\in M\) for a prescribed totally positive value of \(x\bar x\) on \(I\). For candidates assume \(D=(h)/(I\bar I)\) is integral. Define \(X=\sqrt{N_KD}\). For any solution it equals \([I:xR]\). All logarithms below are natural.

**The bound.** Choose one prime \(P_i\) from each nonfixed conjugate pair in \(D\). Put \(g_i=[P_i/\bar P_i]\), \(w_i=\log N_KP_i\), and \(e_i=v_{P_i}(D)\). Every nonzero integer relation \(\sum_i z_i g_i=0\) satisfies
\[
             \sum_i |z_i|w_i\ \ge\ c n,\qquad
             c=\frac{\log(7/2)}8.
\]
In particular, two different feasible allocations at a prescribed value must differ on primes of this total weighted size, counting changes of valuations with multiplicity. The argument allows several distinct conjugate pairs over the same rational prime.

## Clearing the Frobenius difference

Let \(A=\prod_i(P_i/\bar P_i)^{z_i}\). The relation makes \(A\) principal and \(A\bar A=R\). A generator \(u\) has \(u\bar u\) a totally positive real unit. Every such unit of \(M\) is a real unit square, so \(A\) has a generator \(b\) with \(b\bar b=1\). The nonzero vector \(z\) gives \(A\ne R\), so \(b\) has infinite multiplicative order. Its denominator ideal \(E=\prod_{\mathfrak p}\mathfrak p^{\max(0,-v_{\mathfrak p}(b))}\) satisfies \(\log N_KE=\sum_i|z_i|w_i\). [Real unit signature proof](PRESCRIBED_NORM_HARDNESS.md#polynomial-advice-for-the-primes-and-positive-generators)

For any odd prime \(p\), the automorphism \(\sigma_p(\zeta)=\zeta^p\) is Frobenius at every prime above \(p\). The element \(b^p-\sigma_p(b)\) is nonzero, since iterating a hypothetical equality through the order of \(\sigma_p\) would give a torsion element. The integral ideal
\[
                     (b^p-\sigma_p(b))E^p\sigma_p(E)
\]
is contained in \(pR\). Indeed the displayed factors clear both denominators. Above \(p\), if \(b\) is integral locally, its reduction obeys the Frobenius congruence. Otherwise write \(v_{\mathfrak p}(b)=-t<0\). Since \(\sigma_p\) fixes \(\mathfrak p\), the difference has valuation \(-pt\), and clearing denominators leaves valuation \(t\ge1\). The rational prime \(p\) is unramified. At every complex embedding the difference has absolute value at most two. Taking norms gives
\[
                       p^n \le 2^n (N_KE)^{p+1}.
\]
The choice \(p=7\) proves the bound. This is the unramified Frobenius height argument specialized to the norm-one elements and their exact denominator ideals. [Amoroso and Dvornicich, *A lower bound for the height in abelian extensions*](https://doi.org/10.1006/jnth.1999.2451)

## How many independent changes fit under the cofactor cap

More generally, let \(z^{(a)}\ne0\) be any collection of class relations. For nonnegative real weights \(\lambda_a\) with \(\sum_a\lambda_a|z^{(a)}_i|\le e_i\) at each prime, summing the bound gives
\[
       cn\sum_a\lambda_a
          \ \le\ \sum_i e_i w_i
          \ \le\ \log X .
\]
The last inequality drops the nonnegative contributions from conjugation-fixed primes. In a squarefree instance, \(L\) disjoint pairs of identical charges yield \(L\) disjoint relations of the form \((1,-1)\), and hence cost at least \(cnL\). Three equal charges on three different primes give three such relations. Giving each weight \(1/2\) charges their total weight by at least \(3cn/2\).

This has two consequences for the [advised reduction from positive exact-one-in-three SAT](PRESCRIBED_NORM_HARDNESS.md).

- For \(m\) disjoint clauses, the three variable slots of each clause have the same charge. Consequently \(\log X\ge 3cnm/2\), irrespective of the choice of advice primes or the degree assigned to \(m\). Any polynomial-degree choice fails the natural \(O(n\log n)\) promise on this family.
- In the stated occurrence-copying transformation, let \(t_v\) count occurrences of the original variable \(v\). Each of the \(L=\sum_{v:t_v>0}(t_v-1)\) links has two fresh auxiliaries of exactly the same occurrence type. The links give pairwise disjoint relations, so \(\log X\ge cnL\). On every output of this transformation satisfying \(\log X=O(n\log n)\), at most \(L=O(\log n)\) original variables occur more than once. Enumerate their Boolean values. The remaining variables occur once and can be assigned clause by clause. For polynomial degree this decides the promised **source instances** in polynomial time.

The second conclusion uses the specified copying gadget. Starting directly from a different bounded-occurrence problem can avoid its auxiliary pairs. The height bound controls the total weight of relations that can be fitted together under the coordinate budgets. Long, overlapping relations may still encode difficult allocation choices.

There is also a positive range extension of the hardness implication. For each fixed \(\varepsilon>0\), use a dyadic degree \(n\) of order \(m^{\max(1,2/\varepsilon)}\) in the prime-table construction. Its output and advice remain polynomial in the source length. The unconditional bound \(\log X=O(mn\log(nm))\) now gives \(\log X=O(n^{1+\varepsilon})\). Thus the nonuniform NP-hardness holds for **each fixed polynomial slack** above the linear exponent.

## A fixed norm and a variable ideal

The same allocation equation can be realized with \(h=1\) for every input. Let the used slots \(i\) include the variables and the dummy \(*\) of the advised reduction. Retain their oriented primes with charges \(g_i=[P_i/\bar P_i]\). Each clause has three distinct variables, so \(\sum_i g_i=4g_*\). Set
\[
                J=(\bar P_*/P_*)^2,\qquad
                I=J\prod_i\bar P_i^{-1}.
\]
These fractional ideals have polynomial-bit presentations from the advised roots modulo the split primes. A word \(x\in I\) with \(x\bar x=1\) has an ideal of exactly the form
\[
                  (x)=J\prod_i(P_i/\bar P_i)^{a_i},
                         \qquad a_i\in\{0,1\}.
\]
Indeed subtract the valuations of \(J\) at each pair. Membership permits a valuation at least zero on the chosen side and at least \(-1\) on the conjugate side. They must be opposites. At every other prime both the membership and norm conditions force zero. Conversely each principal allocation displayed here has a generator of absolute square one by the real-unit argument. Its class equation is \(\sum_i a_i g_i=2g_*\). Substituting \(2a_i-1\) recovers the signed exact-one equation. Thus deciding whether the explicitly presented \(I\) contains a subideal \(xR\) isometric to \(R\) by scalar multiplication is NP-hard under the same polynomial-advice reductions, even for the single prescribed scalar \(1\). Every represented \(xR\) has index \(X=\prod_i N_KP_i\). Clearing a common integer denominator \(s\) gives the equivalent question on the integral ideal \(sI\) at the rational square \(s^2\).

There is a metric-independent necessary condition for any such word to be shortest. For a positive invariant metric \(q_\alpha(x)=d^{-1}\sum_\tau\alpha_\tau |\tau x|^2\), \(d=n/2\), its determinant scale on \(I\) is \(N_K(I)^{2/n}(\prod_\tau\alpha_\tau)^{1/d}\). AM–GM and the real dimension-\(n\) Hermite bound therefore imply
\[
                 [I:xR]^{2/n}\le\gamma_n\le n
                     \qquad (x\text{ shortest}).
\]
The last bound follows by applying Minkowski to a cube. In particular the disjoint-clause outputs with \(m/\log n\to\infty\) have norm-one words, and every choice of invariant metric gives some word of strictly smaller length. The obstruction persists even though the prescribed scalar equals \(1\) and \(1\notin I\), as is seen at \(\bar P_*\).

In degree \(32\), the four primes in the previous note give six principal allocations and 384 norm-one words in this fractional ideal, with \(X=12850279873\). A separate lattice search produces a word of squared coefficient length \(7823066480/12850279873<1\). The following PARI/GP calculation can be run after the [degree-32 fixture](PRESCRIBED_NORM_HARDNESS.md#a-degree-32-instance). It checks the short word by exact multiplication and ideal membership.

~~~gp
fixedone()={
  my(pos=vector(4,i,P(slots[i][1],slots[i][2])),neg=vector(4,i,P(slots[i][1],lift(Mod(slots[i][2],slots[i][1])^-1))));
  my(J=idealpow(B,idealdiv(B,neg[4],pos[4]),2),F=J,X0=prod(i=1,4,slots[i][1]),words=[],cnt=0);
  for(i=1,4,F=idealdiv(B,F,neg[i])); if(idealnorm(B,F)!=1/X0,error("index"));
  for(mask=0,15,my(A=J);
    for(i=1,4,if(bittest(mask,i-1),A=idealmul(B,A,idealdiv(B,pos[i],neg[i]))));
    my(c=bnfisprincipal(B,A,0));if((c==0*c)!=(hammingweight(mask)==2),error("class"));
    if(c==0*c,my(b=gen(A),r=nfroots(B,x^2-1/(b*star(b))),w=b*r[1]);
      if(w*star(w)!=1||idealhnf(B,w)!=A||idealadd(B,F,A)!=F,error("word"));
      words=setunion(words,Set(vector(64,k,lift(w*z^(k-1)))));cnt++));
  my(C=matconcat(vector(32,k,Vecrev(lift(nfbasistoalg(B,F[,k])),32)~)),s=denominator(C),T=C*s);
  T=T*qflll(T);my(v=T*qfminim(T~*T,,,2)[3][,1]/s,w=sum(k=1,32,v[k]*z^(k-1)),Q=v~*v);
  if(cnt!=6||#words!=384||idealadd(B,F,idealhnf(B,w))!=F||polcoef(lift(w*star(w)),0)!=Q||Q>=1,error("shorter word"));
  print([X0,cnt,#words,Q]);
};
fixedone();
~~~
