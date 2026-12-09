# The sharp same-modulus neighbor-ball transfer

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge2\) is a power of two. Write \(\pi=1-X\), \(i=X^{n/2}\), and use the squared Euclidean coefficient norm \(\|x\|^2\) on every track. For an integer \(s\ge1\) set \(h=(1+i)^s\), \(g=2^s\). Then \(hR=\pi^{sn/2}R\), \(h\bar h=g\), and multiplication by \(h\) multiplies every squared norm by exactly \(g\). The systematic graph of a matrix \(H\) on \(d\) tracks at dyadic modulus \(M\) is
\[
 \Gamma_H(M)=\{(x,e)\in R^d\times R^d:e\equiv Hx\pmod M\}.
\]
All balls below contain physical words and use squared radii. Write \(\mu\) for the nonzero squared minimum.

## The open endpoint

Suppose \(h(H_1-H_0)=0\bmod Q\), and write \(b'=\mu(\Gamma_{H_1}(Q))\). Multiplication by \(h\) sends either graph into the other. A neighbor shortest word \(u\) gives the central incumbent \(hu\) of grade \(g b'\). For every central word \(w\) better than this incumbent, \(hw\) belongs to the **open** neighbor ball of grade \(g^2 b'\). Thus one pass through that ball finds the central minimum and one attaining word. Take a shortest nonzero neighbor entry to initialize the incumbent, divide each entry by \(h\), test integrality and central membership, and keep the least nonzero grade. This uses polynomial bit work per actual entry. More generally the open neighbor ball of grade \(gB\) supplies all central words of grade strictly below \(B\).

The incumbent factor \(g\) can be attained. In one track take \(H_1=1,\ H_0=1+Q/h\), where \(Q/h\in R\) and \(Q>2g\). A central word of grade at most \(2g\) has \(\|e-x\|\le2\sqrt g\). Its discrepancy lies in \((Q/h)R\), of minimum length \(Q/\sqrt g\). Hence \(e=x\) and \(x\in hR\); the two minima are \(2g\) and \(2\).

## A reduction below the endpoint

Fix rational \(0<\varepsilon\le1\). Arbitrary rank-\(r\) marked SVP reduces to deciding whether a central graph has minimum **strictly below** \(gb'\), with all the following data available on the reduction's instances.

* Every named alternative has minimum \(b'\) at the same modulus \(Q\). Its entire closed ball through \((g^2-\varepsilon)b'\) has one common public list.
* At every proper dyadic divisor \(M\) of \(Q\), the central graph and each alternative have explicit minima and complete closed balls through \(4-\varepsilon\) times their respective minima.
* Each output graph has marked rank \(2(r+2)\). Two scalar tracks permit the same-modulus swap and the simultaneous proper-level guarantee. The same-modulus assertion alone uses rank \(2(r+1)\) by omitting the persistent track.

For fixed \(s,\varepsilon\) the reduction and its distinct public lists have polynomial bit cost. Alternatives are indexed by an explicitly specified finite matrix group. A literal output of every matrix or a separate copy of its list incurs the cardinality stated below. This strengthens the proper-level reduction and its perturbation analysis by comparing full balls on a family at the **top** modulus. [Proper-level reduction](ALL_PROPER_DYADIC_BALLS.md) · [Perturbed proper levels](PERTURBED_PROPER_DYADIC_BALLS.md)

### Calibrating the two anchors

Use the odd-index coefficient-source reduction. Given \(I\subset R^r\) with odd index \(d_I\), one has a rational field matrix \(P\) with \(x\in I\) iff \(Px\in R^r\) for \(x\in R^r\). In particular \(d_I P\) is integral. It suffices to decide \(\mu(I)\le V\) for binary integer \(V\ge1\). [Odd-index coefficient reduction](../../LAST_BIT_COMPILER_SVP.md) · [Membership rows](../../DYADIC_GRAPH_LIFT.md)

Maintain \(1\le W\le\mu(I)\), initially \(1\). While \(W\le V\), set
\[
 \eta=\frac{\varepsilon}{16g^2},\qquad
 U=\min(V,W+\lfloor\eta W\rfloor),\qquad
 \delta=\min(1/4,\eta W/8).
\]
Choose a large dyadic \(T\) divisible by \(2^{\lceil s/2\rceil+1}\), and \(T>2(U+2)\). For this \(T\) take the greatest positive odd \(D\) satisfying \(g(1+D^2)\le2T^2\), and put \(b'=1+D^2\). Take the even integer \(a\) nearest to \(\sqrt{gb'/(U+\delta)-1}\). Write
\[
 C=rn,\quad K=1+a^2,\quad \Delta=2aC+C^2.
\]
Double \(T\) until the expressions are defined, \(a\ge128(C+1)(U+2)/\delta\), \(\varepsilon b'>1\), and
\[
 gb'\le 2T^2\le(1+\eta)gb',\qquad
 \left|gb'/K-(U+\delta)\right|\le\delta/4,\qquad
 (\Delta/K)(U+2)<\delta/8. \tag{1}
\]
Exact square comparisons implement this choice. The consecutive odd squares at \(D,D+2\) have relative gap \(O(1/D)\), and rounding \(a\) changes \(1+a^2\) by relative \(O(1/a)\). Thus all conditions hold once \(D\gg1/\eta\) and \(a\gg(C+1)(U+2)/\delta\); doubling takes polynomially many bit operations in the input lengths and \(s\).

A source lift of a vector of original grade at most \(U\) costs at most \((K+\Delta)U<gb'\). At grade at least \(U+1\) it costs at least \((K-\Delta)(U+1)>gb'\). Both inequalities follow from (1) and \(\delta\le1/4\). Every nonzero source lift costs at least \(L_*=(K-\Delta)W\). In particular
\[
 \frac{L_*}{gb'}\ \ge\
 \frac{W-\delta/8}{U+5\delta/4}
 \ \ge\ \frac{1-\eta/64}{1+\eta+5\eta/32}
 \ >\ 1-2\eta . \tag{2}
\]
We will use \(gL_*>(g^2-\varepsilon)b'\) and \(L_*>(1-\varepsilon/4)2T^2\). The second follows from \(2T^2\le(1+\eta)gb'\) and \(3\eta<\varepsilon/4\).

### The graphs and the ancestor guard

Choose a dyadic integer
\[
 M_0>4d_I(1+a+C+D)g\lceil\sqrt{b'}\rceil+4T+8,\qquad Q=M_0T .
\]
Round \(QP\) coefficientwise to integers of prescribed parities so the rounded matrix reduces to the identity modulo \(2R\). Denote its error by \(E\); each coefficient of \(E\) has absolute value at most one, so its coefficient operator norm is at most \(C\). Write \(H_{\rm src}=QP+E+aI_r\). For an integral representative of \(A\in GL_r(R/hR)\) set
\[
 {\cal H}_0=\operatorname{diag}(H_{\rm src},\,D+Q/h,\,1+M_0),
 \qquad
 {\cal H}_A=\operatorname{diag}(H_{\rm src}+(Q/h)A,\,D,\,1+M_0).
 \tag{3}
\]
Here \(Q/h\in M_0R\) by the choice of \(T\). Each graph is systematic with slope the identity modulo \(2R\), and \(h({\cal H}_A-{\cal H}_0)=0\bmod Q\).

All graphs reduce identically modulo \(M_0\). Through the guard grade \(g^2b'\), every word at \(M_0\) has the form
\[
 ((x,y,z),((aI_r+E)x,Dy,z)),\qquad x\in I,\quad y,z\in R. \tag{4}
\]
Indeed the source discrepancy divided by \(M_0\) lies in \(TPx+R^r\), with norm at most \((1+a+C)g\sqrt{b'}/M_0<1/d_I\). Its coefficients belong to \(d_I^{-1}\mathbb Z\), forcing it to vanish. Consequently \(TPx\) is integral, and \(Px\) is integral since \(d_I\) is odd. Conversely \((aI_r+E)x\) is integral for \(x\in I\) and gives the stated base congruence. In the scalar tracks the corresponding discrepancies \(e_y-Dy,e_z-z\) are multiples of \(M_0\) of length smaller than \(M_0\); both vanish. Formula (4) applies at all higher levels through the guard, with the additional congruences at the requested level. The exact grade is
\[
 b(x)+b'\|y\|^2+2\|z\|^2,\qquad
 b(x)=\|x\|^2+\|(aI_r+E)x\|^2,\qquad
 |b(x)-K\|x\|^2|\le\Delta\|x\|^2. \tag{5}
\]
The same coefficient multiplication by \(h\) on both arms gives \(b(hx)=g b(x)\).

### Top words and all proper closed lists

At \(Q\), the central conditions on (4) are \(x\in I,\ y\in hR,\ z\in TR\). At every alternative they are \(x\in hI,\ y\in R,\ z\in TR\). Indeed \(Ax=0\bmod h\) implies \(x\in hR^r\), and \(I\cap hR^r=hI\) since \(R^r/I\) has odd order and \(h\bar h\) is dyadic. These conditions are also sufficient by substitution. The central scalar anchors have squared minima \(gb'\) and \(2T^2\), with \(gb'\le2T^2\). By (1) and (5), a strict improvement on \(gb'\) occurs exactly when \(\mu(I)\le U\); then every central shortest word is pure source. Every alternative has minimum \(b'\). By (2) its entire closed ball through \((g^2-\varepsilon)b'\) consists of the words (4) with \(x=0,\ z=Tw\) and
\[
 b'\|y\|^2+2T^2\|w\|^2\le (g^2-\varepsilon)b'. \tag{6}
\]
This top list is identical for every invertible \(A\). Moreover the conditions \(x\in hI,\ y\in R,\ z\in TR\) and the metric in (5) are independent of \(A\) through the **closed** endpoint \(g^2b'\). Thus even there all alternatives have the same physical ball. Its extra source entries beyond (6) can depend on the unknown source minimum.

At \(M=1\) the minimum is one. At dyadic \(2\le M\le M_0\) the persistent scalar block supplies grade two, and reduction modulo two excludes grade one. Enumerate all ambient integral words of grade at most seven, test membership and retain the requested closed cutoff. This includes \(M_0\).

At the remaining proper levels write \(M=M_0k\), \(2\le k\le T/2\) dyadic. The persistent block supplies squared grade \(2k^2\) with \(z\in kR\). Since
\[
 (4-\varepsilon)2k^2\le(1-\varepsilon/4)2T^2<L_*,
\]
every requested word has \(x=0\). This cap also lies below the ancestor guard. The alternative has arbitrary \(y\in R\); centrally one needs \((Q/M)y\in hR\), so
\[
 y\in(1+i)^\alpha R,\qquad \alpha=\max(0,s-2\log_2(Q/M)).
\]
Use \(\alpha=0\) for the alternatives. The proper minimum is \(\min(b'2^\alpha,2k^2)\). For the complete list substitute \(y=(1+i)^\alpha u,\ z=kv\) in (4). The two coefficient grades \(\|u\|^2+\|v\|^2\) sum to at most three at the requested cutoff, giving a polynomial enumeration with exact final grade comparison. These formulas compute the central and every alternative proper list even when their scalar minima differ.

### Family and bit costs

A finite check used \(n=4,\ I=(2-X)R,\ s=2,\ \varepsilon=1/2\) and the two trials \(W=U=4,5\). Membership in \(I\) is evaluation at \(2\bmod17\). Starting at \(T=16\), applying the stated doubling tests and taking the first dyadic \(M_0\) above its guard gave \(Q=2^{78}\) on both trials. Integer congruence and grade checks covered all eight unit masks modulo \(h=2i\), all source words of grade up to \(U+1\), and the anchor pairs in (6). Each closed \(15.5b'\) list contained 15,785 anchor words including zero. At grade strictly below \(16b'\) the two trials had respectively zero and eight pure source words; the corresponding central strict comparisons were false and true.

There are exactly
\[
 |GL_r(R/hR)|=2^{r^2(sn/2-1)}\prod_{j=0}^{r-1}(2^r-2^j)
\]
different alternatives. The ring \(R/hR\) is local of length \(sn/2\), with residue field \(\mathbf F_2\). All lifts of an invertible residue matrix are invertible, each residue entry has \(2^{sn/2-1}\) lifts, and multiplication by \(Q/h\) distinguishes their matrices modulo \(Q\). The swapped scalar track distinguishes each from the center. A named alternative takes polynomial matrix and bit work to construct or check. The formulas (3), (6) and the proper lists supply the family implicitly; explicitly writing every matrix costs at least its cardinality.

For a negative trial update \(W=U+1\). This gives at most \(O(1+\eta^{-1}\log(V+2))\) trials, also trivially at most \(V\). Use a basis incumbent and binary search for the original value, and the invariant search-to-value reduction when a physical shortest vector is required. The written bit sizes of \(Q,M_0,a,D,T\) are polynomial in the source bit length, \(s\) and \(\log(1/\varepsilon)\). A trial has \(O(\log Q)\) proper levels; generating all their distinct lists has polynomial bit cost. In (6) the total coefficient grade is at most \(g^2\), giving \((O(n))^{O(g^2)}\) trials including the rejected candidates. At variable \(s\), \(4^s=O(\log n)\) and fixed \(\varepsilon\) fit the strict \(\exp(O(\log^2 n))\) overhead at fixed rank. At any specified precision the preceding explicit trial and enumeration bounds apply. The condition \(\varepsilon b'>1\) keeps the two integer cutoffs separated; at smaller absolute margins the closed neighbor list can coincide with the open endpoint list. The result gives a source-equivalent decision below that endpoint and an exact transfer at the endpoint. The unrestricted complexity classification remains open. [Invariant search-to-value](../../INVARIANT_SEARCH_TO_VALUE.md)
