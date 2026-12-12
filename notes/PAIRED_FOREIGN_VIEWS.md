# Constructing native vectors from two views of one physical trial

Let \(K=\mathbf Q(X)\) be the dyadic cyclotomic field of degree \(n\), let \(F=\mathbf Q(Y)\), \(Y=X^{n/d}\), have degree \(d\), and use the ordinary coefficient squared norm \(q\) on each field. Let \(P=(p,X-\omega)\) be the prescribed split prime and \(Q=P\cap O_F\), with \(\theta=\omega^{n/d}\bmod p\). In particular \(NQ=p\). Write \(z=\sum_i X^i z_i(Y)\) in physical lanes.

The input to this selector also specifies a source generating simultaneous integral views \(u(y),v(y)\) of the same record and an integer \(s\) satisfying
\[
                v(y)-s u(y)\in P^H\quad\text{on every source record}.
\]
Here \(H\ge1\) and \(p\nmid s\). The relation can be certified by construction, for example using two congruent linear maps on the trial coordinates. Only the ratio is supplied. The individual syndromes can take arbitrarily many values. Assume \(q(u),q(v)\le R\) and seek an original native word of squared length at most \(B\). The claim about capturing a target concerns a record with \(u\notin P\), for which both views are foreign. Every output of the selector is native, including on any other records admitted by the source.

## An acquired coefficient line

Suppose \(f\in P\setminus\{0\}\) is affordable and belongs to \(Fu+Fv\), where \(u,v\) are independent over \(F\). Take two lane indices on which these views give an invertible minor, with determinant \(D\in O_F\setminus\{0\}\). On those two indices take \(A=\det(f,v)\) and \(C=\det(u,f)\) with the same row order. Then
\[
               D f=A u+C v,\qquad
               q_F(A),q_F(C)\le 4dBR,\qquad q_F(D)\le4dR^2 .
\]
The first equality holds on every lane by linear dependence. The bounds follow from \(q_F(ab)\le d q_F(a)q_F(b)\) and the triangle inequality. The pair \((A,C)\) is nonzero. At the specified prime it satisfies \(A+sC\in Q\) because \(u\) is a local unit. Enumerate all nonzero integral pairs satisfying this one check and the displayed caps. The enumeration uses only the public ratio, with at most \((1+2\lfloor\sqrt{4dBR}\rfloor)^{2d}\) pairs before the modular check. There is no scan of \(p\) possible foreign labels.

For two such pairs, the determinant belongs to \(Q\). Each coefficient polynomial has absolute value at each conjugate at most \(2d\sqrt{BR}\), so the norm of their determinant is at most \((8d^2BR)^d\). If
\[
                             p>(8d^2BR)^d,
\]
all enumerated pairs lie on a single \(F\)-line. This range also implies that a nonzero numerator cannot vanish at \(Q\), and that every nonzero \(D\) above is a \(Q\)-unit, using \(|N_F D|\le (2\sqrt d R)^d\) and \(B,R\ge1\). Both recovered coefficients are nonzero at the specified prime. The test supplies the line before any trial has been chosen. At a smaller prime several lines may be acquired; all enumerated pairs can be tested, preserving their separate local divisibility certificates.

If the two foreign views are dependent and \(f\) is in their span, \(f_i u=u_i f\) at all lanes. Evaluation at \(P\) puts every \(f_i\) in \(Q\). Thus a nonzero such \(f\) requires \(p\le B^{d/2}\). This settles the dependent case in the large-prime regime. No completeness claim for dependent foreign views at smaller primes is needed for the construction.

## Saturation at the specified place

For an acquired pair form \(w=A u+C v\). Let \(j\ge0\) be any certified pole allowance such that
\[
      j+1\le \min\big(v_Q(A+sC),\ H+v_Q(C)\big).
\]
Use infinite valuation for zero. Then \(w\in P^{j+1}\) for every record. This follows by writing \(w=(A+sC)u+C(v-su)\). In particular \(j=0\) is always available. For a nonzero attained \(w\), let \(I=\sum_i (w_i)\) in \(O_F\). The exact lattice of scalar outputs certified by this allowance is
\[
              \{ b w: b\in I^{-1},\ v_Q(b)\ge-j\}.
\]
The first condition gives global integrality; the second enforces the original native check using the public lower bound on \(v_P(w)\). Since \(p\) splits completely, local valuations agree on scalars from \(F\). Other primes over \(p\) need no extra guard. Compute the fractional ideal of allowed multipliers by raising the \(Q\)-exponent of \(I^{-1}\) to at least \(-j\), leaving every other exponent alone. An HNF implementation can strip powers of the known ideal \(Q\) using ideal quotients. Cap \(j\) at \(v_Q(I)\) when evaluating a state. This also avoids an infinite loop for an identically zero local relation. Skip records with \(w=0\).

For the Cramer pair, if \(H\ge v_Q(D)+1\), the public condition holds at \(j=v_Q(D)\). Indeed \(D f\in P^{v_Q(D)+1}\), and \(u\) is a \(P\)-unit at the witnessing record. Therefore \(1/D\) is permitted and the line contains \(f\), including when the numerator pair has a common factor at \(Q\). In the large-prime range, one digit suffices. More generally, before testing any record, \(1+\lfloor\log_p((2\sqrt d R)^d)\rfloor\) digits suffice for every possible nonzero pivot. With less precision the same proof covers any record with a pivot meeting the stated bound. Scanning the unreduced bounded pairs retains their local certificates. No generator of an arbitrary ideal of \(F\) is needed.

## Paying for the trial and the output

For each acquired pair, a source may be presented as a layered acyclic graph whose paths emit the joint physical lanes \((u_i,v_i)\). Every allowed path must respect the source relation. At each source vertex retain the attained lower-field ideal and relative Gram,
\[
       I\longleftarrow I+(w_i),\qquad T\longleftarrow T+w_i\bar w_i .
\]
Keep one actual predecessor per state. The final metric on the scalar ideal is \(b\mapsto \operatorname{Tr}_{F/\mathbf Q}(b\bar b T)/d\). Apply exact SVP in dimension \(d\), then multiply its optimizer by the representative's \(w\). Every record with this state gives the same scalar lattice and metric and every associated output is native. Thus one representative suffices even when the source contains no native trial.

Write \(E=16d^2 B R^2\), an upper bound for \(q_K(w)\) by the multiplication and triangle inequalities. Each partial \(T\) has all its coefficients bounded by \(E\). Each nonzero partial \(I\) divides the principal ideal of an affordable nonzero lane, so \(NI\le E^{d/2}\). Counting ideals by the Dedekind zeta series at two gives at most \(E^d\zeta(2)^d\) such ideals. The extra states per source vertex, including the zero prefix, hence number at most \((1+2\lfloor E\rfloor)^d(1+E^d\zeta(2)^d)\). Multiply by the acquired-pair count, the number of edges in the source presentation, polynomial bit arithmetic, and \(2^{\mathrm{poly}(d)}\) for the terminal exact optimization. A local map that can emit joint lanes with \(b\) live trial digits increases the presentation by at most its digit alphabet size to the power \(b\), counting the initially held digits on a cycle. An explicitly listed family of input trials can instead be evaluated literally and aggregated by its attained states, with bit cost for the actual output rather than the numerical upper bound \(E\). These are quasipolynomial costs for polylogarithmic \(d,b\), polynomial energies and an affordably acquired source. Pricing that source is part of the requirement.

If a shortest original word is in one witnessed foreign trial plane satisfying the independence and precision conditions, this procedure returns a shortest original word by minimizing across the states. Without that occurrence it returns the shortest word among the certified output lines it actually prices. A blind acquisition of an appropriate pair of physical maps on every input remains open.

## Finite native checks

The replay chooses two different nonminimum native words \(g,h\) from explicit grades and uses the entire punctured physical trial ball \(q(y)\le3\). Write \(y_e,y_o\) for the words supported on even and odd positions and define \(u=y,\ v=y+g y_e+h y_o\). The public ratio is one. At coefficient cost two the blind check produces all four Gaussian-unit multiples of \((-1,1)\). The first resulting direction is \(w=g y_e+h y_o\). In the three inputs below each individual family \(g y\) and \(h y\) misses every global minimum even after Gaussian saturation at every trial. Independent physical enumeration checks this by projective incidence. The joint direction attains the global minimum on each input. These examples exercise the small-prime branch and the first enumerated coefficient layer. They do not assume the asymptotic uniqueness bound.

| \(n,p,\omega\) | Single-view minima | Paired minimum | Attained joint states at 576 trials | Original shortest words |
|---|---:|---:|---:|---:|
| 8, 193, 64 | 6 and 7 | 5 | 35 | 16 |
| 8, 337, 191 | 9 and 7 | 6 | 27 | 16 |
| 8, 97, 8 | 7 and 7 | 4 | 27 | 16 |

At 337 the references are the first two signed-rotation representatives in lexicographic order at grade nine. The other chosen grades and representative indices were selected during exploration and are recorded in the script. No minimizing word or matched trial enters the selector. The code independently exhausts the original physical ball through each reported minimum. A higher-precision control replaces \(v\) by \(u+p^2(v-u)\). The resulting public relation holds modulo \(P^3\). Allowing poles of orders one and two yields respectively \(p\mu\) and \(\mu\) on the same output family; the other Gaussian prime above \(p\) remains available for cancellation in both runs. A separate coefficient test at 65537 recovers a nonrational Gaussian slope from all cost-20 pairs and the residue ratio alone. [Dependency-free replay](../code/experiments/paired_foreign_views.py)

## A simultaneous path calculation at arbitrary view height

A written layered acyclic source admits a second algorithm whose cost depends only logarithmically on the height of its emitted values. An edge at layer \(i\) carries the **two lanes of the same trial at that position**, \((u_i,v_i)\in O_F^2\). Each complete path emits two views satisfying the public relation modulo \(P^H\). Let \(S\) count the written vertices and edges, and let \(L\) bound the bit height of their labels and the precision data. No bound on the energies of the emitted views is required. Constructing this graph, and proving the public relation when it is not given by construction, remain input costs.

Make the alphabet \(\mathcal D=\{h\in O_F:q_F(h)\le B\}\), with \(|\mathcal D|\le(2\lfloor\sqrt B\rfloor+1)^d\). For each pair of source edges \((u,v),(a,b)\) with \(D=ub-va\ne0\), and for each \(h,k\in\mathcal D\), obtain the **exact** multipliers
\[
                \alpha=(hb-vk)/D,\qquad \beta=(uk-ha)/D .
\]
For each single edge with \(u\ne0\) also test \((\alpha,\beta)=(h/u,0)\). Skip zero denominators. Retain the settings satisfying
\[
       v_Q(\alpha+s\beta)\ge1,\qquad H+v_Q(\beta)\ge1.
\]
Infinite valuations at zero are allowed. These two tests are over the one specified lower prime. They allow nonintegral individual multipliers. Clear denominators exactly for the leading sum before testing its valuation.

At one retained setting give an edge the physical digit \(z=\alpha u_i+\beta v_i\). Delete that edge if any coefficient of \(z\) in the integral power basis is nonintegral. Give each other edge cost \(q_F(z)\) and compute the shortest complete path, with one bit enforcing at least one nonzero emitted digit. Its output is globally integral. At the native place it equals \((\alpha+s\beta)u+\beta(v-su)\), of valuation at least one. These checks certify even paths avoiding the interpolating edges. It is therefore unnecessary to test whether those edges co-occur before pricing a setting. Reverse shortest-path distances give exact remaining costs for each state and its nonzero bit. A live prefix is excluded as soon as its spent cost plus the applicable distance exceeds \(B\).

For completeness on an independent foreign witnessing path, write its affordable target as \(f=\alpha u+\beta v\). Two lanes on that very path determine these multipliers and have target digits in \(\mathcal D\). If \(H+v_Q(\beta)\ge1\), the native relation on \(f\) forces the first valuation test because \(u\) is a local unit. A sufficient criterion is \(H\ge1+v_Q(D)\) for one invertible lane pivot on that path. On a dependent foreign path use \(f=\alpha u\). Any nonzero \(u_i\) recovers \(\alpha=f_i/u_i\), and foreignness forces \(v_Q(\alpha)\ge1\). This covers that case at every precision. All surviving settings produce genuine native words; empty outcomes exclude all targets in the stated coverage class.

There are at most \(S^2|\mathcal D|^2+S|\mathcal D|\) settings. Pricing each takes \(O(S)\) field operations, local tests and a physical backpointer pass, each costing \(\operatorname{poly}(n,L,\log p,\log(2+B),H)\) bits with the precision written out. Thus even exponentially large view energies introduce no numerical state factor. The argument depends on shared path identity and aligned, explicit lane labels. A compact circuit which emits a large family of different lane pairs on a single unexpanded edge does not establish the same bound.

At \(n=8,p=257,\omega=2\) the regression uses a width-two binary source with 25 edges. Write \(y_0=1,y_7=0\), let the other six digits be bits, put \(L_0=2^{160}p^2,\ s=2^{149}+1\), and emit
\[
                  u=y,\qquad v=sy+L_0(2-X)y.
\]
All 64 trials are foreign by their binary evaluation. The relation holds modulo \(P^3\). Through \(B=5\), two-edge interpolation tries 37 distinct settings before the local tests. Giving the algorithm two digits of public ratio precision returns an empty certified family. Three digits return the actual minimum five, using the 177-bit scale at its written height. At the exhibited setting the prefix \(y_0=y_1=1\) has spent the entire budget five. Reverse pricing gives a remaining cost of one and discards it. The replay independently checks the native output and rules out smaller words in the original ball. This is a constructed large-height regression; it certifies the cost and local arithmetic without an assumption on the survival fraction of general native prefixes.

A pathwise row calculation can recover the slope and unknown state potentials directly from the input edge labels when the defects along one suitable path admit a bounded representation. [Acquiring the relation before the word](SECTION_SYNDROME_SLOPES.md)
