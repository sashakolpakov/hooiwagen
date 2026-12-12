# Sparse projective circuits and dense shortest words after ideal division

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(X)\) with \(X=\zeta_{2n}\), and \(R=\mathbb Z[X]\). Write \(q_0\) for the sum of squared power-basis coefficients. The input is a written field ratio \(\rho\in K^\times\), or an equivalent homogeneous equation for its line. The original lattice and squared norm are
\[
       S=\{(g,f)\in R^2:f=\rho g\},\qquad q(g,f)=q_0(g)+q_0(f).
\]
A circuit is a minimally dependent set of ordinary rational columns of the coefficient matrix for the line. Its primitive integer relation gives a pair \((G,F)\) up to simultaneous sign. The following sufficient test takes only the equation and a support budget \(k\). Its cost is \((2+k)^{O(k)}\operatorname{poly}(n,\beta)\), with bounded error in support acquisition and exact verification thereafter.

* Acquire every circuit of size at most \(k\) up to common signed rotation.
* For each pair form the actual ideal \(D=GR+FR\). Search for all its generators of the form \(d=a+X^j\), \(a\in\mathbb Z\), \(0\le j<2n\). The signed rotation of the pair does not change its ideal.
* When such a generator is found, put \(g=G/d,\ f=F/d\), \(h=g\bar g+f\bar f\). If \(2\min_\sigma\sigma(h)>\operatorname{Tr}(h)/n\), return \((X^i g,X^i f)\) for \(0\le i<2n\). These are all original first words. Any passing trial gives the same answer. If every trial fails the test, the procedure reports that it found no certificate.

The previously established [classical binomial pivot](CLASSICAL_BINOMIAL_PIVOT.md) searches for a sparse numerator and an arbitrary rational binomial denominator acting on a supplied word. Here both projective coordinates come from an ordinary circuit of the written equation. The ideal calculation and metric test certify the full saturated field line. [Sparse position charts in characteristic zero](EXACT_SHORTEST_WORD_SEARCH_ON_SPARSE_SUPPORTS_IN_CYCLOTOMIC_TENSOR_SECTIONS.md)

## Acquiring all ordinary circuits

This part works for any fixed number of tracks and any number of written homogeneous rows over \(K\). Clear denominators and form the ordinary integer equation matrix \(M\), with entry magnitudes at most \(H\ge1\). On a rational circuit of size \(l\le k\), the column rank is \(l-1\). The signed maximal minors of \(l-1\) independent rows give a nonzero kernel vector. All its entries are nonzero. Dividing by their integer gcd gives coefficients of magnitude at most \(U=(kH)^k\) by Hadamard. A singleton zero column has primitive coefficient one. Conversely rank \(l-1\) and a kernel generator with all entries nonzero certify a circuit.

Use the two-site support solver linked above with \(p\equiv5\bmod 2n\), \(p>2kHU\). Its bit height still has fixed polynomial dependence on the original input size. Run all support sizes through \(k\), the position-only rank charts, and their isolated-root readout. At the true normalized point of a circuit, choose its actual rank chart in the prefix equations. On any component through it, fix the free coefficient values to the true circuit residues and solve for the pivot coordinates by Cramer's rule. These are regular at the given point and at the generic point of the component. Extrapolation at the generic point and grouping terms by \(u_i^{2n}\) put the group containing the anchor in all residue equations. Its constant root positions and the specialized coefficients give a nonempty subword of the original circuit at the given point. Its original equation entries have absolute value at most \(kHU<p\), hence they vanish in characteristic zero. Any omission would contradict rational support minimality. Therefore every position on this component is constant and the inverse coordinate is unique. The given point is isolated. The original solver prices all failed rank charts as well as singular isolated roots and can be amplified over this portfolio. Use exact rational rank and the primitive kernel test above on every returned physical support.

## Recognizing the generator and the full first orbit

In an integral basis the columns of the two multiplication matrices for \(G,F\) span \(D\). Integer normal forms compute a basis and its norm \(N=[R:D]\). For \(X^j=\pm1\), try both integer roots of \(d^n=N\) if they exist. For the remaining \(j\) put \(e=[\mathbb Q(X^j):\mathbb Q]\). The cyclotomic polynomial of \(X^j\) is \(T^e+1\), with \(e\) even. Consequently
\[
                        N\big((a+X^j)R\big)=(a^e+1)^{n/e}.
\]
For each \(j\) extract the exact \((n/e)\)-th root of \(N\), subtract one, and extract an exact \(e\)-th root, trying both signs when appropriate. Reject failed roots, zero generators and candidates whose principal ideals differ from \(D\). This costs polynomial bit time in the written circuit and \(n\), even when \(a\) is exponentially large. A signed monomial factor in a generator can be discarded because it is a unit preserving all embedding lengths.

For \(z\in K\), integrality of \(z(G,F)\) is equivalent to \(zD\subseteq R\). Thus the exact source is \(D^{-1}(G,F)\). When \(D=dR\) it is exactly \(R(g,f)\). The metric on a multiplier \(w\in R\) is \(\operatorname{Tr}(h w\bar w)/n\). Its roots \(X^i\) give \(\operatorname{Tr}(h)/n\), while every other nonzero multiplier has \(q_0(w)\ge2\). This proves the strict test and all ties. For rational verification, form \(Q=M_g^{t}M_g+M_f^{t}M_f\) using the power-basis multiplication matrices. Its eigenvalues are the embedding values of \(h\), since the normalized evaluation matrix at the roots of \(T^n+1\) is unitary. Test positive definiteness of \(2Q-(\operatorname{tr}Q/n)I\) exactly. The number and heights of all such trials stay in the stated budget.

## A four-term circuit whose first words have linearly many terms

Take any \(n\ge8\), an odd \(u\), \(t=X^u\), a binary integer \(a\ge10\), and \(l=n/4\). Give only the ratio
\[
                   \rho=\frac{t^{l+1}-a^{l+1}}{t^l-a^l}.
\]
The presentation of the ratio can be dense. The preceding algorithm with \(k=4\) finds every first without knowing \(a,u\), the powers in the numerator, or any common ideal generator in advance.

Write \(G=t^l-a^l,\ F=t^{l+1}-a^{l+1}\). For \(G'=c_0+c_1t^l,\ F'=d_0+d_1t^{l+1}\), the equation \(FG'=GF'\) uses the four independent monomials with exponents \(0,l,l+1,2l+1\) in \(t\). They are independent because \(2l+1<n\) and \(t\) is primitive. The coefficient equations give \(c_1=d_1,\ c_0=-a^l c_1,\ d_0=-a^{l+1}c_1\). The four occupied ordinary columns therefore form a circuit, with the displayed primitive relation up to sign and signed power-basis conventions.

Both entries are divisible by \(d=t-a\), and \(F-tG=a^l(t-a)\). At a prime ideal not over \(a\), these facts give \((G,F)_P=dR_P\). A prime over \(a\) sees both \(G\) and \(d\) as units because \(t\) is a unit. Hence \(D=dR\) globally. At every embedding the magnitude of \(d\) lies in \([a-1,a+1]\). The magnitudes of \(G\) and \(F\) lie in \([a^j-1,a^j+1]\) for \(j=l,l+1\), respectively. Thus for the divided squared weight,
\[
      \frac{\max_\sigma \sigma(h)}{\min_\sigma \sigma(h)}
       \le \left(\frac{a+1}{a-1}\right)^2
           \left(\frac{a^l+1}{a^l-1}\right)^2
       \le (11/9)^2(101/99)^2 <2 .
\]
Each divided entry is the geometric polynomial \((t^j-a^j)/(t-a)=\sum_{i=0}^{j-1}t^i a^{j-1-i}\). Their \(2l+1\) occupied ordinary coordinates are distinct within each track, and every first is a common rotation of these entries. Its squared grade is \((a^{2l}+a^{2l+2}-2)/(a^2-1)\). The first words can therefore be dense and have exponentially large numerical grade even at the fixed four-term circuit budget. The certificate uses the actual common ideal and the divided metric. General sparse circuit rows can fail either test.

## Both coefficients of the divisor may be binary

A Gauss reduction in a two-dimensional ideal preimage removes the requirement that one coefficient be a unit. This refinement and the two-parameter geometric family below were independently supplied by the reconstruction reviewer. The earlier [binomial pivot](CLASSICAL_BINOMIAL_PIVOT.md) also uses a planar determinant and primitive-pair argument.

For \(\theta=X^j\notin\mathbb Q\), put \(E=\mathbb Q(\theta)\), \(e=[E:\mathbb Q]\ge2\). Compute the largest positive integer \(v\) for which \(D\subset vR\) as the gcd of all entries of an integer ideal basis in power coordinates. Put \(D_0=v^{-1}D\). If the true generator is \(c'+s'\theta\), then \(v=\gcd(c',s')\), since \(1,\theta\) have distinct power coordinates up to sign and \(R\) is a ring. It suffices to find all primitive possibilities \(d_0=c+s\theta\) with \(D_0=d_0R\). Form the full planar lattice
\[
                \Lambda_j=\{(x,y)\in\mathbb Z^2:x+y\theta\in D_0\}.
\]
List all its Euclidean shortest vectors using planar Gauss reduction, and check \(D=(v(x+y\theta))R\) before applying the divided metric test. Do this for every \(j\); rational \(\theta\) uses the integer-ideal test above.

At the true generator, contraction to \(O_E=\mathbb Z[\theta]\) gives \(D_0\cap E=d_0 O_E\). The quotient \(O_E/d_0 O_E\) has order \(N_0=c^e+s^e\). If \(s\ne0\), then \(\gcd(s,N_0)=1\). Modulo this ideal, \(\theta=-c/s\) is therefore an integer scalar, so the image of \(\mathbb Z\) is the whole quotient. If \(s=0\), primitivity gives \(c=\pm1\) and the quotient is trivial. In both cases \(\det\Lambda_j=N_0\ge c^2+s^2\). A shorter independent vector would have determinant with \((c,s)\) strictly between zero and \(\det\Lambda_j\) in absolute value, impossible for lattice vectors. Primitivity excludes a shorter collinear vector. Hence all eligible pairs are among the at most six planar shortest vectors. This recognition has polynomial bit cost even when both coefficients are large.

For example take any coprime positive integers \(c\ge10s\), retaining \(t,l,n\) from the previous family. Use \(G=(st)^l-c^l,\ F=(st)^{l+1}-c^{l+1}\) for the four-term circuit. Its relation is primitive since \(\gcd(c,s)=1\), and the same four independent monomials show uniqueness of the rational relation. The identity \(F-stG=c^l(st-c)\), together with coprimality at every prime over \(c\), gives \(D=(st-c)R\). The weight ratio bound above now uses \(c/s\) in place of \(a\), so every first is a common rotation after division and still has \(2l+1\) occupied coordinates.

For comparison, the [positive-generator theorem](POSITIVE_GENERATORS_FROM_THE_MEAN_TO_MINIMUM_RATIO.md) already provides a quantum route in the near-flat principal case without a sparse circuit hypothesis. In any unary chart \((I,\alpha)\), a generating word \(z\) gives \(h=\alpha z\bar z\) generating \(\alpha I\bar I\). Its mean-to-minimum bound supplies a list containing \(h\). With metric \(\alpha/h\), \(I=zR\) is isometric to the standard cube through \(z\), and ordinary unit-vector acquisition supplies its generating words. The results here give a classical test for the stated binomial-ideal circuit family, polynomial at fixed support.
