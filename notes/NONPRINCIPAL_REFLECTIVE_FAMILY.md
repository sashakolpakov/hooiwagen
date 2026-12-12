# An ordinarily indecomposable reflective lattice of nonfree cyclotomic rank 90

For every power of two \(n\ge64\), put \(R_n=\mathbb Z[\zeta_{2n}]\). There is an even integral lattice of dimension \(90n\) with a marked \(R_n\)-action, nontrivial Steinitz class, and no nontrivial ordinary orthogonal decomposition. Its squared minimum is **60**, attained by **\(1922n\) signed vectors**. All of these vectors are nonreflecting. Primitive reflecting vectors of squared length **62** span the real space, and 62 is their least squared length.

The construction uses the classical description of reflective lattices by scaled root systems and glue codes. It takes the three copies of the \(A\)-type construction in the earlier example and imposes the glue equation in a single nonprincipal prime quotient of \(R_n\). The choice of quotient determines the Steinitz class. [Scharlau and Blaschke, *Reflective Integral Lattices*](https://doi.org/10.1006/jabr.1996.0155) · [Earlier three-lane glue construction](REFLECTION_SPAN_SVP.md#an-indecomposable-family-with-nonreflecting-minima)

## The prime above 31

Write \(h=n/32\), \(\zeta=\zeta_{2n}\), \(\eta=\zeta^h=\zeta_{64}\), \(R_0=\mathbb Z[\eta]\). Set
\[
 Q_0=(31,\eta^2+3\eta-1),\qquad Q=Q_0R_n.
\]
The conjugate quadratic is \(Y^2-3Y-1\), by replacing a root by its inverse. The existing degree-32 certificate defines these ideals at lines 11–14, checks the prime orbit and norm at lines 32–38, and proves that \(D=Q_0/\bar Q_0\) has ordinary class of order 17. Specifically, lines 17–20 check every proposed principal generator by exact Hermite-normal-form equality. Lines 27–30 verify that \(D^{17}\) is principal and that a power of \(D\) represents the independently certified nonprincipal class \([(193,\eta-94)/(193,\eta-154)]\). These two identities suffice for the order assertion. Since \([D]=[Q_0]/[\bar Q_0]\), the order of \([Q_0]\) is divisible by 17. [Ideal definitions and exact identities](../code/experiments/allocation_signed_cycle.gp#L11) · [Independent ordinary-class proof, lines 123–150](WITTPIC_ALLOCATION.md) · [Underlying certificate](../code/experiments/nonfree_class.py)

There is a single prime above \(Q_0\) in \(R_n\). Indeed, 31 is unramified and its order modulo 64 is two. Since \(v_2(31^2-1)=6\), each further squaring increases the valuation of \(31^{2^j}-1\) by one for \(j\ge1\). Its order modulo \(2n=64h\) is consequently \(2h\). The residue degree over \(Q_0\) is \(h=[\mathbb Q(\zeta):\mathbb Q(\eta)]\), proving the assertion. Also \(N(Q)=Q_0^h\) as a relative ideal norm. A principal \(Q\) would make \(Q_0^h\) principal, impossible since \(h\) is a power of two.

Write \(k_0=R_0/Q_0=\mathbb F_{31^2}\), \(k=R_n/Q=\mathbb F_{31^{2h}}\), and \(t=\zeta\bmod Q\). The element \(t\) has exact order \(2n\), since \(t^n=-1\) and \(2n\) is a power of two. As \(t^h=\eta\bmod Q_0\in k_0\), \(k=k_0(t)\), and \([k:k_0]=h\), the powers \(1,t,\ldots,t^{h-1}\) form a \(k_0\)-basis. Every integral power of \(t\) is a \(k_0^\times\)-multiple of one of these basis elements. In particular \(1+t\) is nonzero and is never a scalar multiple over \(k_0\) of a monomial, since \(h\ge2\).

## The lattice and its module class

Let \(p=31\) and \(A=A_{30}=\{z\in\mathbb Z^{31}:\sum z_i=0\}\) with the ordinary dot product. Every point of \(A^*\) is \(x=z-(u/p)\mathbf1\) for an integer vector \(z\) of coordinate sum \(u\). Its class in \(A^*/A=\mathbb F_p\) is \(u\bmod p\). Take
\[
 F=(A^*\otimes_{\mathbb Z} R_n)^3 .
\]
In each of the three lanes, use the coefficient basis \(1,\zeta,\ldots,\zeta^{n-1}\) and give the \(n\) coefficient blocks mutually orthogonal copies of the pairing \(p(\,\cdot\,,\,\cdot\,)\) on \(A^*\). Take the lanes orthogonal to one another. The resulting integral even pairing on \(F\) restricts to the desired metric: the block pairing for \(x,x'\) is \(p\,z\cdot z'-uu'\), and \(p\sum z_i^2-u^2\) is even. Multiplication by \(\zeta\) acts as a signed cyclic shift, so it is an isometry with \(J^n=-I\).

Let \(a,b,c\in\mathbb F_p[X]/(X^n+1)\) be the three coefficient polynomials of block classes. Define
\[
 L=\ker\bigl(F\longrightarrow k,\quad (a,b,c)\longmapsto
                    a(t)+b(t)+(1+t)c(t)\bigr).
\]
This is an \(R_n\)-linear condition with a surjective map to \(k\). Indeed, \(e_i-\mathbf1/p\), \(1\le i\le30\), form a \(\mathbb Z\)-basis of \(A^*\) with all classes equal to one. The 31st such vector equals minus the sum of the first 30. Consequently in an \(R_n\)-basis of \(F\) the displayed map is a row of 90 entries, whose first entry is one. Lift its entries to \(R_n\) with the first equal to one and use invertible column operations to clear the other entries. The kernel is abstractly \(Q\oplus R_n^{89}\), hence has Steinitz class \([Q]\ne1\). Its abelian dimension is \(90n\).

## The shortest shell

In class \(u\), take its representative \(0\le u<p\). Minimizing the block energy \(p\sum z_i^2-u^2\) at fixed \(\sum z_i=u\) balances the coordinates. Thus the class minimum is \(u(p-u)\). A nonzero class costs at least \(p-1=30\), with equality precisely for \(u=\pm1\). Each such class has \(p=31\) minimizers. In the zero class the shortest nonzero vectors \(e_i-e_j\) have energy \(2p=62\).

The columns of the residue equation, considered over \(\mathbb F_{31}\), are \(t^j,t^j,(1+t)t^j\) at sites \(0\le j<n\) in the three respective lanes. They are all nonzero. A third-lane column cannot be proportional to a first- or second-lane column by the \(k_0\)-basis calculation. Within either monomial family, proportionality at sites \(i,j\) would give \(t^{i-j}\in\mathbb F_{31}^\times\). Its order divides both \(2n\) and 30, hence divides two. Since \(|i-j|<n\), this forces \(i=j\). The weight-two supports are therefore exactly the pairs \(\{a_j,b_j\}\). Their possible nonzero labels are \((u,-u)\) for every \(u\in\mathbb F_{31}^\times\).

A nonzero lattice word with all classes zero costs at least 62. All other nonzero words occupy at least two nonzero classes and cost at least 60. Equality requires a first- and second-lane pair at the same site, opposite labels \(\pm1\), and a minimum representative in each occupied block. Conversely every such choice is legal. The squared minimum and its signed multiplicity are therefore
\[
                      \mu(L)=60,\qquad |S_{\min}(L)|=n\cdot2\cdot31^2=1922n .
\]
The distinction between counting supports and counting minimum words matters when changing primes. For the analogous \(p=193\) quotient with \(\zeta_{64}\mapsto94\in\mathbb F_{193}\), two same-lane columns \(h\) sites apart are proportional by the factor 94. This gives extra weight-two supports. Their cancelling labels cannot both be \(\pm1\). For \(p=31\) the scalar lies in the quadratic residue field \(k_0\), and the argument using \(\mathbb F_{31}^\times\) excludes those extra supports already.

## Reflections and ordinary indecomposability

Placing \(e_i-e_j\) in any one block gives a primitive vector of \(L\), since a proper integral divisor would have a nonintegral difference between two of its physical coordinates. Its reflection transposes coordinates \(i,j\), preserves the block class, and consequently preserves \(L\). These local roots have squared length 62 and span every block. For a shortest word \(x\), a minimum representative in either occupied block has two coordinates differing by one. A local root \(\alpha\) in that block then gives \(|(x,\alpha)|=31\). Hence \(|2(x,\alpha)/q(x)|=31/30\), excluding reflection in the primitive vector \(x\). Evenness now gives 62 as the first reflecting squared length.

In an orthogonal decomposition into two lattice summands, a vector with a nonzero projection to both would cost at least \(2\mu(L)=120\). Every local root therefore lies entirely in one summand. The adjacent simple roots in a block have nonzero consecutive pairings and span that block, so a decomposition would partition the \(3n\) blocks. Their orthogonal projections would preserve \(L\), and the residue code would split across the same partition. Any inclusion-minimal support of a nonzero codeword must then lie within one part: restricting a word that crosses the partition would give a nonzero codeword on a proper subset.

The pair \(\{a_j,b_j\}\) is one such support. Another is \(\{c_j,a_j,a_{j+1}\}\), with \(j+1\) taken cyclically. Its columns satisfy the relation \((1+t)t^j=t^j+t^{j+1}\), with a minus sign on the wrapped first-lane coordinate when \(j=n-1\). No two of the three columns are proportional over \(\mathbb F_{31}\), so the support is minimal. These triples join successive first-lane sites and attach the third lane. The pairs attach the second lane. All blocks must lie in one part. This proves indecomposability even when a proposed decomposition need not respect the cyclotomic action.

Finally the rational gcd of Gram entries is one: it divides 31 from two adjacent roots and 60 from a minimum squared length. For a scaled binary Construction A presentation at squared axis scale \(s\), all pairings are multiples of \(s\) and the lattice contains a doubled axis of squared length \(4s\). Its squared minimum divided by Gram content is therefore at most four. Here that similarity invariant is 60. The family lies outside the binary theorem even as an ordinary similarity class. From a written Gram matrix and the marked isometry, the reflection-span theorem applies at fixed ring rank 90. The family and shell calculations above are deductions from the degree-32 ideal certificate and local lattice geometry. The existing 12-dimensional classical replay tests the earlier \(p=3\) example. [Binary hull theorem](BINARY_HULL_FRAME_RECOVERY.md) · [Reflector acquisition](REFLECTIVE_VECTORS.md) · [Reflection-span SVP](REFLECTION_SPAN_SVP.md) · [Scope of the finite replay](../code/experiments/seven_coroot_protocol.json)
