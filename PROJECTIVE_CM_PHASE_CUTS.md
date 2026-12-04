# Two induced conjugations select a conductor line

At one edge of the conductor tower write a word as \(x=(a,b)\in F^2\), where \(F=\mathbb Q(Y)\), \(Y=\zeta_{2m}\), \(m\ge2\) is a power of two, and \(S=\mathbb Z[Y]\). The rank-two \(S\)-lattice \(M\) and its positive, scalar-invariant metric are given. Two conjugations can identify the \(F\)-line of a shortest word even when neither acts on \(M\) by isometries. Each candidate line gives the child \(M\cap V\) with the exact original metric and membership. The original conductor theorem instead recognizes an isometry of the full input and proves preservation once that test succeeds. [Original isometry test](CONDUCTOR_FOLD.md)

## Acquiring one conjugation

For a nonzero scalar \(z\) write \(\phi(z)=z/\bar z\), where the bar is complex conjugation. Choose \(A\in{\rm GL}_2(F)\) from a written input menu. Denote the two coordinates of \(Ax\) by \(u,v\). Include both kernel lines \(u=0\) and \(v=0\) as direct trials. Otherwise put \(r=u/v\). Its phase is invariant under arbitrary common scaling of \(x\).

Choose a fractional ideal \(T\) from an input menu for \((r)\). One available choice is the ratio of the two image ideals \(A_1(M)/A_2(M)\), computed by integer linear algebra. Let \(D=(r)/T\). A sufficient hypothesis on the unknown ratio is
\[
             N\big(\operatorname{num}(D/\bar D)\big)\le W .
\]
Here the numerator and denominator of a fractional ideal are integral and coprime. The conjugation-invariant part of \(D\) can be arbitrarily large. Since \(\overline{D/\bar D}=(D/\bar D)^{-1}\), its denominator is the conjugate of its numerator. Try all integral ideals \(B\) of norm at most \(W\), or a written list containing the required numerator. For each, construct \(H=(T/\bar T)(B/\bar B)\). Then \(H\bar H=S\). The prescribed-generator algorithm on \((S,H,1)\) either finds \(z\) with \((z)=H,\ z\bar z=1\), or rejects the trial. All such generators are \(zY^j\), \(0\le j<2m\), since their quotients are integral units with every conjugate of absolute value one. This procedure lists \(\rho=\phi(r)\) without a generator of \((r)\), its real-unit factor, or its norm. For the finite search through \(W\), factor \(Y^m+1\) modulo the rational primes through \(W\) and form the primes above them in the monogenic order \(S\). Deterministic factorization polynomial in the value of the small prime suffices. Enumerate products of at most \(\lfloor\log_2 W\rfloor\) prime ideals, discarding any product above the norm cap. All tests together take \((2mW)^{O(1+\log W)}\) times a polynomial in the written input size. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

For each returned \(\rho\), define
\[
       C=A^{-1}{\rm diag}(\rho,1)\bar A,\qquad S_C(x)=C\bar x .
\]
We have \(C\bar C=1\). For \(uv\ne0\), the projective point \([x]\) is fixed by \(S_C\) exactly when \(\phi(u/v)=\rho\). The constraint concerns the direction, so both arms retain their original lengths.

## The integral cut

For two trials \(C_1,C_2\) fixing the same projective point, the linear matrix \(C_1\bar C_2\) preserves its line. If that matrix is nonscalar, it has at most two \(F\)-eigenlines. Factor its characteristic polynomial over \(F\) and for each \(F\)-eigenvalue intersect its eigenspace with \(M\) by HNF. This includes a repeated eigenvalue of a nonscalar matrix. When the matrix is scalar, this pair supplies no dimension reduction. The kernel and eigenline trials halve the rational dimension. If a shortest word satisfies two listed phases with nonscalar product, minimization over the children preserves the original minimum.

For the native prime \(p\) even one phase can give an independent congruence. Write \(\theta=\omega^2\) and \(\mathfrak q=(p,Y-\theta)\), with \(\mathfrak q\ne\bar{\mathfrak q}\). In the native coefficient metric a mixed minimum has \((a(\theta),b(\theta))\ne(0,0)\), since otherwise either pure arm would be a shorter native word. Let \(h=(1,\omega)\) modulo \(\mathfrak q\). Scale \(C\) by a power of \(p\) so that its entries are integral at \(\mathfrak q\) and at least one is a unit there. From \(x\wedge C\bar x=0\), the reduction of \(C\bar x\) lies in the line spanned by the nonzero reduction of \(x\), even if the second vector vanishes there. Thus
\[
          (hC)\binom{a(\theta^{-1})}{b(\theta^{-1})}=0\pmod p .
\]
If \(hC\ne0\) modulo \(\mathfrak q\), the new row and the original row together give index \(p^2\) in \(S^2\), by CRT at the two distinct primes. On the already selected saturated \(F\)-line of the mixed minimum the original row is automatic. [Line index calculation](BALANCED_NATIVE_LINE_TRANSFER.md)

## Three projections

Use \(a,b,a+\gamma b\), with a written nonzero \(\gamma\). Zero values give immediate lines. Otherwise, if
\[
     s=\phi(b/a),\qquad t=\phi((a+\gamma b)/a),
\]
the exact equation on the two original coordinates is
\[
             (1-t)a+(\gamma-t\bar\gamma/s)b=0 .
\]
This follows by multiplying the defining equation for \(t\) and substituting \(\overline{b/a}=(b/a)/s\). On a compatible nonzero triple the row vanishes identically exactly when \(\gamma b/a\) is real. For any mixed word, \(\gamma=1,i\) cannot both have that degeneracy. Each choice still needs phases for its own third reading. Equivalently, acquire the three individual phases \(h_1,h_2,h_3\) and set \(s=h_2/h_1,\ t=h_3/h_1\). Ratios can have a smaller ideal discrepancy because common factors cancel.

For a mixed native target and \(\mathfrak q\)-unit phases, at places where \(\gamma,\bar\gamma\) are integral, the prime determines the third local phase by the following identity.
\[
        h_3(\theta)=
        \frac{\gamma(\theta)-\omega}
             {\bar\gamma(\theta)/h_2(\theta)-\omega/h_1(\theta)} .
\]
Indeed \(a(\theta)=-\omega b(\theta)\) with \(b(\theta)\ne0\), and the phase equations hold on the two conjugate evaluations. Look up all tried third phases at the resulting residue, then use the exact field equation on each surviving triple. A zero denominator and nonzero numerator rejects the triple. If both vanish, or any of the reduction hypotheses fails, retain the unrestricted field trials.

This test covers **every mixed native minimum whose two halves are signed binomials on two distinct coefficient sites each**. Try all signed monomials \(\gamma\) and all torsion phases. Each binomial has torsion phase, since for \(a=A(1+Y^u)\) with \(A\) a signed monomial, \(\phi(a)=A^2Y^u\). Fix a term of \(a\) and cancel it against either term of \(b\) by choosing \(\gamma\). Each resulting nonzero sum is a signed binomial or a multiple of a monomial. The two choices of \(\gamma\) differ by a nonreal root of unity since the terms of \(b\) have distinct sites. At least one has \(\gamma b/a\) nonreal; it gives a nonzero third sum and a nonzero linear equation.

The torsion-only search has an energy limitation. With \(\gamma,s,t\) all roots of unity, a nonzero compatible row gives the integral native word
\[
                 (a',b')=(t\bar\gamma/s-\gamma,\,1-t).
\]
Indeed it lies on the acquired line, and it satisfies the native check because that line contains the target, which is primitive at \(\mathfrak q\). Each component has energy at most two, except when opposite roots at the same site give a doubled monomial of energy four. Doubling both would give \(t=-1,\ s=\bar\gamma/\gamma\), and the native row would require \(\omega=\gamma(\theta)\), impossible for a signed lower-field monomial. Hence every such torsion-only hit gives a word of energy at most six. Acquired nontorsion phases permit higher energy. [Finite searches with torsion and an asymmetric prime ideal](PROJECTIVE_CM_PHASE_REPLAY.md)

## Completion after fixing a partial word

Suppose the partial word and its compatible affine lattice are known, and the remaining physical block is one unknown field element \(b\in F\). Its rational dimension \(m\) can be large. Take two written offsets \(c,d\in F\) and acquire phases of \(b-c,b-d\) by the same ideal test. Also test the two offsets themselves for a zero reading. One candidate \(\rho=\phi(b-c)\) restricts \(b\) to the affine space
\[
              b-\rho\bar b=c-\rho\bar c .
\]
Its direction has degree \(m/2\) over \(\mathbb Q\): the ratios of any two nonzero homogeneous solutions belong to \(F^+\), and \(1+\rho\) is a solution for \(\rho\ne-1\), while \(i\) works for \(\rho=-1\). Intersect this affine space with the original completion lattice. A second reading \(\tau=\phi(b-d)\) with \(\rho\ne\tau\) gives the **entire** complementary word by one field division,
\[
              \bar b=(d-\tau\bar d-c+\rho\bar c)/(\rho-\tau).
\]
Check the result in the genuine affine lattice and objective. This price depends on the two phase lists and field arithmetic. It applies to a named partial with one complementary field coordinate at any degree, even if enumerating that coordinate's affordable words is expensive. For several remaining field coordinates, the same calculation fixes only the measured projection. All unmeasured coordinates still need to be priced. No bound on the two phase lists follows from the energy of an arbitrary omitted partial.

## Repetition and bit cost

Price the kernel and eigenlines in the original lattice. Given an integral objective and an upper bound \(B_0\) from any input nonzero vector, prune a rank-one child if its squared normalized determinant exceeds \(B_0\). Rank-one semistability in the restricted invariant metric makes this safe. Refresh the basis in the original metric after each cut. Retained Gram determinants are at most \(B_0^{\dim L}\); LLL and the inverse of the original Gram give polynomial bit bounds in the original coordinates. A nonzero refreshed basis vector identifies the child's rational span with its scalar field. Powers of the given scalar action supply the coordinate change by one polynomial-size linear solve. The next conductor restriction again has rank two. At degree two, minimize the original form over the actual binary lattice. [Semistability and basis-height proof](BINARY_FORM_DESCENT.md)

Suppose each node produces its written probe and ideal menus within quasipolynomial time and polynomial bit height, and \(\log W\) is bounded by a fixed polynomial in the logarithm of the original input size. Each step, including failed hypotheses and line construction, then costs quasipolynomial time. Multiplying the bounds over at most \(\log_2 n\) levels still costs quasipolynomial time. The coverage hypothesis concerns **one path**: a shortest word must have a zero probe or two compatible conjugations with nonscalar product at each nonterminal edge of that path. Each level can use different guides. On a miss the best verified child word gives an upper bound. A universal source of the second conjugation, or of a small asymmetric-ideal budget for a dense native minimum, remains open.
