# The shell at twice a known minimum in the same pointed genus

Two integral marked lattices can have the same supplied shortest vectors, the same theta coefficients at every grade below twice their minimum, and marked local isometries fixing each supplied vector. At twice their minimum their counts, divided by the order of the marked rotation group, have opposite parities. The differing bit and a witness for it can nevertheless be computed from the written Gram, mark and first vectors on this family. No source normal or packet decomposition is supplied to the algorithm.

## Two queries from one canonical ideal

Use the [filtered first-shell example](FILTERED_CYCLIC_RESIDUES_AT_A_LINEAR_FIRST_MINIMUM.md). Write \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge8\) dyadic, \(K=\mathbb Q R\), and \(F=\mathbb Q(X^4)\). The coefficient norm is \(q_0(x)=\operatorname{Tr}(x\bar x)/n\), with pairing denoted by brackets. A canonical unitary ideal \(A\subset F\) of minimum \(E\) gives \(L=AR\), the orthogonal sum of the four packets \(X^i A\), \(0\le i<4\). The corresponding absolute normalized trace is used in \(F\). The lattice \(L\) is integral unimodular. Every first word occupies one packet. One can take \(E=\Theta(n)\) along a growing family by the [canonical class minimum theorem](../../IDEAL_CLASS_MINIMUM.md). Construct the pair using any \(z\in A\) of grade \(E\). In particular \(1\le E\le n\).

In the two models respectively set
\[
 d=(1-4X^2)z,\qquad d'=(-2-3X+2X^2)z,\qquad t=4E .
\]
Both normals have grade \(17E\). Their ratio \(s=(X-2)/(1-2X)\) has \(s\bar s=1\). The largest reading against \(d\) at the source first grade is \(4E\), attained just at \(-X^2z\). Every such reading against \(d'\) is at most \(3E\) in absolute value. These statements follow from the displayed packet coefficients and the equality case of Cauchy–Schwarz.

Let \(\Phi_n=O(n)\) be the fixed-rank marked approximation factor on lengths. Choose \(k=2^{3+u}\) for a positive odd \(u\) so that
\[
 k-8>\max\{(2n+1)\sqrt{17n},\ 4\sqrt{34}(\Phi_n+1),\ 16\}.
 \tag{1}
\]
The first acceptable exponent gives polynomial numerical \(k\). Write \(m=E(k-8)\). For \(v=d,d'\), take the additive module \(L\oplus R\), simultaneous rotation \(J=X\), and the integral quadratic form
\[
 Q_v(x,b)=kq_0(x)+m q_0(b)-2\langle x,bv\rangle .
 \tag{2}
\]
In (2) the second copy of \(R\) is called the sponsor. Construction of these examples uses \(z\). The readout uses the supplied first shell of the query.

For \(a=q_0(x),\ e=q_0(b)\), the operator bound for multiplication by \(v\) is \(\|v\|_{\mathrm{op}}\le\sqrt{17nE}\), by the normalized trace. Hence
\[
 Q_v(x,b)\ge(k-8-\sqrt{17n})(a+Ee).
\]
In a mixed word \(x,b\ne0\), \(a+Ee\ge2E\). If this integer is larger than \(2E\), (1) makes the grade strictly greater than \(2m\). At equality \(a=E,e=1\), so \(b=X^j\) with \(j\bmod 2n\), and (2) becomes
\[
       2m+2(4E-\langle X^{-j}x,v\rangle).
\]
In both models the entire first shell is therefore the marked set of \(2n\) pure sponsor roots of grade \(m\). All pure source and pure sponsor counts agree at all grades. Mixed words give none below \(2m\). At \(2m\) there are exactly \(2n\) mixed words for \(d\), and zero for \(d'\). This is one signed-root orbit. It changes the parity even after dividing the ordinary count by \(2n\).

## Local isometries fixing every supplied first vector

Let \(D_v:R\to L\) denote multiplication by \(v\). Its adjoint \(D_v^*:L\to R\) is multiplication by \(\bar v\), integral since \(L\bar L=R\). In this unary construction \(D_vD_v^*\) on \(L_{\mathbb Q}\) is multiplication by \(v\bar v\), the same for both choices. At a rational prime \(p\nmid m\), complete the square in \(b\). The integral marked isometry from \(Q_d\) to \(Q_{d'}\) sends
\[
       (x,b)\longmapsto (x,b+(D_{d'}^*-D_d^*)x/m).
\]
It is the identity on the sponsor. The same map gives a real isometry there as well.

For \(p\mid m\), use \((x,b)\mapsto(sx,b)\). The norms of \(X-2\) and \(1-2X\) are \(2^n+1\). For every prime divisor \(\ell\) of this number the order of two modulo \(\ell\) is \(2n\), since \(2^n=-1\bmod\ell\) and \(n\) is dyadic. Thus \(\ell>n\ge E\) and \(\ell\nmid 2^u-1\) for odd \(u\). The norm is odd and prime to \(m=8E(2^u-1)\). Consequently \(s\) is a unit of \(R\otimes\mathbb Z_p\) at every required \(p\). This isometry too fixes the entire sponsor pointwise. The marked genus with the named firsts and the complete earlier scalar prefix consequently agree.

## Recovering the normal in the written source

The inputs here are the Gram of (2), its integral rotation and its complete first vectors in any integral basis. Select one supplied root \(e_0\). Its first \(n\) rotations \(e_i\) form an orthogonal integral basis of the saturated sponsor \(P\), each of squared grade \(m\). Compute the projected quotient by \(P\) with its exact rational Schur form, induced mark and integer lift map. In model coordinates the quotient form is
\[
 kq_0(x)-q_0(D_v^*x)/m,\qquad
 (k-17n/(k-8))q_0(x)\le q_{\mathrm{quot}}(x)\le kq_0(x).
 \tag{3}
\]
The left coefficient is greater than \(k/2\) under (1). The squared determinant scale \(g=(\det Q_v)^{1/(2n)}\) lies between \(\sqrt{m(k-17n/(k-8))}\) and \(\sqrt{mk}\), since the physical source is unimodular. Thus \(m/g=\Theta(\sqrt E)\), including order \(\sqrt n\) examples.

Apply the [fixed-rank marked short-vector approximation](../../TIGHT_ORBIT_READINGS.md) once to this quotient. On a successful trial the nonzero quotient word \(x\) has \(q_{\mathrm{quot}}(x)\le\Phi_n^2 kE\), by testing a source first in (3) for the bound. Its actual \(q_0(x)\le2\Phi_n^2 E\). For any integral lift \(w\) of this word, round each \((w,e_i)_{Q_v}/m\) to the nearest integer. In the actual sponsor basis this number is its integer sponsor coordinate minus the source cross pairing divided by \(m\). The absolute numerator of that correction is at most \(\sqrt{34}\Phi_n E<m/2\), independently of the choice of \(e_0\). Subtract the rounded sponsor coordinates from \(w\). This gives the hidden horizontal lift \((x,0)\) exactly.

The rational span of its \(n\) rotations is the **whole horizontal space**, since the source has field rank one. Saturating that span in the original integral lattice gives \(L\oplus0\), even if the quotient word generated an ideal of large index. On this saturated lattice the Gram has integer content \(k\), because it is \(k\) times a unimodular Gram. Divide by the content. Invert the resulting physical Gram on the integral covector \(w\mapsto-(w,e_0)_{Q_v}\) to recover \(X^j v\) for some signed rotation. Now \(E=m/(k-8)\) is known. All quotient, rotation, saturation and content operations are exact in the written basis.

Test division of the recovered normal by the two polynomials \(1-4J^2\) and \(-2-3J+2J^2\) in the horizontal rational space. The planted division returns a horizontal lattice vector of physical grade \(E\). The opposite division cannot pass membership at grade \(E\). Indeed if \(s z\) were a lower first in some packet, write it as \(X^i y\), \(y\in A\) a lower first. The equality \((1-2X)X^i y=(X-2)z\) forces \(i=0\) by its two occupied packet positions, then simultaneously \(y=-2z\) and \(-2y=z\). The reciprocal ratio gives the same contradiction with the two roles interchanged. A common rotation in the input cancels in these tests. Thus the division identifies which count occurs and returns a source first. In the affirmative model its rotated image gives a mixed witness at grade \(2m\). The [filtered residue test](FILTERED_CYCLIC_RESIDUES_AT_A_LINEAR_FIRST_MINIMUM.md) provides the same decision from a sufficiently precise dyadic residue of the row.

The single approximation call has bounded-error quasipolynomial quantum cost at fixed field rank. All further steps use polynomially many bit operations in \(n\) and the original written size. Input heights grow polynomially in forming the quotient, rational span, saturation and the two fixed-degree operator inverses. If the construction instead chooses \(k-8>4\sqrt{34}\,2^{n/2}\) as well, an ordinary LLL first vector on the quotient has length factor below \(2^{n/2}\), so this readout is deterministic classical polynomial time in the written size at binary-large \(k\). At polynomial numerical \(k\), the stated bound uses marked preprocessing. The local and prefix equalities constrain the specified invariants. They place no restriction on other computations from a full marked Gram.

## Exact check in degree eight

For \(n=8,A=\mathbb Z[i],z=1,E=1,k=1024,m=1016\), an independent coefficient-basis enumeration gave the following complete ordinary prefixes. Only \(q_0(x)+q_0(b)\le2\) needs testing, since \(Q_v\ge(1016-7)(q_0(x)+q_0(b))\) here by the coefficient \(\ell_1\) bound on multiplication.

| Grade | Row \(1-4X^2\) | Row \(-2-3X+2X^2\) |
| ---: | ---: | ---: |
| 0 | 1 | 1 |
| 1016 | 16 | 16 |
| 1024 | 16 | 16 |
| 2032 | 128 | 112 |

Every omitted coefficient below 2032 is zero. The two normalized entries at twice the stated minimum are eight and seven.

## A common dyadic minimum with only the auxiliary roots supplied

Assume \(2\le E\le n\). Fix the **same** dyadic integer \(M\) for every such source of degree \(n\), for example the least power of two above \(2^{12}(n+1)^7(1+\Phi_n)^2\). The scale is numerically polynomial in \(n\). Put
\[
 k=\lfloor M/E\rfloor+1,\qquad \delta=kE-M,\qquad
 a=M-\delta+8FE .
\]
Here \(1\le\delta\le E\), and \(F\) in this section denotes the first integer in \([n,2n]\) for which \(\gcd(a,2^n+1)=1\). Such an integer always exists. Every prime divisor of \(2^n+1\) is greater than \(2n\), their number is less than \(n\), and each excludes at most one trial since \(8E\) is a unit modulo that prime. Integer gcd tests find \(F\) without factoring.

On \(L\oplus R\oplus R\), with the same mark, use the form
\[
  k q_0(x)+a q_0(b)-2F\langle x,bv\rangle+M q_0(c),
  \qquad v\in\{d,d'\}.
  \tag{4}
\]
Its entire first shell is the set of \(2n\) roots in the **last** copy of \(R\), of grade \(M\). In fact the first two pure-arm minima are \(kE=M+\delta>M\) and \(a>M\). In the mixed part of the first two arms, \(a\ge kE\), and the lower bound is
\[
  (k-F\sqrt{17n})\bigl(q_0(x)+E q_0(b)\bigr).
\]
Since \(k>F(2E+1)\sqrt{17n}\), every mixed word with \(q_0(x)+E q_0(b)\ge2E+1\) costs more than \(2M\). At equality with \(2E\), the source is first, \(b=X^j\) is a signed root, and the grade is \(2M+2F(4E-\langle X^{-j}x,v\rangle)\). Thus the two active arms have identical scalar prefixes strictly below \(2M\) and their ordinary counts at \(2M\) differ by \(2n\). Neither active pure arm contributes at \(2M\): \(k>2\delta\) excludes the first arm and \(M<a<2M\) excludes the other. The active minimum is strictly greater than \(M\), so adding the last cubic arm contributes just the same \(2n(n-1)\) two-coordinate words at \(2M\) on both sides. In particular the normalized parities at \(2M\) differ.

At each prime not dividing \(a\), completing the square in \(b\) gives the previous isometry with shift \(F(D_{d'}^*-D_d^*)x/a\). At every prime dividing \(a\), the selected gcd makes \(s=(X-2)/(1-2X)\) an integral unit with inverse. Multiplication by \(s\) on the horizontal arm gives the isometry there. Over the reals use the same completed square. These maps fix the last copy pointwise, as required for the named shortest vectors.

The following computation uses only the full marked Gram and these last roots. Remove their saturated orthogonal summand. Inside the remaining two-arm lattice the saturated horizontal module \(L\oplus0\) is the first canonical filtration term. Its Gram is \(k\) times a unimodular integral form. Every horizontal sublattice has normalized covolume at least \(\sqrt k\), attained by the whole horizontal lattice. The projected second arm has form
\[
         a q_0(b)-(F^2/k)q_0(bv)
        \ \ge\ (a-17nE F^2/k)q_0(b).
        \tag{5}
\]
The coefficient is greater than \(k\) and at least \(a/2\). Indeed \(k\ge M/n\), \(k\le M/2+1\), \(F\le2n\), \(a\ge M\), and \(17nE F^2/k\le68n^5/M\). For every sublattice with nonzero projection, its covolume is at least the covolume of its horizontal intersection times that of its orthogonal projection. The latter projects into an integral cubic lattice in the metric lower bound (5). Its normalized covolume strictly exceeds \(\sqrt k\). Thus every such sublattice has normalized covolume strictly above the first slope. The fixed-rank marked canonical-filtration algorithm recovers exactly the horizontal term and the projected quotient. [Canonical filtration and integral quotient coordinates](HN_DECODING_INDEX.md)

Compute \(k\) as the horizontal Gram content. The interval \(M/k<E\le M/(k-1)\) contains just one integer because \(E\le n\) and \(M>4n^2\). This recovers \(E\), hence \(\delta,F,a\), by the written rule. The true minimum in the projected quotient is at most \(a\), by the cubic axes. One marked approximation to its minimum gives \(q_0(b)\le2\Phi_n^2\) by (5), without requiring its cubic coordinates. The projection of an integral lift of \(b\) onto the acquired horizontal term, measured in the recovered unscaled source metric, is \(x-Fbv/k\). Its distance from the true horizontal word \(x\) is at most
\[
          F\,\Phi_n\sqrt{34nE}/k<1/2 .
\]
Retrieve \(x\) by the closed-unit integral list decoder in the horizontal lattice, retaining its unique word within distance \(1/2\) of this target. Strictness for the true distance and integrality of the horizontal Gram give uniqueness. All comparisons use rational squared lengths. [Integral decoding in the physical lattice](SHORTEST_WORDS_FROM_A_MOD_FOUR_TANGENT_SHELL_COUNT.md)

Subtract this horizontal word from the lift. The marked span of the resulting \((0,b)\), saturated in the active lattice, gives the complete middle cubic lattice. Divide its Gram by \(a\) and find any unit word by the same closed-unit decoder at zero. Its cross pairings with the horizontal term, divided by \(-F\), now recover \(v\) up to a signed rotation in the unscaled horizontal metric. The two polynomial divisions above therefore distinguish the two normalized counts at the *same* grade \(2M\) and return a true horizontal first. Canonical filtration, short-vector approximation and the two unit-ball calls use bounded-error expected quasipolynomial quantum time with fixed polynomial dependence on the original written size. The full squared determinant scale is between \((kM(a-17nE F^2/k))^{1/3}\) and \((kMa)^{1/3}\), so the normalized minimum is \(\Theta(E^{1/3})\). This can grow as \(n^{1/3}\).

As a finite parameter check, take the [degree-64 canonical source of minimum four](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md), thus \(n=256\), and select \(M=2^{120}\). Direct integer arithmetic gives \(k=2^{118}+1\), \(\delta=4\), \(F=256\), and \(a=M+8188\). The closed-shell comparison uses the actual source minimum and one of its first representatives in generating the models. No such representative or lower ideal is given in the readout input.

There is a direct obstruction to applying ordinary integral decoding after rescaling the query by \(1/M\). In the affirmative model the word \(w=(-X^2z,1,0)\) at grade \(2M\) satisfies
\[
 (w,J^2w)_{Q_d}=F\bigl(E+\langle z,X^4z\rangle\bigr)
       \in [FE/2,3FE/2].
\]
The horizontal and sponsor diagonal terms vanish by packet orthogonality. The cross pairings give the two displayed terms. Since \(X^4z\ne\pm z\), the two lower words \(z\pm X^4z\) have grades at least \(E\), giving the interval. The pairing is strictly between zero and \(M/2\), so every marked sublattice containing this useful orbit has nonintegral pairing in the metric \(Q_d/M\). For a full ordinary sublattice of index \(h\) with integral scaled Gram, the determinant bound instead gives
\[
       h\ \ge\det(Q_d/M)^{-1/2}
          \ \ge\bigl(M^2/(ka)\bigr)^{n/2}.
\]
Here \(ka/M^2=E^{-1}(1+O(nE/M))\), uniformly for \(E\le n\), so the index is at least \(E^{n/2}\exp(-O(n^2E/M))\). At \(E=\Theta(n)\) it exceeds every quasipolynomial bound. The recovered horizontal module and its unscaled Gram provide the integral decoding step used above.

The [general fixed-grade search reduction](SEARCH_AT_TWICE_A_KNOWN_FIRST_MINIMUM.md) constructs its readings from any original input. The distinguishing calculation above uses the two specified filters on the recovered row.

On the common-power family the supplied roots can themselves be acquired from the bare marked Gram. The horizontal term has normalized covolume \(\sqrt{k}\). After its removal the last cubic track of slope \(\sqrt{M}\) is orthogonal to the remaining projected active track, whose lower quadratic bound in (5) exceeds \(M\) because \(a-M=8FE-\delta\) dominates \(17nEF^2/k\). The same sublattice determinant argument therefore identifies the next filtration term as the horizontal module plus the dummy track. Intersect that term with the orthogonal complement of the horizontal space to recover the actual dummy summand. Its integral Gram content is \(M\). The subsequent computation uses only these recovered data. The [dyadic congruence queries](DYADIC_COSET_SEARCH_AT_TWICE_A_KNOWN_FIRST_MINIMUM.md) give a separate comparison on two children of a single occupied parent.
