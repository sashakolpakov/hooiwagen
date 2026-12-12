# Involutive graph multipliers for weighted unary search

Let \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb QR\), \(F=K^+\), with \(n\ge2\) dyadic. Write \(q_\alpha(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\) and \(q_0\) for the coefficient sum of squares (weight one). From every unary marked lattice \((I,q_\alpha)\) one can deterministically construct an integral ideal \(A=aI\) prime to both two and its conjugate, with \(a\bar a\) arbitrarily close in relative shape to \(\alpha\). The construction takes polynomial time in the original written length and the bits of precision. It yields a two-track coefficient graph whose multiplier squares to one and whose entire first shell lies on the two explicit slopes \(+1,-1\). Any optimizer in the unweighted graph decodes to a shortest word of the original lattice. For unimodular input the modulus can alternatively be the rational integer \(2p\), where only two of the \(n\) evaluations of the multiplier above \(p\) differ from a Gaussian scalar. This latter reduction uses the existing prescribed-class prime transport and preserves all squared grades up to a single rational scale.

## An integral representative disjoint from its conjugate

Recover the fractional ideal and the totally positive weight from the original mark and rational Gram by field linear algebra. Choose an integer \(D\ge1\) clearing the denominators of both \(I\) and \(I^{-1}\), and put \(\lambda=(2D)^2\). First choose \(a_0\in I^{-1}\) generating \(I^{-1}\) locally at all primes dividing \(2D\). Here is a factor-free implementation. For each vector \(b\) of a written integer basis of \(I^{-1}\), the integral ideal \(bI\) detects the places where it fails to generate. On a running divisor \(V\) of \((2D)R\), use \(V+(bI)^E\) with \(E\ge\log_2|R/(2D)R|\) to retain the full prime powers at the failing sites. Divide to separate the coprime successful sites. At each site at least one basis vector generates locally, by local freeness and reduction modulo its maximal ideal. Combine the selected basis vectors with CRT idempotents to obtain \(a_0\). This is the rank-one instance of the [factor-free ideal gluing procedure](../../DYADIC_GRAPH_LIFT.md). Adding any multiple of \(\lambda R\) preserves these local generations, since \(DI\subset R\) makes \(\lambda I\subset (2D)R\). If necessary add \(\lambda\zeta_{2n}\) so that \(a_0-\bar a_0\ne0\).

Put \(N_0=|N_{K/\mathbb Q}(D(a_0-\bar a_0))|\). This is a positive integer. Take the part \(N'\) of \(N_0\) coprime to \(2D\) by gcd saturation. At any prime of \(O_F\) above \(N'\), at most two primes of \(R\) occur. At each of the latter, \(I\) is the unit ideal and \(\lambda\) is a unit. At most one of the three residues \(j=0,1,2\) makes \(a_0+\lambda j\) vanish there, since the residue characteristic is odd. Thus one of the three choices works at both places above each real-field prime. This argument permits different choices at different real-field primes.

Glue the choices over \(O_F\) using the same full-primary-power splitting, starting with \(N'O_F\). For candidate \(j\) the bad-prime ideal to use is \(((a_0+\lambda j)I)\cap O_F\). A real-field prime contains this contraction precisely when some prime over it contains the integral ideal, by localization or lying over. This yields a single \(r\in O_F\) matching the chosen local residues. If \(N'=1\) take \(r=0\). Put \(a_*=a_0+\lambda r\). Every
\[
             a\in a_*+\lambda N' O_F
\]
has the following property. At primes dividing \(2D\), \(aI\) is the unit ideal locally. At primes dividing \(N'\) it is also a local unit. Elsewhere \(I,\bar I\) are local units; a common divisor of \((a), (\bar a)\) would divide \(D(a-\bar a)=D(a_0-\bar a_0)\) and hence lie above \(N_0\). These cases prove that \(A=aI\) is odd, integral and coprime to \(\bar A\). All the candidates have the same nonzero anti-real part.

For \(0<\epsilon\le1/4\) one can choose \(a\) in that progression and an integer \(T>0\) with
\[
             1-\epsilon\le\frac{|a_v|^2}{T^2\alpha_v}\le1+\epsilon
             \quad\text{at every complex pair }v.                    \tag{1}
\]
The real powers \(1,\zeta^j+\zeta^{-j}\), \(1\le j<n/2\), form a rational basis of \(F\), consisting of integers of house at most two. Approximate the real tuple \((T\sqrt{\alpha_v}-\Re(a_{*,v}))/(\lambda N')\) in this basis and round the basis coefficients to integers. With absolute coefficient error at most one after rounding, the resulting real embedding error in \(a\) is at most \(n\lambda N'\). The imaginary part has fixed house at most \(\operatorname{house}(a_*)\). Choosing \(T\sqrt{\min_v\alpha_v}\ge 8(n\lambda N'+\operatorname{house}(a_*)+1)/\epsilon\) suffices for (1). Root-of-unity evaluation and the inverse real coefficient transform to this precision use polynomially many bits: they are restrictions of the length-\(n\) Fourier transform in the coefficient basis, with inverse entries bounded by two. A rational lower bound for \(\min\alpha_v\) follows from its nonzero rational norm and an upper bound for all other conjugates. Norms, intersections, powers to valuation bounds, reduced ideal bases and CRT idempotents above have polynomial written bit size by determinant bounds. The exponent in the bit cost is independent of the requested precision and of the dimension.

## The graph and its exact first-word equation

Inside two copies of the coefficient cube take
\[
  (X,Y)=(s-t,s+t),\qquad s\in A,\quad t\in\bar A .
\]
Both projections are all of \(R\). The pure lattices on either arm are \(2A\bar A\). More explicitly, the source is the graph \(Y=HX\bmod\mathfrak m\), \(\mathfrak m=2A\bar A\), where CRT determines
\[
      H=1\bmod2R,\qquad H=-1\bmod A,\qquad H=1\bmod\bar A.
\]
One recovers \(s=(X+Y)/2\) and \(t=(Y-X)/2\) integrally, and the odd congruences recover their ideal membership. The three residues imply \(H^2=1\) and \(H\bar H=-1\bmod\mathfrak m\). In the common weight \(\alpha/(a\bar a)\) on both graph arms, the exact graph energy is twice the sum of the two original energies of \(s/a\in I\) and \(\bar t/a\in I\). With unweighted coefficient norm it is \(2(q_0(s)+q_0(t))\).

Consequently all graph minimizers satisfy the global field equation \((Y-X)(Y+X)=0\) in either metric. Conversely, searching either occupied line is exactly unary search on \(A\) or \(\bar A\). To use just the unweighted metric, scale the given rational Gram to have integral grades, take a squared-length incumbent \(U\) from a nonzero input basis vector, and require \(\epsilon(2U+1)<1\). Inequality (1) ensures that a word at original grade greater than the first costs more after transport than any first word. Least points on the two symmetric lanes therefore decode to original minimizers; ties within the original grade can split. All maps, memberships and one-word decoding use deterministic polynomial bit time. The common weighted version preserves every tie exactly. The ideal modulus has class \([I\bar I]\). Making it a principal rational modulus by this same two-line construction would in particular require that class to be trivial.

## One rational modulus and two exceptional evaluations

For an integral unimodular unary marked input, use the [unconditional split-prime isometry](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md) to obtain the actual lattice \(U=P/\bar P\) in the coefficient metric. Here \(p\equiv1\bmod 2n\), \(N(P)=p\); the reduction has expected polynomial original bit cost. Choose the Gaussian prime generator \(\rho\) of the ideal under \(\bar P\) in \(\mathbb Z[i]\), so \(\rho\bar\rho=p\). It is computable by Gaussian gcd of \(p\) and \(i-r\) for the specified residue \(r\) of \(i\) at \(\bar P\). For
\[
                     A=\rho P/\bar P
\]
the valuations over \(p\) are the zero-or-one valuations of \(\rho R\), with the one at \(\bar P\) moved to \(P\). Thus \(A+\bar A=R\), \(A\bar A=pR\). Under the preceding map the graph has rational modulus \(2p\) and exactly twice \(p\) times the original squared minimum. Its complete first shell is given by the two conjugate copies of every original first, with the explicit inverse above. The squared determinant scale is \(2p\), so the normalized minimum is preserved.

A related construction already reversed one place in a full unitary window. Here the integral ideal and its conjugate instead furnish two eigenspaces of a scalar involution on a cubic graph. [Earlier full-window reversal](CONSECUTIVE_GALOIS_WINDOWS_FOR_EVERY_CANONICAL_UNARY_LATTICE.md#reversing-one-site-of-the-full-window)

The multiplier above \(p\) agrees with the Gaussian CRT scalar that is \(-1\) above \(\rho\) and \(+1\) above \(\bar\rho\), except at the two exchanged primes. Interpolation over the split residue ring or ideal CRT writes it down at polynomial bit cost. In particular one may ask for exact SVP on just involutions with these two specified exceptional evaluations; the restriction still covers all integral unimodular unary inputs. This conclusion uses prime bit length. A table with one entry per residue modulo \(p\) still has numerical cost.

Even knowing both winning slopes leaves a concrete subfield obstruction. Let \(E\subsetneq K\) contain \(\mathbb Q(i)\), and \(d=[E:\mathbb Q]\). Then
\[
                    U\cap E=P\cap O_E .
\]
Indeed a denominator at \(\bar P\) would require a denominator at every sibling prime above its restriction to \(E\), whereas \(U\) allows only one. Integrality at the remaining primes and the single positive valuation at \(P\) then give precisely the ideal on the right. Its norm is \(p\). Every nonzero word there has original squared coefficient energy at least \(p^{2/d}\) by AM–GM, while \(\mu(U)\le n\) by Minkowski's cube bound for a unimodular lattice. On a tall split prime with \(p^{2/d}>n\), no first word has a coordinate in \(E\) on either graph line: the factors \(\rho,\bar\rho\) are in \(E\) and the same argument applies to \(\bar U\). Rotations preserve both the graph and the grade, so no rotated first provides such a word either. Prescribing a sufficiently high starting interval is allowed in the [split-prime sampler](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md). The direction is known exactly and the remaining coefficient ideal can still carry the full search. This explains why a packet descent proved for a purely dyadic modulus needs a separate argument here.

The single rational dyadic bit in this graph cannot be replaced by modulus four while keeping both multiplier identities. If \(H^2=1\bmod4R\), put \(e=v_\pi(H-1)\) at the dyadic uniformizer. If \(e<n=v_\pi(2)\), then \(v_\pi(H+1)=e\), and \(v_\pi(H^2-1)=2e<2n\), a contradiction. Thus \(H=1+2T\). The constant coefficient of \(H\bar H\) is now one modulo four by the coefficient sum of squares, contrary to \(H\bar H=-1\bmod4R\).

At \(n=4,p=17\), the Gaussian factor \(1-4i\) vanishes at roots 8 and 9. Switching the reciprocal root 9 to the root 2 gives the negative sites 2 and 8. Exhaustive integer search through grade 34 on the graph modulo 34 finds exactly 16 nonzero words, all of grade 34 and on the two claimed diagonals. None has first coordinate in \(\mathbb Q(i)\). [Exact coefficient-graph replay](../../../code/research-audits/dyadic-single-row/check_involutive_graph_prime.py)

## A forward algorithm for dyadic multipliers of small projective order

For a pure dyadic modulus \(k=2^b\), let \(h=2^t\) be the order of the input unit \(H\) in \((R/kR)^\times\) modulo the images of the global \(2n\) signed monomials. It is a power of two. Indeed \(H^n=1\bmod2R\) by Frobenius and odd augmentation, and repeated squaring gains at least one further rational dyadic digit at each step. Test the powers by repeated squaring and comparison with the signed monomials, at most \(b+\log_2 n\) times. This costs polynomial time in the written input.

If \(s=b-t\ge2\), the longest common rational dyadic prefix of \(H\) with a signed monomial has length exactly \(s\), truncated at \(b\). In fact \(H^{2^t}=\omega(1+2^b c)\) for a signed monomial \(\omega\) and \(c\in R\), using any integral lift. In the completion at the unique dyadic prime the convergent logarithm of \(1+2^b c\) lies in \(2^b R_2\). Dividing it by \(2^t\) and taking the negative exponential gives a unit \(z\in1+2^s R_2\) with \((Hz)^{2^t}=\omega\). Convergence and the inverse power-series identities hold on \(4R_2\), by the factorial valuation bound. Every root of unity of two-power order in this local field is already a signed monomial: the local cyclotomic degree of a primitive \(4n\)-th root is \(2n\) by Eisenstein after translation, and the completion has degree \(n\). Therefore \(H\) agrees with a global signed monomial modulo \(2^sR\), since the latter ideal is supported at just this prime. Conversely, agreement to \(s'\ge1\) bits gives \(H^{2^{b-s'}}\) a signed monomial modulo \(k\) by successive squaring. Minimality of projective order gives \(s'\le b-t\).

Rotate one arm by the inverse of the matching root (found by scanning all \(2n\)). Use the [complete scalar half-prefix search](HALF_PREFIX_AND_RANK.md) with prefix modulus \(2^s=k/h\) and residual modulus \(h\). It returns all shortest ties, including the nonzero-carry ones, in deterministic time
\[
           (2n)^{O(1+h^4/k^2)}\operatorname{poly}(\beta).
\]
If \(b-t<2\), then \(h\ge k/2\); direct integer enumeration through the pure cap \(k^2\) fits this same bound since \(k^2\le16 h^4/k^2\). In particular all dyadic involutive multipliers are solvable in classical polynomial time. The strict quasipolynomial bound holds whenever \(h\le C\sqrt{k}(\log(2n))^{1/4}\) for a fixed constant \(C\). By the converse prefix observation, the unary compiler in the cited half-prefix result can already put unrestricted unary inputs at \(h\le k^{1/2+\delta}\) for every fixed \(\delta>0\), or even \(\delta=O(n^{-c})\) for fixed \(c\). A bound on the fractional exponent alone gives no bound on the additive digit deficit needed by the search. The odd split component of the preceding involutive example is consequently essential to its use as an unrestricted unimodular target.

## Prescribing finite local multipliers

There is a variant with two free coefficients in which the multiplier need only satisfy the norm condition. Let \(\mathfrak d\ne0\) be any written conjugation-stable integral ideal and \(u_0\bar u_0=-1\bmod\mathfrak d\). A deterministic compiler for every weighted unary input can arrange that its output modulus is divisible by \(\mathfrak d\) and that its multiplier reduces to \(u_0\) there.

Choose nonzero \(a\in I^{-1}\) generating it at each prime dividing \(\mathfrak d\), by the finite gluing argument above. With \(A=aI\), the ideals \(A\bar A\) and \(\mathfrak d\) are coprime. Choose \(b\in I^{-1}\) that generates at primes over \(A\bar A\) and satisfies \(b=a u_0\bmod\mathfrak d I^{-1}\). The coprime conditions are combined by CRT; they permit any subsequent addition of \(\mathfrak d A\bar A I^{-1}\). Choose a positive integer \(\lambda\) with \(\lambda R\) in this last lattice. Adjust \(b\) by \(\lambda R\) to approximate \(T\sqrt\alpha\) at the embeddings with absolute error at most \(2n\lambda\), by Fourier coordinate rounding in the power basis on the affine translate. For sufficiently large \(T\) of polynomial bit length this makes \(b\ne0\) and \(h=a\bar a+b\bar b\) satisfy (1) with \(h_v\) in place of \(|a_v|^2\). If all local conditions are empty, ordinary nonzero choices and the same approximation suffice.

Use the map
\[
 (X,Y)=(a s-\bar b t,\ b s+\bar a t),\qquad (s,t)\in I\oplus\bar I .
\]
Writing \(B=bI\), coprimality gives \(A+\bar B=B+\bar A=R\), so both coordinate images are \(R\). Both pure ideals are precisely \(\mathfrak m=hI\bar I\). For example \((z,0)\) pulls back to \((\bar a z/h,-b z/h)\); membership says \(z\bar A,z B\subseteq\mathfrak m\), equivalent to \(z\in\mathfrak m\). The second axis uses \(A+\bar B=R\). Integrality of \(\mathfrak m\) follows from \(hI\bar I\subseteq A\bar A+B\bar B\subseteq R\). Hence the whole image is a graph of a unit \(H\bmod\mathfrak m\), computed by lifting \(X=1\). The isometry \((X,Y)\mapsto(-\bar Y,\bar X)\) preserves the image, giving \(H\bar H=-1\bmod\mathfrak m\). At sites of \(\mathfrak d\), \(A\) and \(\bar A\) are units and \(b/a=u_0\bmod\mathfrak d\) locally. The expression \(hI\bar I=A\bar A(1+(b/a)\overline{b/a})\) gives \(\mathfrak m\subseteq\mathfrak d\). Lifting \(X=1\) locally on the first source line gives the asserted multiplier residue.

The map multiplies the Hermitian sum of the two original squared absolute values by \(h\) at each embedding. As before, the common weight \(\alpha/h\) preserves the exact source grades and the flat approximation preserves first-word decoding with the chosen grade margin. Both coefficients are nonzero. In the unweighted graph the two input arms still have identical minima, because their induced weight is the same real element \(h\). Any nonzero pure *output* word has nonzero preimage on both input arms by the displayed inverse; its grade is at least twice the graph minimum. Thus specifying attainable multiplier residues by itself can coexist with every minimum being mixed on the two output arms. The full modulus and the physical cap have not been freely prescribed. For example the earlier binary distance test requires their quantitative comparison as well as a binary support property.

## Testing reciprocal Galois agreement on a dyadic graph

One can also use the [two-determinant search](TWO_GALOIS_DETERMINANTS_RECOVER_A_SHORTEST_GRAPH_WORD.md) when the Galois action exchanges the two tracks. Here \(k\) is again dyadic, the cost is the sum of cubic norms, and \(\sigma(\zeta)=\zeta^s\) with \(s=5^{2^v}\bmod 2n\) for some \(v\ge0\). Put \(f=[K^{\langle\sigma\rangle}:\mathbb Q]\). Choose two signed monomials \(A=\zeta^a,B=\zeta^b\). Write \(S=\left(\begin{smallmatrix}0&A\\ B&0\end{smallmatrix}\right)\) and \(\tau w=S\sigma w\). For \(w=(x,y)^t\) define \(d_j=\det(w,\tau^j w)\), now using \(j=1,2\) as the tap index. They belong respectively to
\[
    J_1=(k,B-AH\sigma H),\qquad
    J_2=(k,B\sigma(A)\sigma^2 H-A\sigma(B)H).
\]
Indeed \(\tau w=(A\sigma y,B\sigma x)\) and \(\tau^2 w=(A\sigma(B)\sigma^2 x,B\sigma(A)\sigma^2 y)\). At all embeddings the swaps and phases preserve the two-track norm. Thus the two arithmetic mean bounds and the entire integer Fourier enumeration apply to these ideals at the same cost as for ordinary Galois agreement.

For each candidate with \(d_1d_2\ne0\), compute the rational solution space of
\[
     d_1\tau^2 w-d_2\tau w+\det(S)\sigma(d_1)w=0.
\]
Cramer's rule proves the identity on the actual words. For any candidate, writing \(V=(w,\tau w)\in K^4\) turns the equation into \(\sigma V=M V\) with \(M\) invertible: the first equation is \(\sigma w=S^{-1}(\tau w)\), and in the second the coefficient of \(w\) is a nonzero multiple of \(S^{-1}\). In any invertible linear difference system, solutions independent over the fixed field are independent over \(K\). Otherwise take a minimal dependence, normalize one coefficient to one, apply \(M^{-1}\sigma\), and subtract to force all coefficients fixed. Hence the original solution space has ordinary dimension at most \(4f\). Intersect it with the written graph and minimize in that section.

If \(d_1=0\), then \(d_2=0\) since the line of \(w\) is fixed by \(\tau\). For \(d_2=0\) the coordinate axes can always be priced by the cited dyadic packet result. On a nonaxis line with slope \(v=y/x\) one has
\[
       \sigma^2(v)/v=\zeta^{-(s-1)(a-b)}.
\]
If \(s\equiv1\bmod 2n\), the ordinary dimension \(2n=2f\) may be used directly. Otherwise write \(m=2n/\gcd(s-1,2n)\), so \(m\ge2\) is the order of \(\sigma\) by the dyadic valuation of powers with \(s=1\bmod4\). If \(a-b\) is even, solve \((s+1)e=a-b\bmod m\). This is possible since \(v_2(s+1)=1\). Then \(\zeta^e v\) belongs to the fixed field of \(\sigma^2\); rotate the second track by that root and run the dyadic lower-field section search, which attains the minimum of every such line. If \(a-b\) is odd, the norm to the fixed field of \(\sigma^2\) of the right side of the last display equals \(-1\). In fact the valuation of \((s-1)(a-b)\sum_{j<m/2}s^{2j}\) is exactly \(\log_2(2n)-1\). The norm of the left side is one, so only the axes occur in this case. These rules also cover any cap where a tap is forced to vanish by the ideal norm lower bound.

All \((2n)^2\) pairs of phases may be tried with a cutoff on the measured Fourier budgets and degree. A single passing cap test gives an exact decision, or a shortest physical word if occupied. In particular the unphased swap tests \(H\sigma H-1\) at the first tap instead of \(H-\sigma H\). Arbitrary multipliers need not give useful agreement by either test.
