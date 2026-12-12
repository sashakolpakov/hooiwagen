# Exact transport of a dyadic graph to a congruence supported at five

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta)\) and \(R=\mathbb Z[\zeta]\), with \(\zeta\) of order \(2n\), \(n\ge2\) dyadic. Equip \(R^m\) with its Euclidean coefficient metric and put \(\mathcal O=R\otimes\mathbb Z_2\). For fixed \(m\ge2\), a given \(U\in\mathrm{SU}_m(\mathcal O)\) congruent to the identity modulo four can be synthesized modulo \(2^P\) in deterministic polynomial bit time as
\[
 V\in\mathrm{SU}_m(R[1/5]),\qquad V=U\bmod 2^P,\qquad
 V\text{ a word of length }O_m(n)(1+P)^{O_m(1)} .
\]
Each gate acts on two tracks and preserves every Archimedean Hermitian norm exactly. Applied to the one-row compiler this converts the full fixed-rank shortest-vector problem to an intersection with an easy reference graph of index a power of five in that reference. [Starting graph](../../SCALAR_GRAPH_FRAME_INDEX.md) · [Earlier symmetric intersections](../../SYMMETRIC_GRAPH_INTERSECTION.md)

## Gates for the initial digits

On a pair of tracks use \(A(a)=\left(\begin{smallmatrix}0&a\\-\bar a&0\end{smallmatrix}\right)\), \(D(b)=\operatorname{diag}(b,-b)\) for \(b=-\bar b\), and \(S(a,b)=\left(\begin{smallmatrix}a&b\\-\bar b&\bar a\end{smallmatrix}\right)\) when \(a\bar a+b\bar b=1\). Write \(i=\zeta^{n/2}\). For \(z=\zeta^j\) the gate \(S(-3/5,4z/5)\) realizes \(I+4A(z)\bmod8\). The gate \(S((-3+4i)/5,0)\) realizes \(I+4D(i)\bmod8\).

The integral anti-invariants of conjugation have ordinary basis \(i,\ \zeta^j-\bar\zeta^j,\ 1\le j<n/2\), by pairing coefficients. For the latter directions put \(a=(1+4z)/5,\ b=2(1-z)/5\). Both \(S(a,b)\) and \(S(\bar a,b)\) have determinant one and reduce to the identity modulo two. Their difference is \(D(a-\bar a)\), so \(S(a,b)S(\bar a,b)^{-1}\) realizes \(I+4D(z-\bar z)\bmod8\). Each gate and its inverse has denominator dividing five. These directions span the integral skew-Hermitian trace-zero matrices \(\mathfrak g\) over \(\mathbb Z_2\), using all upper-triangle entries and one diagonal pair with the last track for each earlier diagonal.

A word \(I+2^sL\bmod 2^{s+1}\) for \(s\ge2\) squares to \(I+2^{s+1}L\bmod 2^{s+2}\). At bounded precision \(P\le32\) this supplies gates for every digit. On a residual \(I\bmod2^s\), the logarithm divided by \(2^s\) belongs to \(\mathfrak g\) and agrees modulo two with the first scaled matrix digit. Indeed log commutes with adjoint, sends inversion to negation, and satisfies \(\operatorname{tr}\log=\log\det\) by the power-series identities. Successively correct those digits at cost \(O_m(n)\) words at bounded precision.

## Increasing the precision

Every \(2Z,\ Z\in\mathfrak g\), is a sum of \(O(m^2)\) brackets of integral elements of \(\mathfrak g\), independently of \(n\). On a track pair use
\[
        [D(i),A(-ia)]=2A(a),\qquad [A(1),A(b)]=2D(b)\quad(b=-\bar b).
\]
Here \([X,Y]=XY-YX\). Each bracket handles a whole field entry.

For \(P>32\), synthesize \(V_t\) to precision \(t=\lceil2P/3\rceil+3\). Set \(E=UV_t^{-1}\) and \(\log E=2^tZ\). Take an integral skew trace-zero lift of the known \(Z\bmod2^{P-t}\) in the displayed basis. Express twice this lift as \(\sum_j[X_j,Y_j]\). Set \(s=\lfloor(t-1)/2\rfloor,\ l=t-1-s\). Recursively synthesize \(\exp(2^sX_j)\) and \(\exp(2^lY_j)\) to precision \(t\). Multiply their group commutators and apply the product to \(V_t\) on the left.

For \(a\ge2\), \(\exp(2^aX)=I+2^aX\bmod2^{2a-1}\). In a commutator the leading correction is \(2^{s+l}[X_j,Y_j]\) and the error is divisible by \(2^{s+l+\min(s,l)-1}\), by \(ABA^{-1}B^{-1}-I=(AB-BA)A^{-1}B^{-1}\). Replacing either factor by a word accurate modulo \(2^t\) adds error divisible by \(2^{t+\min(s,l)}\). Multiplying the commutators adds cross terms divisible by \(2^{2(t-1)}\). The product equals \(E\) modulo \(2^{t+s-2}\), and \(t+s-2\ge P\). The precision of \(Z\) suffices because it occurs doubled in the brackets.

There are \(O_m(1)\) recursive calls per node and logarithmic depth in \(P+1\). Log and exp require \(O(P)\) terms and polynomially many guard bits, since \(v_2(j!)<j\). Inverses of gates are adjoints. For a length-\(L\) word multiplied by \(5^L\), all power coefficients are bounded by \(5^L\) by Parseval and column unitarity. All intermediate and final exact rational matrices thus have polynomial bit length. Profinite Solovay–Kitaev methods already employ such precision recursions. Here the explicit gates and bracket count bound the cost as the cyclotomic degree grows. [Bradford, *New uniform diameter bounds in pro-p groups*](https://ems.press/journals/ggd/articles/15661)

## Applying the word to the entire source

The one-row compiler maps a rank-\(r\) source to \(L_H\subset R^m,\ m=r+1\), at \(Q=2^t\) and recovers an original minimizer from each graph minimizer. The last track is the sum of the preceding tracks times their respective multipliers \(H_j\) modulo \(Q\). Use the compiler's freedom of precision to prescribe \(H_j=1\bmod 2^k\) with \(k\ge4v_2(m)+8\). The reference \(L_0\) has all multipliers one and splits into \(n\) identical ordinary site lattices of dimension \(m\). These preparations have polynomial bit cost at fixed rank. [Compiler and effective local isometries](../../SCALAR_GRAPH_FRAME_INDEX.md)

Let \(P_0=v_0v_0^*/m\) project onto the reference normal \(v_0=(-1,\ldots,-1,1)^\mathsf T\), and put \(b=v_2(m)\). The cited projector construction gives a local unitary \(U_0\) carrying the original graph to the reference, with \(U_0-I\in2^{k-3b-1}M_m(\mathcal O)\). In that construction the preliminary \(T\) differs from \(I\) by \(2^{k-3b}\), and the inverse square root of \(T^*T\) loses at most one bit at that depth. Put \(c=(\det U_0)^{-1}\). The correction \(I+(c-1)P_0\) is unitary of determinant \(c\), stabilizes the reference by scaling its normal by a unit, and loses at most \(b\) bits in its difference from \(I\). Thus \(U=(I+(c-1)P_0)U_0\) is special unitary and is the identity modulo four. The compiler's polynomial precision estimates and \(O_m(1)\) guard bits suffice.

Synthesize \(V=U\bmod Q\). Let \(d=5^h\) be a common denominator of \(V\), and \(A=dV\). Then
\[
 A^*A=d^2I,\qquad A L_H=L_0\cap A R^m,\qquad
 d^2 L_0\subseteq A L_H\subseteq L_0,\qquad [L_0:A L_H]=d^{mn}.
\]
At two, \(V\) carries the whole graph to the reference by reduction modulo \(Q\) and equality of local indices. At five, both original graphs are the ambient module. At every other odd prime, the graphs and both transported ambient modules agree. This proves the intersection formula. Applying \(A^*\) to \(L_0\) lands in \(L_H\), which proves the left inclusion. The index follows from the similarity and equal covolumes. Every word and every tie is preserved. An output \(z\) returns \(A^*z/d^2\) in original graph coordinates.

In the standard systematic basis \(B_0\) of \(L_0\) the target is an explicitly computed \(C\subset R^m\) containing \(d^2R^m\). Its metric is the same constant Gram \(B_0^*B_0\) at every coefficient site. All variable congruences are at the primes above five. There is one prime above five in the real subfield and two conjugate primes of residue degree \(n/2\) in the CM field: the order of \(5\bmod 2n\) is \(n/2\), and \(-1\notin\langle5\rangle\). This includes \(n=2\).

## The two-track residue and its remaining search cost

When \(m=2\) take \(d\) minimal. If \(d=1\), the original graph is isometric to the reference. Otherwise the entries of \(A\) are \(a,b,-\bar b,\bar a\). If all four vanished at one prime above five, all four would vanish at the conjugate prime, contradicting minimality. At both primes the first Smith exponent is zero and the other is \(2h\), since \(\det A=d^2\). The matrix \(B_0\) is invertible there. Thus \(C\bmod d^2R^2\) is a direct-summand line on each local factor. An ordinary shear \(x'=x+jy,\ y'=y\) for some \(j\in\{0,1,2\}\) makes projection onto \(x'\) an isomorphism: each residue field excludes at most one of these choices. Normal forms test the shear and find the systematic slope by lifting \(x'=1\). In this chart the common site metric is a positive binary integral Gram \(G\).

All Hermitian products in \(A L_H\) belong to \(d^2R\). Hence the line is totally isotropic for \(G\bmod d^2\). Its projection at the conjugate prime is determined by the orthogonal complement of its projection at the first prime, because \(G\) is invertible at five. Each residue field already has \(5^{n/2}\) elements. The reduction computes the full line and the gate word. Selecting a residue on that line that minimizes the coupled integral cost remains open.

The conductor involution \(\zeta\mapsto-\zeta\) fixes both primes above five for \(n\ge4\). Isotropy relates the two primes by complex conjugation. A supplied gate can have a residual line that moves under the conductor involution even at the first five-adic digit. Thus using a half-degree child requires a symmetry or another argument that retains a minimum of the intersection. The subfield algorithm of Porter, Mendelsohn and Ling tests the decomposition of the module's pseudo-basis, which includes its field vectors as well as its coefficient ideals. [Independent transport and descent audit](FIXED_FIVE_TRANSPORT_AUDIT.md) · [Subfield algorithms, §6](https://arxiv.org/abs/2105.03219)

For two tracks, every written gate factors into integral matrices of squared scale five. Normalized prefixes give every simultaneous truncation at the two primes, with an integral similarity at each level. Their difference fibers admit exact polynomial-bit completion. [Simultaneous tower](FIVE_ADIC_JOINT_TOWER.md) and [exact one-digit minima](FIVE_ADIC_ONE_DIGIT_MINIMA.md).

The normalized Hermitian squared length at five admits every local real profile, even with the computed line imposed. Write \(F=K^+\). At five the CM order is \(\mathcal O_{F,5}\times\mathcal O_{F,5}\), with conjugation interchanging the factors. For an arbitrary real residue \(\alpha\bmod5^j\), the element \(b=(\alpha,1)\) has \(b\bar b=\alpha\). The original graph is locally the full ambient module there. Lift \((b,0,\ldots,0)\bmod5^j\) into \(L_H\) by its systematic basis, which is invertible at five, and apply \(A\). The resulting integral word has normalized Hermitian squared length \(\alpha\bmod5^j\) after division by \(d^2\). The two split idempotents are computed from the roots of \(i^2=-1\) in \(\mathbb Z_5\). This costs polynomially many bit operations and supplies no Archimedean cap on the constructed word.

Since \(\mu(L_0)=2\) for \(Q\ge2\), the inclusion above gives \(\mu(L_H)\le 2d^2\). Every transport to this reference of a large-minimum graph therefore requires a large numerical denominator. Even \(m=2,\ Q=T^2,\ H=T+1\) with \(T\) large dyadic suffices: an input of norm below \(T/4\) has its product by \(T+1\) coefficientwise below \(Q/2\), so an output also below \(T/4\) forces zero. Thus \(d\ge T/\sqrt{32}\). Taking \(2^k\mid T\) satisfies the preparation. This family is easy by ordinary planar reduction and bounds only the numerical denominator.

A finite check at degree four synthesized an independently specified special unitary through 16 bits and lifted it by two brackets to 21 bits. The degree-two, modulus-16 graph check enumerated all minimizing words on both sides of an exact gate transport, including all ties. These checks exercise finite arithmetic and the scaled readout. The precision and rank bounds above follow from the proof. [Verification program](../../../code/research-audits/dyadic-single-row/five-gate-check/verify.py) · [Recorded results](../../../code/research-audits/dyadic-single-row/five-gate-check/result.txt)
