# Closest-vector correction using a quadratic symmetry

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), with scalar isometry \(J\) given by \(\zeta_{2n}\). Equivariantly and isometrically embed the rational span \(W=KL\) of a rank-\(r\) lattice in a rational metric space over \(K\). Supply an ambient rational isometric involution \(T\) with \(TJ=-JT\). It may preserve a larger lattice while failing to preserve \(L\).

## An exact affine correction

Put \(P_\pm=(1\pm T)/2\), \(A=P_+L\), and \(C=L\cap\ker P_+\). Both lattices have the lower-ring action \(J^2\). For \(0\ne s\in A\), use integer linear algebra to choose \(x_s\in L\) with \(P_+x_s=s\). All original lifts are \(x_s+C\). Orthogonality gives their least squared energy

\[
                q(s)+\operatorname{dist}_q(s-x_s,C)^2.
\]

Adding a closest lattice point to \(x_s\) gives an original witness. If necessary, project the target onto the span of \(C\) and restore the known squared perpendicular length. The zero fiber uses nonzero SVP in \(C\) when \(C\ne0\).

Cover all nonzero \(s\) of energy strictly below \(t\), up to the lower scalar rotations. Price these fibers and the pure case. If the best returned energy \(U\) satisfies **\(U\le2t\)**, it is the global minimum. A cheaper mixed word would have a component of energy less than \(t\). If this is the negative component, \(P_+J=JP_-\) puts it in the positive projection after rotating the original word. The same rotation covers pure positive words. With a known incumbent, exact tests excluding all strict improvements suffice.

## Counting the dimensions

Put \(D=W\cap TW\), of \(K\)-rank \(k\). Semilinearity makes \(D\) a \(T\)-stable \(K\)-space. A vector \(x\in W\) with \(Tx=-x\) belongs to \(TW\), so \(\ker(P_+|_W)\) is exactly the negative eigenspace of \(D\). Its two eigenspaces have the same dimension since \(J\) exchanges them. Rationality and fullness give

\[
    \operatorname{rank}_{\mathbb Z}C=nk/2,\qquad
    \operatorname{rank}_{\mathbb Z}A=nr-nk/2.
\]

At rank one, \(TW=W\) gives a half-degree correction even if \(TL\ne L\). When \(TW\ne W\), \(P_+|_W\) is injective and the projected search retains dimension \(n\). Its exact transported energy is \(q(s)+q(P_-(P_+|_W)^{-1}s)\).

## Two choices of extension

For the usual dyadic scalar extension, take \(\xi^2=\zeta\). The relative integral basis \(1,\xi\) gives \(L\oplus\xi L\), also for projective \(L\). With the extended normalized trace metric, \(q'(a+\xi b)=q(a)+q(b)\). The deck involution fixes \(\zeta\), so its fixed part with its metric gives back \(L,q\).

There is a different symmetry upstairs which gives the intended smaller target on the native coefficient lattice. In \(K'=\mathbb Q(\xi)\), with \(\xi\) of order \(4n\), take \(g(\xi)=\xi^{1+n}\). Since \((1+n)^2\equiv1+2n\bmod 4n\), \(g\) has order four and \(g^2\) is the deck involution. On the original field \(g(\zeta)=-\zeta\), and the fixed field of \(g\) is \(F=\mathbb Q(\zeta^2)\). The full ambient coefficient lattice \(\mathbb Z[\xi]\) has this isometry integrally. Its fixed lattice is \(\mathcal O_F\) with shortest word \(1\), and its group-average projection on an embedded original word \(a+\zeta b\) is exactly \(a\). Thus the unit-component correction below is literally obtained from a shortest fixed word in a quadratic extension. It uses the ambient coefficient ring and enforces the original ideal condition in the affine call.

There is a literal quadratic extension restoring the old metric symmetry at rank one. Write \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\) and \(\sigma\zeta=-\zeta\). When \(d=\sqrt{\alpha\,\sigma\alpha}\notin K\), let \(E=K(d)\). Extend \(\sigma\) and complex conjugation to fix \(d\). Set \(c=d/\alpha\). Then \(c\bar c=\sigma\alpha/\alpha\), \(c\sigma c=1\), and \(T=c\sigma\) is an isometric involution for the normalized trace metric of weight \(\alpha\) on \(E\). The lattice \(I\oplus c\sigma I\) is stable under \(T\). Its summands are orthogonal since \(\operatorname{Tr}_{E/K}c=0\). Its fixed vectors \(x+c\sigma x\) have energy \(2q(x)\) and form a lattice of integer dimension \(n\). This is a full lattice in the field and a module over the original integer ring. Stability under the entire maximal order of \(E\) would require a separate check. The field \(E\) need not be dyadic cyclotomic.

## A computed half-degree target

In coefficient norm write \(f=a(Y)+Xb(Y)\), \(Y=X^2\), and impose \(f(\omega)=0\bmod p\), where \(\omega\) has order \(2n\). The symmetric ambient coefficient lattice has the involution \(X\mapsto-X\). Set \(\theta=\omega^2\) and \(J_0=\ker(\operatorname{ev}_\theta)\) in the half-degree ring. The shortest ambient components are the signed monomials. If either component of a mixed word is a signed monomial, scalar rotation makes \(b=1\). One prescribed affine query then suffices to find the best such word: minimize \(q(a)\) with \(a(\theta)=-\omega\bmod p\). For any lift \(u\) of \(-\omega\), return \(a=u-c_0\), where \(c_0\) is a closest point in \(J_0\) to \(u\). Every unsearched mixed word costs at least four.

* At \(n=64,p=67073,\omega=1266\), \(a=-Y^2-Y^{12}-Y^{21}\) has residue \(65807=-\omega\bmod p\) and squared energy three. Enumerating signed half-words of weights one through three finds no cheaper representative and no nonzero pure word through energy three. These exhaust the nonzero half-words in this range. Thus \(a(X^2)+X\) certifies the original minimum four using one degree-32 target and the pure threshold check. [Independent complete-shell replay](../code/experiments/native_cofactor.py)
* At \(n=8,p=193,\omega=64\), enumerating the eight-dimensional integer ball through squared energy five gives sixteen nonzero members of the prime ideal. All have energy five and component energies two and three. One is \(1+X+X^2+X^4-X^5\). Every unit-component query misses the minimum. Including the energy-two projected shell covers it, with \(t=3\).
* The dependence on the prime appears even at the **same degree and minimum** as the first example. At \(n=64,p=70529,\omega=60389\), a minimum is \(1+X^{29}+X^{33}-X^{44}\). To check the entire shell through energy four, rotate any signed support to have constant coefficient \(+1\). Enumerating its remaining at most three signed positions gives zero hits below weight four and four normalized hits at weight four. The nonconstant supports are \((4,15,35),(11,31,60),(20,49,53),(29,33,44)\). Each has two odd indices. The only remaining shapes, signed coefficient-two monomials, have nonzero residue. Every minimum therefore has component energies two and two. The first shell misses every minimum, and the second shell suffices.

The total work includes acquiring the projected list and solving its affine calls. On native primes with squared minimum \(\mu>n/64\), using only \(U\le2t\) in this coefficient chart forces \(t>n/128\). The binary half-words of weight \(\lfloor n/256\rfloor\) already give exponentially many projected points below this threshold, even after dividing by the root-orbit size. A uniform improvement would require a more selective way to cover jointly cheap components or another chart with a proved total cost. [Dense prime family](RAMIFIED_BLOCK_TRANSFER.md)
