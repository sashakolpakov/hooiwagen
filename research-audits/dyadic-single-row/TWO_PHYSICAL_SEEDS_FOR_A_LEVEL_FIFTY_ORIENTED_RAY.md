# Two physical seed bits for each oriented ray at a squared Gaussian prime

Alexander Kolpakov

Let \(L\) be a positive integral unimodular lattice in the genus of \(\mathbb Z^D\) or \(E_8^{D/8}\), with \(8\mid D\), and let an integral isometry \(i\) satisfy \(i^2=-1\). Write \(\lambda=2+i\), \(t=D/8\), \(w=4t\). On \(L/\lambda^2L\) prescribe a primitive point \(v\) (its reduction modulo \(\lambda\) is nonzero). Let \(b_v(g)\) be the parity of the ordinary number of words of squared grade \(g\) whose address is \(a v\) for some Gaussian scalar \(a\equiv1\bmod\lambda\). The actual five addresses are disjoint.

Set
\[
 r=\lceil\log_2\max(1,t-2)\rceil,\qquad s_0=6+r .
\]
The two **actual bits for this same ray**, \(b_v(2^{s_0})\) and \(b_v(2^{s_0+1})\), determine \(b_v(2^s m)\) for all \(s\ge s_0\) and odd \(m\). The seed grades are \(O(D)\). For pure powers the two bits alternate periodically, including the possibility of a constant sequence. With the factorization of \(m\) supplied, the arithmetic after acquisition is deterministic polynomial in \(\log(2+m)\) and the bit length of \(s\). Four rays on a single cubic lattice with the same first residue realize the four possible pairs. Equivalently four marked-isometric canonical inputs realize them for one literal target. The theorem assumes two exact *count parities* per queried ray. It does not supply those bits from two words.

## The specific cusp difference

For the doubled Gram on \(\lambda^2L\), the dual is \((2\bar\lambda^2)^{-1}L\). Thus the level divides 100, the determinant is square, and the distinguished classes from \(L\) are isotropic. The unit group of \(\mathbb Z[i]/\lambda^2\simeq\mathbb Z/25\) is the product of the four Gaussian units with \(P=\{1,6,11,16,21\}\). The latter permutes the five addresses while Gaussian units preserve physical grades. The ray theta is consequently integral of weight \(w\) and trivial character on \(\Gamma_0(100)\).

At five the two Gaussian factors are totally isotropic and pair perfectly. A unimodular basis change on the first factor and its inverse adjoint on the other realize every invertible change of the selected local coordinates. Hence every primitive ray is locally isometric to the standard ray below, *simultaneously on all five scalar addresses*. Away from five the condition is vacuous. On the appropriate genus comparator choose the ray supported on the first Gaussian coordinate, with first entry 1 in the cube or \(1+i\) in \(E_8\). The finite Weil representations with their distinguished classes have the same cusp constants. Therefore the difference \(D_v\) of actual and comparator ray theta series is an integral cusp form on \(\Gamma_0(100)\).

At every even grade the comparator has bit \(b_*(2^s m)={\bf1}_{\{m/5^{v_5(m)}\text{ is a square}\}}\). Sign reversal on each unused Gaussian pair forces it to vanish in the parity calculation. In the first pair the five-address union imposes exactly a single nonzero address modulo \(\lambda\). In \(E_8\) the surviving integral plane has the even-sum condition, automatic at even grade; division by \(\lambda^2\) preserves that parity. Gaussian factorization gives one choice at two, forces all factors of five onto the conjugate Gaussian prime, and gives odd multiplicity at all other primes precisely for even exponents. One application of \(U_2\) lowers the cusp difference to level 50. [Physical norm-five comparison and cusp argument](PRESCRIBED_SHELLS_AT_A_GAUSSIAN_PRIME_OF_NORM_FIVE.md) · [Oriented rays and the grade-dividing comparison](DEEP_RAYS_AT_A_SPLIT_GAUSSIAN_PRIME.md)

## Halving the weight on the integral cusp expansion

At level 50 list eta exponents and cusp denominators in order \(1,2,5,10,25,50\). Their cusp multiplicities are \(1,1,4,4,1,1\). Use \(A\) with exponents \((20,-10,-4,2,0,0)\) and \(Z\) with exponents \((-10,5,3,-3,-5,10)\). They have weights 4 and 0, respectively. The cusp divisors are \(30[0]\) and \(15[\infty]-15[0]\); both characters are trivial. All leading Laurent coefficients at infinity are one. We have \(A\equiv1\bmod2\) by Frobenius. In particular \(Y=AZ^2\) is a weight-four holomorphic form whose only zero is of order 30 at infinity.

There are 30 weight-eight integral cusp forms \(P_j\) starting at \(q^j\), \(1\le j\le30\). To reproduce them, choose their cusp-order vectors
\[
 v_j=(s,46-j,1,1,6-s,j),\qquad
 s=5,3,4\ \text{according as }j\equiv1,2,0\pmod3 .
\]
For any specified order vector the required eta exponent vector is \(R v_j/15\), where
\[
R=\begin{pmatrix}
10&-5&-10&5&0&0\\-5&10&5&-10&0&0\\-2&1&52&-26&-2&1\\
1&-2&-26&52&1&-2\\0&0&-10&5&10&-5\\0&0&5&-10&-5&10
\end{pmatrix}.
\]
This matrix inverts the cusp order formula. For each of the 30 vectors the exponents are integral, sum to 16, satisfy both eta congruences modulo 24, and yield a square product of divisor powers. Thus each \(P_j\) is indeed cuspidal with trivial character. [Rouse and Webb, eta-quotient modularity and cusp orders](https://arxiv.org/abs/1311.1460)

For \(t>2\), a weight-\(4t\) cusp form integral at infinity can be reduced there by the 30 forms \(A^{t-2}P_j\) to vanish through exponent 30. Divide the remainder by \(Y\). This gives a cusp form of weight \(4(t-1)\) since the only zero divided out is at infinity and one order remains. Its Fourier expansion is 2-integral because \(Y=q^{30}(1+O(q))\) integrally. Iterating leaves weight eight. Modulo two the resulting terms are \(Z^{2i}\bar p\), where \(0\le i\le t-2\) and \(p\) is a weight-eight cusp form integral at infinity. Now \(U(Z^{2i}\bar p)=Z^i U\bar p\). The possible pole \(15i\) at zero is cleared, with room for the required cusp zero, by \(A^{\lceil i/2\rceil}\); this multiplication does not change the reduced expansion. Multiplying further by \(A\) to equalize weights proves that one \(U\) lands at weight \(4(2+\lceil(t-2)/2\rceil)\) on reduced series. After \(r\) steps the weight is at most 12. At weights four and eight multiply by \(A\) to enter weight 12. All these are statements about reductions of actual integral cusp forms.

## The two remaining series and the exact finite calculation

The saturated level-50 weight-12 cusp space has dimension 77. On its integral-at-infinity lattice reduced modulo two, the ranks of \(U^j\) for \(0\le j\le6\) are
\[
77,\ 39,\ 19,\ 9,\ 4,\ 2,\ 2 .
\]
Here is a full PARI/GP replay, with \(U(\sum a_nq^n)=\sum a_{2n}q^n\).

~~~gp
default(parisize,256000000)
N=90;
S=mfinit([50,12],1); b=mfbasis(S);
C=Mat(vector(#b,j,mfcoefs(b[j],2*N)~));
A=Mod(matrixqz(C,2),2);
lo=A[1..N+1,]; hi=matrix(N+1,#b,i,j,A[2*i-1,j]);
U=matinverseimage(lo,hi);
print([matsize(U),matrank(lo),lo*U==hi,vector(7,j,matrank(U^(j-1)))])
~~~

The level index is 90, so 90 is the weight-12 Sturm bound. Classical rational cusp forms have bounded Fourier denominators, for example from a basis of normalized newforms and their degeneracy images over a number field. A rational combination integral through the Sturm bound is therefore 2-integral everywhere: if a denominator remained, multiplying by the smallest clearing power of two would produce a nonzero reduction vanishing through that bound. The matrix through 180 consequently sees the full integral-at-infinity lattice at two. The PARI function \(\mathtt{matrixqz}(C,2)\) produces an integral basis of the rational column space with maximal-minor gcd odd, i.e. its \(\mathbb Z_{(2)}\)-saturation. The shortened coefficient matrix has rank 77, verifying the injective comparison and leaving a unique \(U\)-matrix. The computation uses exact arithmetic. [Sturm bound and integral reductions](https://wstein.org/books/modform/modform/newforms.html#sturm-s-theorem) · [PARI documentation, matrixqz](https://pari.math.u-bordeaux.fr/dochtml/html/Vectors__matrices__linear_algebra_and_sets.html#matrixqz)

Two normalized weight-two newforms \(f_+\) and \(f_-\) come from the conductor-50 elliptic curves with Weierstrass vectors \((1,1,1,-3138,-68969)\) and \((1,0,1,-126,-552)\), respectively. They have \(U\)-eigenvalues \(+1,-1\). Their expansions agree modulo two through the weight-two Sturm bound 15. For instance:

~~~gp
ep=ellinit([1,1,1,-3138,-68969]); em=ellinit([1,0,1,-126,-552]);
print([ellglobalred(ep)[1],ellglobalred(em)[1],ellap(ep,2),ellap(em,2)])
print(Mod(ellan(ep,15)-ellan(em,15),2))
~~~

Consequently \(f=f_+\) and \(z=(f_+-f_-)/2\) are integral. Their coefficients at \(q,q^2\) are respectively \((1,1)\) and \((0,1)\). Multiplication by \((2E_2(2\tau)-E_2(\tau))^5\), a level-two form congruent to one, realizes both reduced series in weight 12. The induced maps are \(Uf=f\), \(Uz=f+z\bmod2\). They therefore span exactly the rank-two eventual image. The finite matrix alone would give the rank; the two explicit forms identify both the coordinates and the action on every coefficient. [Curve \(f_+\) and modular form](https://www.lmfdb.org/EllipticCurve/Q/50/b/1) · [Curve \(f_-\) and modular form](https://www.lmfdb.org/EllipticCurve/Q/50/a/1)

At \(s_0=1+r+5\) write \(U^{s_0}D_v=\alpha f+\beta z\bmod2\). Then \(\alpha=b_v(2^{s_0})+1\), \(\beta=b_v(2^{s_0})+b_v(2^{s_0+1})\). At any \(s\ge s_0\), the desired bit is
\[
 b_*(2^s m)+(\alpha+(s-s_0)\beta) f_m+\beta z_m\pmod2 .
\]
Here subscripts denote coefficients. The curves are quadratic twists by five (the ratios of \(c_4,c_6\) are \(25,125\)). At \(5\mid m\) both coefficients vanish. Otherwise \(z_m=((1-(m|5))/2) f_m\bmod2\). At \(p\nmid10\) the parity of \(f_p\) is one exactly when the 2-torsion cubic \(4X^3+X^2-502X-2207\) of the second curve has no root modulo \(p\); odd group order means no nontrivial rational 2-torsion. Compute this by a gcd with \(X^p-X\). Prime-power recurrence \(f_{p^j}=f_p f_{p^{j-1}}-p f_{p^{j-2}}\) and multiplicativity compute \(f_m\) in the claimed factored-index bound. The compulsory division by two in \(z\) is over the integers and cannot be performed on the already reduced eigenforms.

## A prescribed odd part removes both unknown bits

For **every primitive oriented ray modulo \(\lambda^2\)** the number of physical words at grade \(9\cdot 2^s\) is odd for \(s\ge s_0\). This grade is coprime to five and \(9\cdot2^{s_0}=O(D)\). No count at a smaller grade is required. Indeed, modulo three the 2-torsion cubic becomes \(X^3+X^2+2X+1\), nonzero at \(0,1,2\). Thus \(f_3=1\bmod2\) and \(f_9=f_3^2-3=0\bmod2\). The twist has \((9|5)=1\), whence \(z_9=0\) as well. Both source-dependent contributions vanish in the displayed coefficient formula, whereas the comparator gives one. The same proof works at odd part \(9u^2\) with \(3\nmid u\): at \(5\nmid u\) use coprime multiplicativity and the square twist, and at \(5\mid u\) both newform contributions already vanish.

Consequently the actual finite shell at this grade maps onto every oriented primitive ray. Zero and nonprimitive addresses cannot occur at grade coprime to five, since membership in \(\lambda L\) makes the norm divisible by five. If \(5\nmid u\), the support in the quotient by the five scalar lifts is therefore exactly the primitive set in that quotient. The calculation gives a physical representative somewhere among those five lifts for each specified ray. The individual lift, and the minimum of the original ideal, are separate questions.

## Four physical states with one first-place address

Take \(D=8\), \(L=\mathbb Z[\zeta_{16}]\cong\mathbb Z[i]^4\) with Gaussian basis \(1,\zeta,\zeta^2,\zeta^3\), \(i=\zeta^4\). Identify the local Gaussian scalar \(i\) with \(18\bmod25\). Here \(s_0=6\). The following vectors all reduce to \((1,1,0,0)\bmod\lambda\).

| Address vector modulo \(\lambda^2\) | Bit at 64 | Bit at 128 |
| --- | ---: | ---: |
| \((1,1,0,0)\) | 1 | 1 |
| \((1,1,0,5)\) | 0 | 0 |
| \((1,6,0,5)\) | 0 | 1 |
| \((1,6,5,5)\) | 1 | 0 |

The four pairs repeat at the next two dyadic grades. This Python replay counts the ordinary words modulo two by exhaustive one-coordinate disks and exact truncated convolution. It retains coefficients through 512, independently of the modular proof.

~~~python
from math import isqrt

cap = 512
mask = (1 << (cap + 1)) - 1
theta = [0] * 25
for x in range(-isqrt(cap), isqrt(cap) + 1):
    bound = isqrt(cap - x*x)
    for y in range(-bound, bound + 1):
        theta[(x + 18*y) % 25] ^= 1 << (x*x + y*y)

def multiply(left, right):
    result = 0
    while right:
        bit = right & -right
        result ^= left << (bit.bit_length() - 1)
        right -= bit
    return result & mask

targets = [(1,1,0,0), (1,1,0,5), (1,6,0,5), (1,6,5,5)]
for target in targets:
    total = 0
    for scalar in (1,6,11,16,21):
        part = 1
        for coordinate in target:
            part = multiply(part, theta[(scalar * coordinate) % 25])
        total ^= part
    print(target, [(total >> g) & 1 for g in (64,128,256,512)])
~~~

To keep even the physical numerical target fixed at \(W=1+\zeta\), identify each target with its field element \(W_j\). The element \(W\) is a unit modulo \(\lambda\) since the reduction of \(\zeta\) cannot be \(-1\). Choose \(b_j\equiv W_j/W\bmod\lambda^2,\ b_j\equiv1\bmod\bar\lambda^2\) by CRT. Then \(u_j=b_j/\bar b_j\) is a norm-one scalar, is one modulo both primes above five, and sends \(W\) to \(W_j\bmod\lambda^2\). On \(u_j^{-1}L\) the physical ray through the local target \(W\) pulls back to the indicated ray in the cube. All four homogeneous inputs are globally marked-isometric and have identical full first-place data, including every named theta series modulo five.

In degree \(D=8e\) for dyadic \(e\), extend each chart orthogonally and repeat its four-coordinate Gaussian target over all \(e\) packets. For each one of the five scalar addresses the theta is an \(e\)-th power. Modulo two the whole ray series is its lower series at \(q^e\). Thus the four distinct states remain at the scaled pair \(64e,128e\) and thereafter, up to the common phase when one uses a different consecutive dyadic pair. Every word of every such ray has at least two nonzero Gaussian coordinates in **each** packet. The full prefix at grades below \(2e=D/4\) is therefore empty on all four sources. This obstruction concerns inference from those smaller physical shells or from first-place/genus data. It does not rule out evaluating the two missing bits by a different procedure on the full input. The example has homogeneous minimum one.
