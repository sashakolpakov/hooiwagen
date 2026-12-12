# Affine conductor cuts for growing native minima

For every dyadic degree \(n=2m\ge4\) and integer \(a\ge2\), an input-computed affine conductor reflection selects a class containing a shortest word of \((a-X)R\), where \(R=\mathbb Z[X]/(X^n+1)\). The two ordinary child CVPs have exact squared costs \(1\) and \(a^2\). Both admit further optimum-preserving cuts down to degree one. The shortest word has squared cost \(a^2+1\), so its energy can be exponential in the bit length of the base. Its distinct reflected partner attains the lowest possible cost among **all** affine translates with linear part \(\sigma X=-X\). [Base-two construction](TRANSLATED_CONDUCTOR_EXAMPLES.md) · [Standard-library replay](../code/experiments/growing_base_affine_folds.py)

## The input shift and its two child targets

For a general split prime the input can also be searched for a rational slope \(a/b\) for which the index \((a^n+b^n)/p\) is small. A separate construction obtains the best binomial of this type and computes a winning pair of child residues by eliminating the alternate coordinates of an integer cycle. [Rational-binomial selector](RATIONAL_BINOMIAL_TARGETS.md)

Put \(N=a^n+1\), \(Y=X^2\), \(S=\mathbb Z[Y]/(Y^m+1)\), and \(P=(a-X)R\). Evaluation at \(a\) identifies \(R/P\) with \(\mathbb Z/N\). Write \(q\) for squared coefficient length. For \(u\ne0\),
\[
 q((a-X)u)=(a-1)^2q(u)+a\,q((1-X)u)\ge (a-1)^2+2a=a^2+1.
\]
The second squared length is positive and even, since the sum of the coefficients of \((1-X)u\) is even. Equality forces \(q(u)=1\), and every signed monomial attains it. Thus the complete first shell consists of signed rotations of \(a-X\).

Read \(a,n\) from the input and set
\[
 t(Y)=1+(a^2-2a)Y^{m-1},\qquad A(x)=\sigma x+Xt(Y).
\]
This is an affine involution. In an original native word \(u(Y)+Xv(Y)\) it replaces \(v\) by \(t-v\). With \(\eta=a^2\bmod N\), substitution and \(a^n=-1\bmod N\) give \(t(\eta)=2a^{-1}\bmod N\). Admission of both endpoints in \(P\) is equivalent to
\[
 u(\eta)+a v(\eta)=0,\qquad 2v(\eta)=t(\eta)\pmod N .
\]
The class \(u(\eta)=-1,\ v(\eta)=a^{-1}\) always solves these equations. If \(N\) is even, the second solution has \(v(\eta)=a^{-1}+N/2\), with \(u(\eta)=-a v(\eta)\). Select the first solution directly. Its physical lift below attains the universal lower bound, which proves that dropping the other solution preserves the optimum.

The two child words \(u=-1\) and \(v=-aY^{m-1}\) give
\[
 f=-1-aX^{n-1},\qquad A(f)=-1+X+(a^2-a)X^{n-1}.
\]
Their squared costs are \(a^2+1\) and \((a^2-a)^2+2\), respectively. This family uses the ordinary original-energy child objectives in the selected affine class.

## Recursing without scanning residues or energies

At degree \(h\) the even and odd paths have current base \(s\ge a^2\), with \(s^h+1=N\), and targets \(-1\) and \(-a s^{h-1}\) modulo \(N\). The even target has cost one. On the odd path, \(a s^{h-1}\le N/2\). Any word \(w\) of cost at most \(a^2-1\) has
\[
 |w(s)|\le\sqrt{(a^2-1)\sum_{j<h}s^{2j}}<a s^{h-1},
\]
since \(s^2>a^2\). It cannot represent the odd target. The monomial \(-aT^{h-1}\) attains cost \(a^2\).

To halve \(h>1\), write \(w=w_0(T^2)+Tw_1(T^2)\), with \(\tau T=-T\). On the even path intersect the target class with its \(\tau\)-image and choose \(w_1=0\). On the odd path intersect with its \(-\tau\)-image and choose \(w_0=0\). The new targets at base \(s^2\) are respectively \(-1\) and \(-a(s^2)^{h/2-1}\). The same lower bounds apply, including when the modulus is even. At \(h=1\) choose the centered integer. The procedure follows two paths of logarithmic depth with polynomial bit cost in \(n+\log N\). It also applies when \(N\) is composite.

## How short can a distinct partner be?

Every involutive translate with linear part \(\sigma\) preserves the even coordinates, since its translation lies in \(XS\). If a minimum has odd block \(b=\pm vY^j\), its magnitude is \(v\in\{1,a\}\). A different native partner with the same even block has odd block \(b+d\) with \(0\ne d\in(a^2-Y)S\), by evaluation at \(a^2\). The minimum of this latter ideal is \(a^4+1\) by the same squared-length identity. Hence \(\|b+d\|>a^2-v\), and integrality gives \(q(b+d)\ge(a^2-v)^2+1\). Equality is attained by taking \(d\) to be the signed rotation of \(a^2-Y\) with leading coefficient opposite to \(b\). The smaller total, accounting for the even block as well, occurs at \(v=a\). It is precisely the displayed partner cost \((a^2-a)^2+2\).

A weaker bound applies to **every** affine involution whose linear part \(c\sigma\) is an isometry for the coefficient metric. For distinct paired native endpoints their displacement \(d\in P\) satisfies \(c\sigma d=-d\), so \(d\bar d\in\mathbb Q(Y)^+\). Every odd \(\ell^e\parallel N\) sees \(a\) of order \(2n\) modulo \(\ell\), since \(n\) is a power of two. The ideal \((a-X)\) has exponent \(e\) at the evaluation prime \(Q\) over \(\ell\), as it vanishes at just that site and has norm \(N\). Thus \(d\bar d\) vanishes to exponent at least \(e\) at \(Q,\bar Q,\sigma Q,\sigma\bar Q\), four distinct sites. This gives \(\ell^{2e}\mid |Nd|\). If \(a\) is odd, \(v_2(N)=1\). At the unique dyadic prime, \(v_{1-X}(d)\ge1\) and \(2v_{1-X}(d)=v_{1-X}(d\bar d)\) is divisible by four, the ramification degree over \(\mathbb Q(Y)^+\). Hence \(4\mid |Nd|\) in this case. In all cases \(N^2\mid |Nd|\), so trace AM–GM gives \(q(d)\ge N^{4/n}>a^4\). The sharp integral displacement bound \(q(d)\ge a^4+1\) is attained by \(d=a^2-X^2\), for example with linear part \(-\sigma\) and endpoints \(0,d\). For a shortest first endpoint, the triangle inequality therefore gives the partner lower bound \((\sqrt{a^4+1}-\sqrt{a^2+1})^2\). An affine class can retain a minimum even as every genuine reflected partner becomes expensive.

## A prime where the centered child also succeeds

On the previously studied \(n=64,p=67073,\omega=1266\) input, choose the left target \(-1\). To select a short shift, first solve the child target \(2/\omega=8053\) at \(\eta=\omega^2\). Through grade three it has the unique lift \(t=Y^2+Y^{17}+Y^{26}\). The affine reflection \(\sigma x+Xt\) now gives a unique right target \(1/\omega=37563\), whose shortest lift is \(b=Y+Y^{11}+Y^{20}\). The two original words \(-1+Xb\) and \(-1+X(t-b)\) have squared energies four and seven. This doubled-residue policy was tested on a known fixture with one monomial arm.

The symmetrized odd child minimizes \(q(b-t/2)\). Equivalently \(d=2b-t\) must vanish at \(\eta\) and have the prescribed coefficient parities \(d\equiv t\bmod2\). Conversely these conditions recover an admissible \(b\), since \(p\) is odd. Through \(q(d)\le15\), the three odd sites can take values \(\pm1,\pm3\), and the remaining nonzero sites take \(\pm2\). The replay checks all 248,736 such candidates. Just two are admitted, namely \(\pm(2b-t)\), both of squared cost 15. Checking their two physical orientations therefore returns the original minimum from the centered child as well. A separate exhaustive check excludes all 341,504 nonzero original words below energy four. [Earlier full first shell](GALOIS_UNIT_ARM_JOIN.md)
