# Selecting a target with a quadratic filter

On a degree-eight prime input, a three-coefficient filter discovered by LLL gives index 17. One prescribed residue above 17 then supplies an original minimizing word of full support. On the 244-bit example, the best rational binomial across all odd reorderings has a 716-bit index. A second construction works at varying dyadic degrees, with verified prime examples in degrees 16 and 32.

Throughout, \(R_n=\mathbb Z[X]/(X^n+1)\), \(n\) is dyadic, \(q\) is the sum of the coefficient squares, and \(P\) is the kernel of evaluation at a given root \(\omega\) of order \(2n\) modulo the input prime \(p\). For a polynomial \(g\) of degree below \(n\), write \(Ng=\operatorname{Res}(X^n+1,g)\).

## A nonzero coset at the odd cofactor 17

Take \(n=8\) and \(g=A+X+X^2\), where \(A\equiv5\bmod34\), \(A\ge200\), and \(Ng=17p\) for a prime \(p\ne17\). Require \(g(\omega)=0\bmod p\). Inverse coordinates \(w=g^{-1}x\) for \(x\in P\) comprise 17 cosets modulo \(R_n\), since \(gR_n\subset P\) and \([P:gR_n]=17\).

At 17 the two roots of \(g\) are 3 and 13. Only 3 has eighth power \(-1\), and its order is 16. For \(0\le j<17\), define a word \(c(j)\) of eight integers by
\[
                c_i(j)=\operatorname{center}_{17}(j\,3^{-i}).
\]
In the negacyclic ring modulo 17, \(g c(j)=0\): convolution multiplies the \(i\)-th uncentered reading by \(g(3)=0\), including at the boundary because \(3^8=-1\). Consequently \(x=g c(j)/17\) is integral. It vanishes at \(\omega\) modulo \(p\) since 17 is a \(p\)-unit. The first coefficients distinguish all 17 classes, proving that the displayed representatives exhaust the quotient.

For every \(j\ne0\), the absolute values of \(c_i(j)\) are \(1,\ldots,8\) in some order. Thus the unique Euclidean-closest representative in this inverse coset is \(w=c(j)/17\), of squared length \(204/289\). Any other representative has squared length at least \(204/289+1/17=221/289\), since the cheapest one-coordinate change costs \(1-2(8/17)\). A nonzero representative in the integral coset costs at least one. Multiplication by \(X+X^2\) has operator norm at most two, so
\[
       (A-2)\|w\| \le \|g w\|\le (A+2)\|w\| .
\]
For \(A\ge200\), \(221(A-2)^2>204(A+2)^2\). It follows that only the 16 centered representatives can attain the physical minimum. Multiplying by \(X\) permutes them transitively, by \(j\mapsto3j\bmod17\), so they all attain it.

In particular the input can use \(j=1\) throughout. Its signed array is \((1,6,2,-5,4,7,8,-3)\). At each physical split the chosen odd residue is obtained by evaluating the odd coefficients of \(g c(1)/17\) at the squared root. The corresponding even residue is the current target minus the current root times that odd residue. All coordinates are nonzero: \(|A c_i|\ge A\) and the sum of the two neighboring digit magnitudes is at most 16. Every proper child therefore has a nonzero complement. Replacing it by a cheaper word in its affine class would strictly improve an original nonzero word, so each named child is an ordinary CVP optimum. Here the coset arithmetic gives the complete word as well as its child labels.

## Recovering the quadratic from the native row

The algorithm starts with \(n,p,\omega\) alone. Reduce the three-dimensional lattice of coefficient triples of \(u=u_0+u_1X+u_2X^2\) with \(u(\omega)=0\bmod p\), using the usual \(3/4\)-LLL guarantee or stronger parameters. If a promised monic irreducible quadratic \(g\) is present, the first vector satisfies \(\|u\|\le2\|g\|\). For \(\deg u\le2\), the Sylvester determinant and Hadamard give
\[
      |\operatorname{Res}(g,u)|\le
      \|g\|^{\deg u}\|u\|^2\le4q(g)^2 .
\]
The resultant is divisible by \(p\) on the shared modular root. If \(p>4q(g)^2\) it is zero. Irreducibility over \(\mathbb Q\) forces \(g\mid u\); the degree bound makes the multiplier rational and the monic leading coefficient makes it an integer. Primitive normalization with positive leading coefficient therefore recovers \(g\) itself. Irreducibility for the index-17 family follows from its negative discriminant. The input can check the form, the resultant, the index and the needed inequalities after acquisition.

For this family the size condition actually holds at every specified \(A\): \(Ng\ge(A-2)^8\), hence \(p\ge(A-2)^8/17>4(A^2+2)^2\). To compute \(Ng\), reduce \(X^8+1\) modulo \(g\) to \(r+sX\) and use \(r^2-rs+As^2\). Only a primality hypothesis on this integer divided by 17 is made; infinitude of such primes is open.

## Excluding all low-index binomial reorderings

A primitive reordering sends the root to \(\omega^j\) for odd \(j\bmod16\). Replacing \(j\) by \(j+8\) changes sign, and replacing \(j\) by \(-j\) swaps numerator and denominator of a binomial slope after possible sign normalization. These operations preserve \(M=\max(|u|,|v|)\) and the binomial index \((u^8+v^8)/p\). Thus it suffices to consider \(j=1,3\).

Suppose \(u-v\omega^j=0\bmod p\). For a root \(\alpha\) of \(g\), \(\alpha\) is irrational, \(|\alpha|=\sqrt A\), and \(\alpha^3=A+(1-A)\alpha\) is also irrational. Thus \(u-vX^j\) has nonzero resultant with \(g\) for \(j=1,3\) and \((u,v)\ne(0,0)\). Its integer resultant is divisible by \(p\). Evaluation at the two complex roots gives
\[
  p\le M^2(1+A^{3/2})^2,\qquad
  \frac{u^8+v^8}{p}\ \ge\ \frac{p^3}{(1+A^{3/2})^8}.
\]
Since \(p=\Theta(A^8)\), this last lower bound is \(\Omega(A^{12})\). The width-two example separates the cost parameters even after testing every primitive reordering. Monomial prefactors do not affect a binomial's root condition. This comparison concerns the earlier binomial-index algorithm. [Rational binomial targets](RATIONAL_BINOMIAL_TARGETS.md)

## A second quadratic family with varying degree

For dyadic \(n\ge8\) and odd \(A\ge8n\), put
\[
       g=(A+1)-AX+X^2=(1-X)G,\qquad G=A+\sum_{j=2}^{n-1}X^j
       \quad\text{in }R_n .
\]
When \(p=|NG|\) is prime, \(GR_n=P\) at its unique residue root and \(gR_n\) has index two in \(P\). This follows directly from the norm index and the residue field of size \(p\); the non-dyadic root of \(X^n+1\) has order \(2n\). The shortest-vector statement on the ideal \(GR_n\) itself holds for every such \(A,n\), including composite norms.

For \(y\in R_n\), \(\|Gy\|\ge(A-(n-2))\|y\|\). Thus every \(y\) of squared length at least two costs at least \(2(A-(n-2))^2>A^2+n-2=q(G)\). The signed rotations of \(G\) give the full first shell. Here the half-integral inverse-coordinate representative is \((1+X+\cdots+X^{n-1})/2\), and division of the acquired \(g\) by \(1-X\) already gives the principal generator \(G\). This explains the source of the target for this specific family. Components can again be evaluated directly for every conductor split, using a zero component when its label and cost vanish.

The quadratic is irreducible: its discriminant \((A-2)^2-8\) lies strictly between \((A-3)^2\) and \((A-2)^2\). The singular-value estimate gives \(p\ge(A-(n-2))^n>4q(g)^2\), so the same three-dimensional input search recovers \(g\) here. The prime specializations below are verified individually.

## All affine CVPs under a root separation condition

There is a separate height bound for the general width-\(k\) transfer, where each of the \(h=[P:gR_n]\) inverse-coordinate cosets is priced. Suppose \(g\) is a written nonzero integral polynomial of degree \(k<n\), and every nonreal root has modulus outside the open annulus \(((1+1/L)^{-1},1+1/L)\) for some \(L\ge1\). Real roots are unrestricted.

At each halving replace \(g(T)\) by \(g(\sqrt Z)g(-\sqrt Z)\). This is an integral polynomial in \(Z\) of the same degree \(k\); its roots are squares of the preceding roots. Its absolute field norm is unchanged, and it vanishes at the squared native residue root. Real roots stay real; the modulus separation for nonreal roots persists. Use the unreduced polynomial for these statements and reduce it in the current field for its multiplication matrix. Thus the index remains \(h\) at every degree.

For real \(\alpha\) and \(\xi^d=-1\) at dyadic degree \(d\ge2\),
\[
   |\xi-\alpha|\ge\sin(\pi/d)\max(1,|\alpha|).
\]
For \(|\alpha|\le1\) use the imaginary part; for \(|\alpha|>1\) apply that bound after inversion on the unit circle. For any separated nonreal root the same inequality holds with \(1/(1+L)\) in place of the sine. Each factor also has upper bound \(2\max(1,|\alpha|)\). Since the negacyclic Fourier transform is unitary, the spectral condition number of the multiplication matrix is at most
\[
       \kappa\le[2\max\{\csc(\pi/d),\,1+L\}]^k .
\]
HNF or Smith form enumerates the \(h\) cosets of the zero-target ideal modulo the new filter ideal; translate them by the constant lift of any desired target. Write \(x=g w\) in one such coset. Rounding all \(w_i\) to representatives of magnitude at most one half gives a cap \(d\|g\|_{\rm op}^2/4\) for an ordinary affine call, while \(x=g\) supplies \(\|g\|_{\rm op}^2\) for nonzero zero-target search. Every needed \(w_i\) then belongs to a fixed translate of \(\mathbb Z\) and satisfies \(|w_i|\le\sqrt d\,\kappa\). The displayed bound can be enlarged to an integral function of \(d,k,L\) before scanning digits. This removes dependence of the alphabet size on coefficient height.

For \(d>k\) each physical output depends on \(k+1\) contiguous inverse digits, with negacyclic signs. Pin the first \(k\) inverse digits and retain the last \(k\) in the transfer. Include the wrap terms before minimizing. Store the original even and odd nonzero flags and one attaining odd residue alongside each minimizing entry, including at the wrapped outputs. This selects the full affine residue pair exactly as for binomials. For \(d\le k\) the entire inverse-coordinate box can be searched directly. Total work including the recursive affine calls is \(h(2n(1+L))^{O(k^2)}\) times a polynomial in the written bit length. This statement prices all **supplied or independently acquired** filters satisfying the separation condition. Arbitrary complex roots close to the unit circle can violate it. For width two and higher the transfer uses contiguous boundaries; there is no constant-width claim for eliminating all odd sites at once. [Native carry stencils](NATIVE_CARRY_STENCILS.md) · [Algebraic remainder fibers](ALGEBRAIC_REMAINDER_FIBERS.md)

## Exact replay

The replay takes the primes and roots as inputs, discovers the quadratic, and checks every mixed coset for the index-17 cases. It computes the exact optimal binomial index at every odd root using the previous planar selector. The displayed energy gaps and the inequalities above prove minimality without enumerating words through the enormous energy bound. The analytic target checks are implemented; the generic separated-root transfer uses the width-\(k\) algorithm just proved. FLINT's proved primality routine checks each supplied prime. The fixtures were found by scanning the displayed prime-producing expressions. [Executable replay](../code/experiments/quadratic_cofactor_targets.py) · [FLINT primality specification](https://flintlib.org/doc/fmpz/fmpz_is_prime.html)

| Degree | Prime bits | \(A\) | Index | Minimum | Filter energy | Best reordered binomial index bits |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 92 | 4119 | 17 | 11,976,600 | 16,966,163 | 260 |
| 8 | 244 | 2,147,483,899 | 17 | 3,255,308,538,933,286,720 | 4,611,687,096,464,242,203 | 716 |
| 16 | 193 | 4101 | 2 | 16,818,215 | 33,644,606 | |
| 32 | 324 | 1101 | 2 | 1,212,231 | 2,426,606 | |

For example, at the 244-bit prime the prescribed \(j=1\) returns coefficients \((126322582,757935494,252645165,-631612911,505290329,884258076,1010580659,-378967746)\). Its squared length is the second row's minimum. These large-height examples do not give a covering family for the dense native benchmark.

A bound using the complete field norm also handles nonreal roots arbitrarily close to the unit circle when the filter has sufficiently small Mahler measure. It includes an input-only search for the filter. [Mahler bound across the conductor tower](MAHLER_CONDUCTOR_TARGETS.md)

A written affine lower-field correction offers a different target source even when the filter ideal has a large index. [Lower-field correction to a longer row](LOWER_FIELD_QUOTIENT_MOVES.md)
