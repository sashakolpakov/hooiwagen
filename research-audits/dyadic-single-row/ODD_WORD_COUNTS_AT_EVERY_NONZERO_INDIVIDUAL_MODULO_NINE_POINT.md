# An odd number of words at each nonzero individual modulo-nine address

Let \(L\) be an integral unimodular lattice in the genus of the standard cube. Its ordinary dimension \(D\ge8\) is divisible by eight. Write \(q(x)=\langle x,x\rangle\). Given any **nonzero individual point** \(c\in L/9L\), one can compute an explicit \(g=O(D)\) for which the ordinary number of words of grade \(g\) at exactly that point is odd. This includes every canonical dyadic unary ideal \(I\bar I=R\) with its coefficient metric. The computation uses the written Gram, the address, and the following three arithmetic rules.

Put \(S=7+\lceil\log_2\max(1,D/4-3)\rceil\), or take \(S=5\) at \(D=8\). If the image \(c_0\in L/3L\) is nonzero, the bit is one at every grade in the appropriate row.

| \(q(c)\bmod9\) | Grade | Choice of \(s\) |
| --- | --- | --- |
| Any unit | \(73^2\,2^s\) | \(s\ge S\), matching \(q(c)\bmod9\) |
| 3 or 6 | \(3\cdot11^2\,2^s\) | \(s\ge S\), matching \(q(c)\bmod9\) |
| 0 | \(9\cdot11^2\,2^s\) | Any \(s\ge S\) |

The first row takes at most six successive \(s\) because 2 generates the units modulo nine. The second takes at most two. For \(c_0=0\) and \(c\ne0\), write \(c=3d\) with unique nonzero \(d\bmod3L\). Use nine times any of the linear grades with odd raw count for \(d+3L\), via the exact bijection \(x=3y\). At \(c=0\bmod9L\) negation pairs every nonzero word with its opposite, so no positive grade has odd raw count there. All the tests take polynomial time in the original bit lengths, including the binary grade if it is supplied. They establish occupancy at the indicated physical grades. Search for the words or for an original minimum requires additional information. [First ternary layer](PRESCRIBED_SHELLS_AT_EVERY_TERNARY_ADDRESS.md) · [Unit-norm individual points and the earlier isotropic scalar ray at level 162](THIRD_TERNARY_DIGITS_AT_ODD_PART_TWENTY_FIVE.md#total-depth-four-and-full-modulo-nine-points)

## The local comparison on individual points

The unit-norm row follows from the level-162 trivial-character comparison. The three points \(c,4c,7c\bmod9L\) have three distinct norm residues modulo nine. At a matching grade its proven odd ray coefficient is already the raw coefficient on \(c\).

Suppose \(c_0\ne0\) and \(3\mid q(c)\). Above \(c_0\) exactly \(3^{D-1}\) individual points have any specified lift of \(q(c_0)\) modulo nine, since varying the next digit adds the nonzero linear form \(2\langle c_0,\cdot\rangle\) to the next norm digit. Moreover, two such points \(x,x'\) with equal norms mod nine are locally isometric *as individual points*. To see this put \(d=(x'-x)/3\bmod3L\), so \(\langle d,c_0\rangle=0\bmod3\). Choose \(v\) with \(\langle v,c_0\rangle=1\bmod3\). Using arbitrary integral lifts of \(v,d\), set \(A=dv^*-vd^*\), where the star denotes the Gram functional. The rational 3-adic isometry \((1+3A/2)(1-3A/2)^{-1}\) agrees with \(1+3A\bmod9\). It sends \(x\) to \(x'\bmod9L\). At every other prime the congruence is vacuous.

The doubled Gram on \(9L\) has level dividing 324, square determinant, and every named integral point is an isotropic discriminant class. The Weil action therefore sends its theta component under a level-324 diamond to its scalar multiple, with identical theta series for opposite points. The single component is a modular form on the subgroup of \(\Gamma_0(324)\) with lower-right entry \(d\equiv\pm1\bmod9\). The difference \(F\) for two locally isometric points is cuspidal by equality of the discriminant-form cusp constants. Its diamond action factors through \((\mathbb Z/9)^\times/\{\pm1\}\) of order three. Over \(\mathbb Z_{(2)}[\omega]\), \(\omega^2+\omega+1=0\), project onto the three characters by the finite Fourier sums divided by three. These projectors preserve 2-integrality and cuspidality. The resulting characters are trivial or primitive of conductor nine. [Distinguished components and their cusp constants](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md)

One \(U_3\) takes each cusp component to level 108 with its character, and one \(U_2\) then takes it to level 54. More explicitly, for \(p=3,2\), respectively, put \(M_j=\left(\begin{smallmatrix}1&j\\0&p\end{smallmatrix}\right)\). For a matrix \(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\) in the lower level, choose \(j'\equiv(b+jd)/(a+jc)\bmod p\). The matrix \(M_j\gamma M_{j'}^{-1}\) is integral of determinant one with lower-left entry \(pc\) in the higher level and lower-right entry \(d-cj'\equiv d\bmod9\). The indices \(j'\) form a permutation. Averaging the slash operators gives the asserted level and character with the ordinary coefficient rule \(a_m(U_p F)=a_{pm}(F)\). This uses the factor of three already present in \(g\). Once \(U_3\) has been applied, the remaining coefficient index for the tame Hecke test will be \(3^{a-1}\), where \(a=1,2\) is the chosen exponent of three.

## The conductor-nine components at level 54

The weight is \(w=D/2\). At level 54, use the weight-two forms \(A,Y\) of the preceding level-54 proof. Their only respective zeros are \(18[0]\) and \(18[\infty]\), and \(A\equiv1\bmod2\). The replay below verifies that all 18 leading positive coefficients can be prescribed in weight six with each character. Subtracting the corresponding weight-six form times a power of \(A\), and then dividing by \(Y\), lowers the weight by two. The subtraction is over the local coefficient ring at two and preserves the character. Thus modulo two a weight-\(2t\) cusp form is a sum of \(Y^j p_j\) with \(p_j\) in weight six and \(j\le t-3\). The identities
\[
 U_2(Y^{2i}p)=Y^i U_2p,\qquad U_2(Y^{2i+1}p)=Y^i U_2(Yp)
\]
halve the excess above weight six with ceiling at each step. After \(\lceil\log_2\max(1,t-3)\rceil\) steps the weight is at most eight. Powers of \(A\) embed all the lower weights there with unchanged reduced series. [Level-54 eta rows, saturation and exact descent](THIRD_TERNARY_DIGITS_AT_ODD_PART_TWENTY_FIVE.md#a-fixed-integral-cusp-space-certificate)

For the trivial character the stable space is the span of the reductions of the weight-two forms \(f_+\) and \((f_+-f_-)/2\). Both weight-two newforms have integer \(T_{121}\) eigenvalue \(-2\), since their coefficients at 11 are \(3,-3\). Thus \(T_{121}\) annihilates the entire stable space modulo two.

For either nontrivial character \(\chi\), the stable space has dimension three over \(\mathbb F_4\), and \(T_{121}\) also annihilates it. Here is the full finite check. Use the order-three Conrey character 19 modulo 54. Its conjugate has the Galois-conjugate coefficients, so the one computation proves both. The command \(\mathtt{realify}\) writes a matrix over \(\mathbb Q(\omega)\) in the ordered rational basis \(1,\omega\) on each coordinate. The prime 2 is inert in this field, hence ordinary rational 2-saturation sees exactly the coefficient ring localized at two. The replay uses the conservative Sturm bound \(27w\) for the subgroup of index \(324\) on which the character is trivial. The shortened saturated coefficient matrices have full rational-field dimensions after restriction of scalars. The rank 36 on the first 18 positive coefficients gives surjectivity onto all 18 independent coefficient pairs over \(\mathbb Z_{(2)}\). Bounded denominators followed by the Sturm bound ensure integrality throughout the entire series. [PARI matrix saturation](https://pari.math.u-bordeaux.fr/dochtml/html/Vectors__matrices__linear_algebra_and_sets.html#matrixqz)

~~~gp
realify(M)={
 my(r=matsize(M)[1],c=matsize(M)[2],z=Mod('t,'t^2+'t+1));
 return(matrix(2*r,2*c,i,j,polcoef(lift(M[(i+1)\2,(j+1)\2]*z^((j+1)%2)),(i+1)%2,'t)));
}
cert(w)={
 my(sp=mfinit([54,w,Mod(19,54)],1),b=mfbasis(sp),h=27*w,
    c,a,lo,hi,u,change,hu,t11,op);
 c=realify(Mat(vector(#b,j,mfcoefs(b[j],2*h)~)));
 a=Mod(matrixqz(c,2),2);lo=a[1..2*(h+1),];
 hi=matrix(2*(h+1),2*#b,i,j,a[4*((i-1)\2)+1+((i-1)%2),j]);
 u=matinverseimage(lo,hi);
 print([w,matrank(lo),lo*u==hi,matrank(a[3..38,]),
        vector(7,j,matrank(u^(j-1)))]);
 if(w==4,
   change=matinverseimage(c,matrixqz(c,2));
   hu=Mod(change^-1*realify(mfheckemat(sp,2))*change,2);
   t11=mfheckemat(sp,11);
   op=mfheckemat(sp,121);
   print([t11^2-11^3*Mod('t^2,'t^2+'t+1)==op,
          matrank(hu^3),matrank(Mod(change^-1*realify(op)*change,2)*hu^3)]));
}
cert(4)
cert(6)
cert(8)
ff=mfeigenbasis(mfinit([54,2],0)); print(vector(2,j,mfcoef(ff[j],121)))
~~~

The printed results are
\[
\begin{array}{c|c|c|c|l}
w&\operatorname{rank}(\mathrm{lo})&\mathrm{lo}\,u=\mathrm{hi}&
\operatorname{rank}(a_1,\ldots,a_{18})_{\mathbb F_2}&
\operatorname{rank}(U^j)_{\mathbb F_2},\ 0\le j\le6\\ \hline
4&42&1&36&42,24,12,6,6,6,6\\
6&78&1&36&78,42,24,12,6,6,6\\
8&114&1&36&114,60,30,18,12,6,6 .
\end{array}
\]
The weight-four Hecke check prints \([1,6,0]\). This first verifies the exact character convention \(T_{121}=T_{11}^2-11^3\omega^2\). The last two entries give dimension six over \(\mathbb F_2\) for the ordinary image and zero for its image under \(T_{121}\). The final newform output is \([-2,-2]\) for the trivial character. Since \(A^2\) embeds the stable weight-four series into weight eight and the dimensions coincide, the same annihilation holds there. The mod-two coefficient action of \(T_{121}\) is independent of the even weight for fixed \(\chi\).

After the level drops and the indicated \(U_2\) steps, \(U_2^s U_3 F\) thus has zero coefficient at \(121\cdot3^{a-1}\) modulo two. Indeed this is the coefficient at \(3^{a-1}\) after \(T_{121}\), with no lower-index terms since \(11\nmid3^{a-1}\). For \(D=8\) the level drop and four further \(U_2\) steps already suffice for both the trivial and nontrivial components. It follows that all the \(3^{D-1}\) compatible individual points have the same parity at \(g\). Incompatible points are empty, and the full parent \(c_0+3L\) has odd raw count by the square test after removing the factors of two and three. Their odd number therefore gives odd count at **each** compatible point.

## A physical dimension-eight check

Take \(L=\mathbb Z^8\), \(c_0=(1,1,1,0,0,0,0,0)\bmod3\). At \(g=11616,23232,34848\) the respective norm digits modulo nine are \(6,3,0\). The following replay counts directly at every one of the 6561 named lifts above \(c_0\) using products of ordinary one-variable theta series modulo two. It finds precisely 2187 odd counts at each grade, all on the compatible norm digit.

~~~python
from functools import cache
from itertools import product
from math import isqrt

grades = (11616, 23232, 34848)
cap = max(grades)
mask = (1 << (cap + 1)) - 1
terms = [[] for _ in range(9)]
for x in range(-isqrt(cap), isqrt(cap) + 1):
    terms[x % 9].append(x*x)

@cache
def series(address):
    if not address:
        return 1
    prefix = series(address[:-1])
    result = 0
    for square in terms[address[-1]]:
        result ^= prefix << square
    return result & mask

odd = [0] * len(grades)
for lift in product(range(3), repeat=8):
    point = tuple((int(j < 3) + 3*v) % 9 for j, v in enumerate(lift))
    key = tuple(sorted(min(t, (-t) % 9) for t in point))
    bits = series(key)
    norm = sum(t*t for t in point) % 9
    for j, grade in enumerate(grades):
        bit = (bits >> grade) & 1
        assert bit == (grade % 9 == norm)
        odd[j] += bit
print(odd)
~~~
