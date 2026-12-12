# One marked genus suffices for unrestricted exact SVP

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta_{2n}]\). Give \(R^m\) the coefficient norm, the normalized trace of its standard Hermitian form. A marked local isometry commutes with the specified multiplication by \(\zeta_{2n}\). Write \(Q=2^t\), \(t\ge1\).

**Unrestricted reduction.** Given a fixed-ring-rank \(r\) integral marked SVP instance, the deterministic single-row reduction can output
\[
 \Gamma_H(Q)=\{(x,y)\in R^r\oplus R:y=Hx\bmod QR\}
\]
in the marked genus of \(\Gamma_{\mathbf1}(Q)\), where \(\mathbf1=(1,\ldots,1)\). The latter has squared minimum two, witnessed by one unit in the first and last tracks. Any minimizer of the output still decodes to a source minimizer. At fixed \(r\) all modifications have polynomial bit cost, including construction of marked isometries at any requested polynomial written precision. The conclusion includes nonfree sources and arbitrary positive integral invariant Grams. A known easy member of the genus and complete local comparisons can therefore be supplied with the unrestricted problem. [Original \(r+1\)-track compiler](research-audits/dyadic-single-row/REDUCTION.md) · [Source coefficient reduction](COEFFICIENT_REDUCTION.md)

For scalar \(H\) there is a stronger classification. Every public \(H=1\bmod 2R\) belongs to one of two explicitly distinguishable marked genera at its given \(n,Q\), whether or not it was produced by the reduction. Both have polynomial-time solvable representatives. The later sections quantify the cost of a global basis vector and of a two-sided neighbor that makes a winner primitive.

## Prescribing the genus on \(r+1\) tracks

Put \(m=r+1\). The existing reduction first prepares a determinant-one matrix, then rounds it to \(C\prod_{i=1}^h\widehat W_i\). Here \(C\) adds the sum of the first \(r\) rows to the last row. The \(\widehat W_i\) alternate between upper and lower unitriangular matrices, starting with an upper matrix. Their strictly triangular entries have denominator dividing \(2^k\). Put
\[
 G=C\prod_{i=1}^h(2^k\widehat W_i),\qquad Q=\det G=2^{khm}.
\]
The first \(r\) rows have an \(r\)-column minor invertible modulo \(Q\). Indeed, each adjacent entry used in the cleared upper and lower factors has odd coefficient sum, and the alternating blocks induce invertible triangular minors modulo the unique maximal ideal above two. This minor is the pivot used in solving for \(H\).

The last row of the first cleared upper factor is exactly \((0,\ldots,0,2^k)\). Consequently the last row before applying \(C\) vanishes modulo **\(2^kR\)**. The pivot equation after \(C\) gives
\[
                          H_i=1\bmod 2^kR\quad(1\le i\le r).
\]
Put \(b=v_2(m)\) and impose \(k\ge3b+3\) in addition to the original approximation requirement. Increasing the grid precision preserves the original relative-error bound, the source decision gap and shortest-vector recovery. The added lower bound depends only on \(r\). The hypotheses on the source and the number \(r+1\) of output tracks are exactly those of the original reduction. [Rounding, pivot, index and decoding proofs](research-audits/dyadic-single-row/REDUCTION.md#approximating-a-determinant-one-matrix-by-a-single-dyadic-check)

At odd primes \(Q\) is a unit, hence both graph lattices are the standard marked lattice in the same physical coefficient coordinates. At two write \(\mathcal O=R\otimes\mathbb Z_2\), use \(^{*}\) for conjugate transpose, and put
\[
 v=(-\bar H_1,\ldots,-\bar H_r,1)^{\mathsf T},\quad
 v_0=(-1,\ldots,-1,1)^{\mathsf T},\quad
 P=\frac{vv^*}{v^*v},\quad P_0=\frac{v_0v_0^*}{m}.
\]
In these coordinates the graphs are given by \(v^*z\in Q\mathcal O\) and \(v_0^*z\in Q\mathcal O\). We work in the rational local field when forming the projectors. Since \(v-v_0\in2^k\mathcal O^m\), \(v^*v=m+2^k c\) with \(c\in\mathcal O\). The denominators of \(P\) and \(P_0\) are units times \(2^b\). Subtracting the two fractions gives
\[
 P-P_0\in 2^{k-2b}M_m(\mathcal O),\qquad
 2P_0-I\in2^{-b}M_m(\mathcal O).
\]
Define
\[
 T=P_0P+(I-P_0)(I-P)
   =I+(2P_0-I)(P-P_0),\qquad U=T(T^*T)^{-1/2}.
\]
Thus \(T-I\in8M_m(\mathcal O)\). The inverse square root is unambiguous as the binomial series in \(T^*T-I\). Its \(j\)-th nonconstant term lies in \(2^jM_m(\mathcal O)\), since \(\binom{-1/2}{j}=(-1)^j4^{-j}\binom{2j}{j}\). It is an integral unit commuting with \(P\), because \(TP=P_0T\) and \(T^*P_0=PT^*\). Therefore \(U^*U=I\), \(UP=P_0U\), and \(U\in\mathrm{GL}_m(\mathcal O)\). Both \(v\) and \(v_0\) have unit content, so \(Uv\) is a local unit times \(v_0\). This \(U\) sends the two graph lattices to one another, preserves the Hermitian form and commutes with the marking. At the infinite place one can use the identity on the rational ambient space.

For a requested matrix modulo \(2^j\) in the two systematic graph bases, compute \(U\) in physical coordinates modulo \(2^{j+t}\). The inverse of the target graph basis divides a last row by \(Q\). A guard of \(O(b+1)\) bits suffices to form the rational projectors and \(T\). For the inverse square root one may instead take \(j+t+1\) terms of the series and work with \(2(j+t+1)\) further guard bits before the explicit powers of four are divided out. Addition, multiplication, local unit inversion and coefficient reduction use polynomially many bit operations in \(n,r,j,t\) and the written input. Local unit inverses can be computed by integral coefficient multiplication matrices or Newton lifting. This gives finite, reproducible isometry data even when the global change of lattice is large.

For a finite arithmetic check take \(n=4\), \(m=2,3,4,5\), \(k=3v_2(m)+3\), \(t=k+2\) and \(H_i=1+2^k(i+\zeta^i)\), where \(i\) is the integer track index. In physical coefficient matrices the four tests gave \(v_2(T-I)=4,3,6,3\), taking the least entry valuation. In each case the truncated \(U\) satisfied \(U^*U=I\bmod 2^{t+8}\) and \(v_0^* U=s v^*\bmod 2^{t+8}\) for a unit \(s\). One can evaluate the series over a finite ring by putting \(Y=(T^*T-I)/8\). Its \(j\)-th term then equals \((-2)^j\binom{2j}{j}Y^j\).

### The earlier \(2r\)-track compiler also admits a direct normalization

In the systematic square-matrix compiler, round each coefficient of \(QU_{\rm check}\) to the closest integer of its prescribed residue modulo \(16\), giving a rounded matrix \(A=I\bmod16R\). The error \(E=A-QU_{\rm check}\) has coefficient size at most eight and operator norm at most \(C=8rn\). Choose \(a=2^{\lceil\log_2(16 C(B+2))\rceil}\) and \(H=A+aI\), where \(B\) is the original feasible integral energy cap. The original proof uses precisely this operator bound, the inequalities with \(1+a^2\) and \(2aC+C^2\), and the freedom to enlarge \(Q\). It applies verbatim with the new \(C\), preserving the exact decoding and the optional short-key promise. This construction has \(r\) input tracks and \(r\) output tracks. [Square-matrix compiler and separation inequalities](DYADIC_GRAPH_LIFT.md#an-unscaled-graph-with-a-unit-multiplier)

For clarity, its dyadic isometry can be obtained just by Schur elimination. The first Hermitian pivot is \(I+H^*H=2A_0\), and the other is \(Q^2(I+HH^*)^{-1}=(Q^2/2)B_0^{-1}\), where \(A_0,B_0=I\bmod8\). The eliminating block \((Q/2)A_0^{-1}H^*\) is integral. The integral selfadjoint square roots of \(A_0,B_0\) yield the same diagonal Gram as the easy graph \(H=I\), namely \(\operatorname{diag}(2I,(Q^2/2)I)\). The positivity or commutativity of different matrix blocks plays no role in the local series calculation.

## The two scalar genera from the actual multiplier

Write \(F=K^+\), \(\pi=1-\zeta\), and \(\varpi=\pi\bar\pi=\pi+\bar\pi\). The latter is a uniformizer of \(F\) at two, of absolute norm two. Locally \(\mathcal O=\mathcal O_F\oplus\pi\mathcal O_F\), as follows from \(\zeta^2-(\zeta+\bar\zeta)\zeta+1=0\), the relative degree two, and \(R=\mathbb Z[\zeta]\). For \(H=1+2K_0\), the element
\[
   u=(1+H\bar H)/2=1+K_0+\bar K_0+2K_0\bar K_0
\]
is a unit of \(\mathcal O_F\) since the residue field is \(\mathbb F_2\). Removing the Gram cross term \(Q\bar H\) by an integral triangular operation gives the marked local diagonal form \(\operatorname{diag}(2u,Q^2/(2u))\).

The norm of \(a+b\pi\) is \(a^2+\varpi b(a+b)\). For a unit \(a+b\pi\), the residue of \(a\) is one, \(a^2=1\bmod\varpi^2\), and \(b(a+b)=0\bmod\varpi\). Conversely, given \(\epsilon=1\bmod\varpi^2\), solve
\[
                   b^2+b=(\epsilon-1)/\varpi,\qquad b=0\bmod\varpi .
\]
The root modulo \(\varpi\) is simple, so Hensel lifting gives \(b\) and \(N(1+b\pi)=\epsilon\). Thus \(u\bmod\varpi^2\) decides whether the displayed diagonal form is isometric by unit scalings to the one at \(H_0=1\) or at \(H_1=1+2\zeta\). Indeed \(u_0=1\) and \(u_1=3+\zeta+\bar\zeta=5-\varpi=1+\varpi\bmod\varpi^2\). Given \(N(w)=u/u_i\), the two scalings \(w,w^{-1}\) send the input diagonal form into the representative's form. The Hensel computation to \(j\) rational dyadic digits needs only \(O(nj)\) uniformizer digits. Thus the comparison and finite isometries are polynomial-bit calculations. Both representatives have exact polynomial-time SVP by enumerating coefficient words through the known squared energy six of \((1,1+2\zeta)\), or through two for \(H_0\).

For \(4\mid Q\) the two genera are distinct. In a diagonal presentation, every vector whose Hermitian squared length divided by two is a unit has that value equal to \(u\bmod\varpi^2\). Its first coordinate must be a unit, and the coefficient \(Q^2/(4u)\) of the second norm vanishes modulo \(\varpi^2\). The preceding unit norm calculation proves the claim. The form does represent \(u\) after division by two. A marking-preserving local isometry of the coefficient trace metric also preserves the Hermitian form, since pairing against all powers of \(\zeta\) identifies its coefficients. At \(Q=2\) all multipliers in the statement give exactly the same graph.

An independent proof expresses the same bit as \(N_{F/\mathbb Q}(u)\bmod4\) and gives an ambient unitary matrix. The simple-root lift above gives an explicit local norm witness using only the native uniformizer. [Two scalar genera and the rational norm bit](research-audits/dyadic-single-row/TWO_MARKED_GENERA.md)

## Exact index of a frame meeting a given line

Let \(\Gamma=\Gamma_H(Q)\) be a scalar graph and \(C=\Gamma\cap V\) its saturation on a \(K\)-line. Fix a \(K\)-linear identification \(C\simeq I\) with a fractional ideal, and put \(c=[I]\). For the vector \(w\in C\) corresponding to \(0\ne x\in I\), write \(\mathfrak a_w=(x)I^{-1}\), of norm \([C:Rw]\). Put \(m(c)=\min_{[A]=c}N(A)\) over integral ideals. The least additive index of an \(R\)-frame with first column \(w\) is
\[
        \min_{v\in\Gamma\setminus V}[\Gamma:Rw+Rv]
                =N(\mathfrak a_w)m(c).
        \tag{1}
\]
Allowing any nonzero first column in \(C\) gives exactly \(m(c^{-1})m(c)\).

Indeed the map \(\det(w,\cdot)/Q:\Gamma\to R\) has image exactly \(\mathfrak a_w\). In the displayed systematic graph basis the normalized determinant is the ordinary determinant in \(R^2\). At every prime, the saturated line is a direct summand over a discrete valuation ring. A generator of that summand has a unit coordinate, and the content of \(w\) equals its scalar multiple of the generator, which is precisely \(\mathfrak a_w\) there. Equality follows at every prime. The index in (1) is the absolute field norm of the determinant. Principal ideals \((z)\subseteq\mathfrak a_w\) have the form \(\mathfrak a_w A\) with \(A\) running through integral ideals in class \(c\). Also \(\mathfrak a_w\) runs through the entire inverse class as \(x\) varies. These facts prove both equalities. A primitive vector in a free rank-two neighbor can be completed to a basis because its quotient is a rank-one projective module of trivial determinant.

In particular, a nonprincipal saturated line contains **no column of any unimodular \(R\)-basis of \(\Gamma\)**. Arbitrary division at the prime above two does not alter this assertion for bases over \(R[1/2]\). That prime is principal, so inverting it kills no ideal class. The same principle applies to any localization in which \(c\) remains nontrivial. The scaled dual \(Q\Gamma^\#\) is the image of \(\Gamma\) under \((x,y)\mapsto(-\bar y,\bar x)\). Transport through this isometry conjugates the class and preserves the index obstruction.

### Two-sided neighbors and normalized measurements

Set
\[
 d(c)=\min\{N(A)N(B): A,B\text{ integral ideals},\ [A/B]=c\}.
\]
For \(w\) fixed as above, the least product \([\Gamma:U][M:U]\) among all full commensurable **free** lattices \(M\) in which \(w\) is primitive, with \(U=M\cap\Gamma\), equals
\[
                        N(\mathfrak a_w)d(c).                       \tag{2}
\]
To see this, project to \(K^2/V\). The images \(D,D'\) of \(\Gamma,M\) have classes \(c^{-1},1\), respectively. The kernel in \(\Gamma\) is \(C\). The kernel in both \(M\) and \(U\) is \(Rw\). The two index sequences show that the product is at least
\[
            [C:Rw]\,[D:D\cap D']\,[D':D\cap D'].
\]
Write \(D'/D=A/B\) in a fractional ideal chart and cancel common primes. The last two indices are \(N(A),N(B)\). Conversely choose a splitting \(\Gamma=C\oplus D\), which exists because \(D\) is projective. Select \(D'=DA/B\) at the minimum defining \(d(c)\), carry it into the same rational complement and take \(M=Rw\oplus D'\). This free lattice realizes equality. If \(M\) additionally has the same covolume as \(\Gamma\), in particular if it is in its marked genus, then the two indices are equal and each is at least \(N(\mathfrak a_w)\). This last lower bound needs only \(M\cap V=Rw\).

For a proportion \(1-e^{-\Omega(n)}\) of norm-one ideal classes \(c\), both \(m(c^{\pm1})\) and \(d(c)\) exceed \(X=n^{n/4}e^{-Cn}\) for an absolute constant \(C\). Indeed the subgroup has size \(n^{n/4}e^{-O(n)}\). At \(s=1+1/\log n\) the number of integral ideal pairs of product norm at most \(X\) is at most \(X^s\zeta_K(s)^2\), and \(\zeta_K(s)=n^{O(1)}\). Each pair determines just one quotient class, and taking \(A=R\) or \(B=R\) also covers the one-sided minima. Thus even the smallest indices in (1) or index products in (2) exceed \(n^{n/2}e^{-O(n)}\) on these classes. They occur as saturated winning lines in polynomial-bit scalar graph outputs of the compiler, since its exact embedded source line is isomorphic to the original ideal. This lower bound concerns methods that require a primitive frame output or enumerate the index. An ideal index of this size has polynomial binary length. [Detailed class count and Euler estimate](ARAKELOV_GLOBAL_METRIC_PRICE.md#changing-the-finite-ideal-class) · [Compiler line identification](DYADIC_GRAPH_RATIONAL_LINE.md#unrestricted-inputs-and-a-generator-obstruction)

The same content persists under any nonzero \(K\)-linear reading of \(C\) into any fractional ideal \(J\). If it is multiplication by \(t\), then \(tI\subseteq J\) and
\[
                  [J:t xR]=[J:tI]\,[I:xR].
\]
Dividing by the exact image removes only the first index. When the output is integral, the existing class theorem gives \(n^{-1}\sum_\sigma|\sigma(tx)|\ge c_0 n^{3/4}\) in almost every norm-one class, uniformly over \(x\ne0\) and \(tI\subseteq R\). In particular it applies to the nonzero normalized determinant against *any* other graph word in (1), even if the word was chosen with knowledge of \(w\). It does not apply to arbitrary affine or nonlinear readings. [Integral scalar measurement theorem](IDEAL_CLASS_MINIMUM.md)

## A direct test that uses the actual position of the graph

The relative position of two graph lattices in the common coefficient space gives more information than their marked genus. Fix either easy multiplier \(s\in\{1,1+2\zeta\}\). Compute \(a=\min(nt,v_\pi(H-s))\), with \(v_\pi(0)=\infty\). The possible residuals \(y-sx\) generate the ideal \(\pi^a R\). On the line \(y=sx\), the allowed \(x\)'s form exactly \(\pi^{nt-a}R\). These are ideal identities because \(Q\) is supported only at \(\pi\). The index of the intersection in either graph is \(2^{nt-a}\).

The exact squared minimum of \(\pi^jR\) is \(2^{\lceil 2j/n\rceil}\). Factor out \(2^{\lfloor j/n\rfloor}\) and consider \(0<j<n\). The element \(1+i\), \(i=\zeta^{n/2}\), has valuation \(n/2\) and energy two, while \(2\) has valuation \(n\) and energy four. Odd coefficient energy means odd coefficient sum and therefore valuation zero. Every energy-two word is a sum or difference of two distinct signed axes, of valuation at most \(n/2\) by \(v_\pi(1-\zeta^h)=2^{v_2(h)}\) for \(h\not\equiv0\bmod 2n\). This gives the lower bounds as well.

Every off-line word costs at least \(2^{\lceil2a/n\rceil}/(1+\|s\|_{\rm op}^2)\) by the norm of the map \((x,y)\mapsto y-sx\). For \(s=1\), if \(a\ge n(t+1)/2\), this is at least the exact line minimum. An original shortest word is then \((z,z)\) with \(z=(1+i)^{\lceil 2(nt-a)/n\rceil}\). For \(s=1+2\zeta\) use \(\|s\|_{\rm op}\le3\). Write \(nt-a=\ell n+b\), \(0\le b<n\). After removing \(2^\ell\), the line contains \(x=2\) of total energy 24. Enumerate the integral \(x\) of coefficient energy at most 24, check \(x\in\pi^b R\), and minimize the exact line energy. If this price times \(4^\ell\) is at most \(2^{\lceil2a/n\rceil}/10\), the returned word attains the global minimum. Both tests use polynomial bit time and may succeed even when the intersection index is exponential. They can also reject a graph in the very same marked genus, as the example below does. For known coefficient bits around \(s=1\), there is a stronger algorithm that also prices the nonzero carries when the prefix ends within an additive logarithmic deficit of half the modulus bits. [Half-prefix algorithm](research-audits/dyadic-single-row/HALF_PREFIX_AND_RANK.md)

## A degree-32 graph from which a basis column can be arbitrarily far

Take \(n=32,\ p=193,\ \omega=94,\ I=(p,\zeta-\omega)\). The inverse root is 154. The ordinary class of \(I/\bar I\) is known to have order 17 from an exact power and norm-one exclusion certificate, so \(I\) is nonprincipal. Set
\[
 c(X)=\sum_{j=0}^{31}\operatorname{center}_{193}(32^{-1}94^{-j})X^j,\quad
 b=c/193,\quad \rho=1-16b .
\]
On the 32 distinct roots of \(X^{32}+1\bmod193\), the polynomial \(c\) takes value one at 94 and zero at the other 31, by the geometric sum. Thus \(\{x\in R:bx\in R\}=I\). This is an explicit single-prime denominator, although the scalar rational denominator is 193. The power of two \(Q=2^{4+96j}\), \(j\ge1\), satisfies \(Q=16\bmod(16\cdot193)\) since \(2\) has order 96 modulo 193. Put \(H=1+(Q-16)b\). This is an integral multiplier congruent to one modulo \(16R\). [Nonprincipal class certificate](WITTPIC_ALLOCATION.md) · [Exact verifier and data](../code/experiments/nonfree_class.py)

Any graph word obeys \(y-\rho x\in(Q/193)R\). The line \(y=\rho x\) gives exactly \(x\in I\). Using \(\|193\rho\|_1=22\,961\), every vector off this line satisfies
\[
        q(x)+q(y)\ \ge\ \frac{Q^2}{193^2+22\,961^2}
                       =\frac{Q^2}{527\,244\,770}.
\]
In particular every column of every unimodular \(R\)-basis obeys this bound. The fixed on-line word at \(x=193\) costs \(21\,406\,402\). The closest-rational computation on the coefficients of public \(H/Q\), using denominator bound \(\lfloor\sqrt Q\rfloor\), returns \(b\) because its denominator divides 193 and \(\|193\rho\|_\infty\ll\sqrt Q\). Taking the denominator, then evaluating its numerator at all roots of \(X^{32}+1\bmod193\), returns \(193\) and the single root 94 without inputting the hidden line. [Coefficientwise rational reconstruction](DYADIC_GRAPH_RATIONAL_LINE.md#recovering-the-line)

At \(Q=2^{100}\), exact rational ellipsoid enumeration on the recovered line gave the following results. The public input for the line computation was \(n,Q,H\). The graph first shell follows from the displayed off-line separation. The two proximity tests above fail on this graph, where \(v_\pi(H-1)=128\) and \(v_\pi(H-1-2\zeta)=32\).

| Exact quantity | Value |
|---|---:|
| First-coordinate ideal index | 193 |
| Best line Gram-LLL column energy | 1,286 |
| All line words through that energy, including zero | 65 |
| Minimum and signed shell size | 1,286 and 64 |
| Minimum for the locally isometric graph \(H=1\) | 2 |
| Least index of a free frame touching any nonzero point of the winning line | 37,249 |
| Least index of a free frame containing a primitive frame word that wins | 49,601 |

All winners are the signed rotations of \((x,\rho x)\) for
\[
 x=1+X^{15}+X^{18},\qquad
 \rho x=x+16(X^2-X^7-X^{16}-X^{23}+X^{28}).
\]
Their field norm in the first coordinate is \(49\,601=193\cdot257\), giving \(N(\mathfrak a_w)=257\). The least norm of an ideal in either class \([I]^{\pm1}\) is 193. For the lower bound, an odd residue field has order one modulo 64. The only possible orders strictly between one and 193 in that progression are 65 and 129, neither a prime power. Every ideal of norm below 193 is therefore a power of the principal dyadic prime. For the upper bound on the inverse class write \(z=\zeta+\bar\zeta\) and take
\[
 g(z)=-z^{10}+11z^8-z^7-43z^6+7z^5+70z^4-14z^3-41z^2+7z+5.
\]
Modulo 193, \(g(55)=0\), where \(55=94+154\bmod193\). The resultant of \(g\) with the degree-16 minimal polynomial of \(z\), obtained by iterating \(s\mapsto s^2-2\) four times on the indeterminate, is \(-193\) in the order \(\operatorname{Res}(\min_z,g)\). Thus \(I\bar I=(g(z))R\), and \(\bar I\) realizes norm 193 in the inverse class. Formula (1) gives both frame entries in the table. The best primitive-basis squared energy divided by the true minimum is at least \(Q^2/(527\,244\,770\cdot1\,286)\), already greater than \(2.36\cdot10^{48}\) at \(Q=2^{100}\). Increasing \(j\) preserves the line, its entire shell and the local comparison with the easy graph at the new modulus.

Here is the central calculation for PARI/GP from the repository root. The supplied helper uses rational square completion and visits both signs. It searches the actual 32-dimensional line Gram. The full 64-dimensional conclusion also uses the preceding residual inequality.

~~~gp
read("experiments/exact_gram_ball.gp");
n=32; p0=193; w0=94; Q=2^100; f=X^n+1;
c=sum(j=0,n-1,centerlift(Mod(1/n/w0^j,p0))*X^j);
H=1+(Q-16)*c/p0;
u=Polrev(vector(n,j,bestappr(polcoef(H,j-1)/Q,sqrtint(Q))),X);
p=denominator(content(u));
roots=select(a->(a^n+1)%p==0 && subst(p*u,X,a)%p!=0,vector(p-1,j,j));
w=roots[1]; rho=H-Q*u;
M=matrix(n,n,i,j,polcoef(lift(Mod(rho*X^(j-1),f)),i-1));
B=matid(n); B[1,1]=p;
for(j=2,n,B[1,j]=-lift(Mod(w,p)^(j-1)));
G=B~*(matid(n)+M~*M)*B; V=qflllgram(G); D=V~*G*V;
cap=vecmin(vector(n,j,D[j,j])); C=ball(G,cap);
nonzero=select(a->a~*G*a>0,C);
mu=vecmin(vector(#nonzero,j,nonzero[j]~*G*nonzero[j]));
shell=select(a->a~*G*a==mu,nonzero);
found=Set(vector(#shell,j,Polrev(Vec(B*shell[j]),X)));
x=1+X^15+X^18; expected=Set(vector(2*n,j,lift(Mod(x*X^(j-1),f))));
if(found!=expected || mu!=1286 || #C!=65,error("shell mismatch"));
print([p,roots,matdet(B),cap,#C,mu,#shell,abs(polresultant(f,x))]);
~~~
