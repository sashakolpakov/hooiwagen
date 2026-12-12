# One real interval on a dyadic modular grade and the cost of a second interval

Alexander Kolpakov

Let \(P=2^k\ge2\). The input is a named affine coset \(\mathcal C\subseteq(\mathbb Z/P)^D\), an additive scalar reading with affine offset \(\rho\) into a dyadic cyclic group, a usual interval \(I\) of its integer representatives, and \(g\bmod 2P\). Write \(E(z)=\sum_i[z_i]_P^2\), choosing the centered interval \([-P/2,P/2)\). In deterministic polynomial bit time one can count exactly
\[
               \#\{z\in\mathcal C:E(z)=g\bmod2P,\ \rho(z)\in I\}.
\]
A specified polynomial weight in the integer representative of \(\rho(z)\) is permitted, with polynomial cost for any fixed degree. The dimension, numeric modulus and interval length are unrestricted. Simultaneously fixed affine congruences are part of the coset. This gives the exact **ordinary centered energy mean** on a modular grade and a deterministic word costing at most that mean. Deciding nonemptiness with **two ordinary intervals** is NP-complete even in a pinned degree-32 identity graph. Computing the total **second moment of the ordinary energy** on a pinned modular grade is NP-hard under polynomial-time Turing reductions in that same graph. These complexity statements concern the modular-grade restrictions with affine pins. The graph's unrestricted first squared minimum is two.

## Eliminating all but the clipped reading

Compute by Smith form the image of \(\rho\) on the coset, a coset of \(d\mathbb Z/M\) in its target \(\mathbb Z/M\). In ordinary representatives its points are \(r_0+dw\) with \(0\le r_0<d,\ 0\le w<M/d\). Imposing an interval leaves an integer interval of \(w\), or at most two if passing between centered and ordinary representatives. Find a lift \(z_0\) of \(r_0\), a direction \(v\) raising the reading by \(d\), and columns \(T\) generating the full reading kernel. A singleton image needs only the original unconstrained count or emptiness. Otherwise each fiber is represented with the same multiplicity by
\[
                       z=z_0+vw+Tu \pmod P,\qquad u\bmod 2^K,\quad 2^K=2P .
\]
The lift \(v\) need not give a direct factor of the input group. A single representative of \(w\) in its stated interval suffices. The squared norm pulled back modulo \(2^K\) is \(u^{\mathsf T}A u + D(w)^{\mathsf T}u + C(w)\), with \(A\) fixed integral symmetric, \(D\) affine-linear and \(C\) quadratic. The common multiplicity is determined by the kernel size. [Affine modular transform](AFFINE_MODULAR_GRADE_TRANSFORM.md)

Use character orthogonality for the grade, with multiplier \(2^s v'\), \(v'\) odd modulo \(2^l,\ l=K-s\). The zero multiplier gives a constant times the number of permitted \(w\). In a block \(2^e B\) of \(A\) put \(h=l-e\). For a fixed nonzero multiplier scale the conditions on \(w\) for integrating out \(u\) are as follows.

* For a zero block or \(h\le0\), require \(D_b(w)=0\bmod 2^l\).
* For \(h=1\), require \(D_b(w)=2^e\operatorname{diag}(B)\bmod 2^{e+1}\).
* For \(h\ge2\), require \(2^{e+1}\mid D_b(w)\) coordinatewise.

These are independent of the odd multiplier. They intersect in the empty set or one dyadic arithmetic progression \(w=w_0+2^t j\). Compute the progression on all integers before intersecting it with the interval. For the last kind of block \(D_b(w_0+2^t j)/2^{e+1}\) is an integral affine polynomial \(d_b(j)\). Completing the square and adding the grade phase now yields
\[
           e_{2^l}\big(v' B_s(j)\big),\qquad
 B_s(j)=C(w)-g-\sum_{h\ge2} 2^e d_b(j)^{\mathsf T}B^{-1}d_b(j).
\]
Take any integral symmetric lift of the block inverse modulo \(2^h\). The resulting \(B_s\) is an ordinary integral polynomial of degree at most two. The remaining Gauss amplitude is constant on each odd \(v'=r\bmod2^b,\ b=\min(3,l)\), by the same block recurrence as for the homogeneous transform. Summing that whole progression gives zero unless \(2^{l-b}\mid B_s(j)\); otherwise its value is \(2^{l-b}e_{2^b}(r B_s(j)/2^{l-b})\). Split the last factor into at most eight values. It suffices to count
\[
                   B_s(j)=u_0 2^{l-b}\pmod {2^l}
\]
on one usual integer interval for each \(0\le u_0<2^b\).

A univariate quadratic congruence modulo a power of two has a representation by at most four dyadic arithmetic progressions. Remove common powers of two from the coefficients after moving the target to the left; a constant congruence is immediate. If the linear coefficient is odd, each root modulo two has a unique lift at every successive bit. Otherwise the quadratic coefficient must be odd for a solution of a primitive nonconstant congruence. For \(a j^2+b_1 j+c_1=0\) with \(a\) odd and \(b_1\) even use
\[
              (aj+b_1/2)^2=(b_1/2)^2-a c_1 .
\]
A zero square target modulo \(2^l\) imposes divisibility by \(2^{\lceil l/2\rceil}\). A nonzero target of odd valuation has no square root. For valuation \(2e_0<l\), the odd square roots at precision \(l-2e_0\) give at most four progressions of roots at the original precision; enumerate the odd roots bit by bit. Counting one progression on the ordinary interval takes two integer divisions. Sums of any fixed-degree polynomial weight there follow from the formulas for sums of powers. Include the scale amplitudes, normalization and the fiber multiplicity. There are \(O(K)\) scales, and all arithmetic has polynomial bit length. The same argument with no modular equation integrates any written fixed-degree univariate weight directly.

## A deterministic physical witness from the first moment

A piecewise polynomial cost on a scalar reading can be integrated by summing its pieces with the preceding algorithm. Thus the *total true cost* for any sum of such single-reading costs, with no real interval imposed on a different reading, is computable on the modular grade. In particular sum the \(D\) ordinary centered second powers of the physical coordinates. This computes \(T=\sum E(z)\), as well as the count \(N\), even when the occupied integer lifts of the specified modular grade span a long interval. To exclude a named word, subtract its contribution in each compatible query.

For \(N>0\), fix successive low bits of physical coordinates. Each branch is a new set of affine equalities; recompute its count and first moment. The present mean is the count-weighted average of its nonempty children's means. Keeping a child of least mean recovers a physical word of cost at most \(T/N\) after at most \(D\log_2 P\) bit choices, including when the mass of suitable words was small. For a representative \(0\le g<2P\), \(T<(g+2P)N\) therefore returns an actual word of ordinary squared length \(g\). A minimum at a known smaller cap can be treated in its corresponding residue class. This sufficient test does not bound its success at the unrestricted minimum. One can also optimize a lexicographic list of physical coordinate magnitudes by bisection of one true interval at a time, fixing each chosen coordinate and its sign before moving on. This optimizes successive magnitudes with a specified tie-breaking sign at each stage; a signed tie retained for later tie-breaking can require separate branches. The first moment procedure uses the original sum of squares.

## Two coordinate intervals

Manders and Adleman prove NP-completeness of deciding \(a x^2+b y=c\) over nonnegative integers with coefficients in binary. Cases with a zero coefficient or zero target can be resolved directly, so take positive \(a,b,c\). Choose a power of two \(P\) with \(P/4>a(2c)^2+2bc+c+8\). Its bit length is polynomial. Choose an odd \(\lambda\) with \(\lambda^2=-7\bmod P\), by bit lifting from the square \(1\bmod8\). Put
\[
                 s=(1,1,2,\lambda),\qquad e=(1,1,1,2,\lambda).
\]
Their squared norms modulo \(P\) are \(-1,0\), respectively. [Manders and Adleman, *NP-Complete Decision Problems for Binary Quadratics*](https://doi.org/10.1016/0022-0000(78)90044-2)

Take the degree-32 negacyclic graph with one input track \(z\), one output track equal to \(z\bmod P\), and ordinary Euclidean energy. In its label group impose an ordinary affine coset on the input coefficients parametrized by \(x,y\bmod P\). The first ten coefficients are
\[
           (\,(a+1)x,\ s(a-1)x,\ y+b,\ s(y-b)\,).
\]
They contribute \(4(a x^2+b y)\bmod P\) to the input norm by the difference of two squares. Append the two five-coordinate blocks \(e x,e y\) and pad to 32 with zeros. The parameters are literal coordinates and the parametrization is injective. Restrict these two coordinates to the centered interval \(I=[0,2c]\). Total physical grade \(8c\bmod2P\) now means \(a x^2+b y=c\bmod P/4\). On this box the stated modulus bound makes this the integer equation. Every nonnegative solution is in the box because \(a,b>0\). This is a deterministic many-one reduction using a constant-dimensional ordinary affine restriction of an identity graph. A residue word supplies a polynomial-bit certificate, proving NP-completeness. These pins need not be modules under the negacyclic shift.

## The second moment already contains the two-interval answer

For \(d,j\in\{c,c+1\}\), put \(r_d=2c+1-d\) and \(r_j=2c+1-j\). Keep the first ten coefficients above and append two seven-coordinate blocks, the first of which is
\[
       W_d(x)=(v+d,v-d,v,2v,\lambda v,r_d,r_d),
           \qquad v=x+P/2-c .
\]
Use \(W_j(y)\) for the second block and pad the remaining eight coefficients with zeros. The third coordinate of each block identifies its parameter modulo \(P\). The first five entries of \(W_d\) have squared norm \(2d^2\bmod P\) because \(7+\lambda^2=0\bmod P\). The last two contribute \(2r_d^2\). Since \(\{d,r_d\}=\{c,c+1\}\), all four instances use the **same physical target**
\[
                 g=8c+8\big(c^2+(c+1)^2\big)\pmod{2P}.
\]
After the identity graph duplicates the input norm, the parameter set at this target is exactly \(\mathcal V=\{(x,y)\bmod P:a x^2+b y=c\bmod P/4\}\) in every instance. Write \(E_{d,j}(x,y)\) for the corresponding ordinary centered energy.

For \(f(t)=[t]_P^2\) one has \(f(t+1)-f(t)=2[t]_P+1\) even at the seam. Put \(L_0=2c+1\). Raising \(d\) from \(c\) to \(c+1\) changes the first five entries' contribution to the **duplicated** energy by
\[
       4\big([v+c]_P-[v-c-1]_P\big)=4\big(L_0-P{\bf1}_{x\in I}\big).
\]
The \(L_0\) consecutive steps cross the centered seam exactly for the residues \(x=0,\ldots,2c\), including both endpoints. The two pinned entries decrease the duplicated energy by \(4((c+1)^2-c^2)=4L_0\), so the total change is \(-4P{\bf1}_{x\in I}\). The change upon raising \(j\) is \(-4P{\bf1}_{y\in I}\), independently of \(d\).

Let \(S_{d,j}=\sum_{\mathcal V}E_{d,j}(x,y)^2\). Squaring the energy and taking the mixed difference leaves twice the product of its two changes. Thus
\[
       S_{c+1,c+1}-S_{c+1,c}-S_{c,c+1}+S_{c,c}
           =32P^2\,|\mathcal V\cap I^2|.
\]
Four nonadaptive exact second-moment queries recover the two-window count directly, with polynomial bit cost for the subtraction and division. If a solution is wanted, impose successive low bits of \(x\) using the third coordinate of \(W_d(x)\). Retain a bit choice with positive mixed difference. After \(\lceil\log_2(2c+1)\rceil\) bits, the interval determines \(x\) and then \(y=(c-ax^2)/b\). Exact variance also suffices since the count and first moment on a modular grade are polynomially computable. This establishes oracle hardness for the pinned aggregate on the fixed identity graph.

## Coordinate choices on inputs preserving unrestricted SVP

For the [unary one-delay reduction](ONE_DELAY_DYADIC_FIRST_MINIMUM.md), the written multiplier is \(H=a_0+b_0X\bmod Q\), with \(a_0\) odd and \(b_0\) even. Every first input coefficient is nonzero. Every first output coefficient is nonzero as well: on the entire affordable ball the output is \(D_0 x+T_0x\), with \(\|T_0\|\le K_0,\ \|x\|\le m,\ D_0>K_0 m\) in the reduction's parameters. The first word has squared length less than \(Q\), so its coordinates remain nonzero in every larger dyadic register. Nevertheless every even modular grade at any \(P\ge Q\) has a nonzero completion when *any* \(h\le(n-16)/2\) physical coordinates are pinned to zero.

Indeed a pin on an input site disallows that site and a pin on an output site disallows at most two neighboring input sites. At least 16 sites remain. The cycle is bipartite, so one can choose eight mutually nonadjacent allowed sites. Put input coefficients \(w_1,\ldots,w_8\) there and use \(y=(a_0+b_0X)x\) over the integers. The graph and every pin hold, and the total energy is \((1+a_0^2+b_0^2)\sum_i w_i^2\). Half of the prefactor is odd. Any desired normalized sum modulo \(P\) is attainable with an odd input: start with between one and eight ones to obtain the residue modulo eight, then change one odd \(w_i\) by \(2^{j-1}\) to flip bit \(j\) for \(j\ge3\). This gives polynomial-bit witnesses for the modular completion. The signed seam preserves the disjointness and squared costs. At the true first grade, a procedure minimizing absolute values a physical coordinate at a time will select zero already at its first choice, whichever coordinate it chooses. That removes every ordinary minimum. Conditional energy means, mixed linear readings and joint minimization over the original graph are separate operations.

## Conditional means at the true first grade

Consider the unary identity graph at its native dyadic modulus \(Q\ge4\), with dyadic degree \(n\ge64\). Its grade is \(E=2\sum_i f(x_i)\), where \(f(x)=[x]_Q^2\), and \(\mu=2\). Give the extraction algorithm the true grade \(2\bmod 2Q\). Its eligible inputs satisfy \(\sum_i x_i^2=1\bmod Q\), so they are already primitive at two. Allow any adaptive interleaving of the low bits of the physical coordinates, including any tie rule. A query on an output fixes the same bit of its input. Choosing the nonempty branch of smaller true conditional mean at every step gives a word of energy at least \(2+2Q\). Thus the ratio of squared lengths can grow with the binary modulus at fixed degree.

To verify this, start with independent uniform coordinates on their current low-bit classes, temporarily omitting the grade condition. Let \(m\) be the number of wholly untouched sites under this product law, after imposing the proposed branch. Put \(Z=Q\Pr(\sum_i x_i^2=1\bmod Q)\). At conductor \(2^l\), each untouched site has normalized quadratic Gauss magnitude zero for \(l=1\) and \(2^{-(l-1)/2}\) for \(l\ge2\). For the latter identity, squaring the magnitude and summing first over the translated variable leaves the two differences \(0,2^{l-1}\), both of phase one. The grade indicator's Fourier expansion, with \(2^{l-1}\) characters of each conductor, gives
\[
 |Z-1|\le \epsilon_m=\frac1{2^{m/2-1}-1}\quad(m>2).
\]

For the physical energy one needs an absolute error independent of \(Q\). At a given conductor consider the centered factor \(f(x_i)-\mathbb E f(x_i)\). Its transform against the quadratic phase vanishes if the low-bit class already fixes \(x_i\bmod 2^l\). Otherwise condition first on \(x_i\bmod h\), \(h=2^l\). In a class with ordinary representative \(a\in[0,h)\), the high lifts are equally spaced with variance \((Q^2-h^2)/12\). Their mean is \(a-h/2\) when \(Q>h\), and equals the signed representative when \(Q=h\). Thus the conditional mean of \(f\) ranges over an interval of length at most \(h^2/4\). Subtracting the current mean of \(f\) bounds the absolute transform by \(h^2/4\), even when the current coordinate is pinned very deeply. The other sites give at least \(m-1\) untouched Gauss factors.
Summing the geometric series for all characters and all \(n\) sites yields
\[
 \left|\mathbb E[E\mid {\textstyle\sum_i}x_i^2=1\bmod Q]-\mathbb E E\right|
 \le \frac{2n}{(1-\epsilon_m)(2^{(m-1)/2-3}-1)}
 \quad (m>7).
\]
Both expectations also honor all current pins. Each bound holds for every choice of their values and locations.

Take \(m_0=2\lceil\log_2(8n)\rceil+9\). The last error is less than \(1/2\) for \(m\ge m_0\). When first touching a site with at least \(m_0\) other sites untouched, its two proposed parity branches have positive mass. Without the grade condition the even branch has exactly two more units of physical mean energy than the odd branch. Indeed the two input classes modulo two have equal variance and means \(-1,0\), respectively, and this graph duplicates the input. The costs of the other sites have the same product law in both branches. The strict preference for odd survives the two error bounds. This argument applies even if the algorithm has fixed every bit on all previously touched sites. At least \(n-m_0\ge2\) distinct sites therefore end with odd inputs. A grade-two word has exactly one nonzero input, a signed unit. Since the resulting physical word has energy \(2\bmod 2Q\), its cost is at least \(2+2Q\).

This calculation concerns the specified conditional-expectation rule in the written physical coordinates. The identity multiplier itself admits the immediate solution \(x=y=e_1\). The example measures the difference between extracting a below-mean witness and extracting a first word, even with the correct modular grade and adaptive bit order.

At \(Q=8\) an exact version already holds for every \(8\mid n\), \(n\ge8\). The same rule always returns energy \(2(n+9)\). For example, in degree eight it returns 34 when the minimum is two. To see this, suppose every site touched so far has odd first bit and let \(h\) sites remain untouched. The squares at touched sites are one modulo eight regardless of their later bits. If \(K\) untouched sites are odd, the number \(h-K\) of even sites is \(3\bmod4\), hence at least three. Given their locations and the grade, the bits distinguishing zero from two modulo four on the even sites are uniform subject to one parity constraint. Each is marginally fair. The expected input square is six at each even site and five at each odd one. Conditional on \(K\) the untouched sites have expected total input energy \(6h-K\), also after fixing the parity at one specified location compatibly with \(K\). Exchangeability weights the distribution of \(K\) by \(K/h\) in the odd branch and by \(1-K/h\) in the even one. Thus the latter branch exceeds the former in full physical mean by
\[
   \frac{2h\operatorname{Var}(K)}{\mathbb E[K](h-\mathbb E[K])}.
\]
For \(h\ge7\) at least two values of \(K\) have positive probability. The first \(n-6\) distinct sites touched must be odd, regardless of the intervening higher bits. Exactly three even sites remain in every feasible completion since their number is three modulo four. An odd number of these three must have value two modulo four. When learning this bit on the first even site, the other two bits stay fair under either choice, and two modulo four costs four on average compared with eight for zero modulo four. The algorithm chooses two. The remaining two bits must then agree, and choosing two on the second site makes both cheaper. This comparison is independent of the locations of the even sites still to be identified. The final bits put each odd site at magnitude one and each even site at magnitude two. Duplicating the input cost gives the stated energy.

## Exact upper-bit completion in a named parent

Let the physical congruence have modulus \(Q\), and use a dyadic register \(P\) divisible by \(2Q\) with \(8\mid P\). Fix a full parent \(z\bmod P/2\). Its centered lift \(r\) has entries in \([-P/4,P/4)\). Write the top bits \(u\in\mathbb F_2^D\) by \(z=r+(P/2)u\bmod P\). The original graph is constant on this parent. Additional affine conditions of rank \(k\) on these translations, together with the modular grade, impose at most \(k+1\) independent binary equations. Indeed the grade changes from that of \(r\) by \(P\,r\cdot u\bmod 2P\). The exact physical price is
\[
 \sum_i r_i^2 + \sum_i \big(P^2/4-P|r_i|\big)u_i .
\]
For an attained syndrome, dynamic programming over the columns of these equations minimizes this cost in \(O(D2^{k+1})\) arithmetic operations and returns an attaining lift. A flag excludes the zero physical word when required.

Under the uniform law on an attained fiber, at least \(D-k-1\) coordinates of \(u\) are fair, since that is a lower bound on its binary dimension. Each fair coordinate has mean squared price \(P^2/16+(|r_i|-P/4)^2\). Thus the whole modular shell in this parent has true mean at least \((D-k-1)P^2/16\), also after deleting zero if a word remains. The same bound holds over unions of these parents when the rank bound holds throughout. Increasing the register precision under the original congruence can therefore move the first moment farther from the first grade. [Moment comparison across all register precisions](ALL_PERIOD_MODULAR_MOMENT_OBSTRUCTION.md)

For several top bits write \(h=P/2^j\), where \(Q\mid h\) and \(2P\mid h^2\). In a named parent \(r\bmod h\) put \(z=r+h u\bmod P\). The grade is empty unless \(2h\mid g-\|r\|^2\), and otherwise imposes the single linear congruence \(r\cdot u=(g-\|r\|^2)/(2h)\bmod 2^j\). Combine it with the other affine congruences acting on \(u\) and compute the attained syndrome group by Smith form. If its order is \(S\) and column \(i\) has order \(d_i\), each syndrome transition at that site needs only the cheapest representative of \(u_i\bmod d_i\). Its centered physical price follows by ordinary rounding in the progression \(r_i+h u_i\bmod h d_i\). For a nonzero flag at a zero-cost transition, also check the nearest nonzero alternatives if available. The dynamic program costs \(O(DS\max_i d_i)\) polynomial-bit operations. With \(k\) additional scalar checks the order is at most \(2^{j(k+1)}\). This optimizes all compatible high bits jointly. The calculation uses the specified full low-bit parent. Acquiring a parent containing a physical minimum is the remaining search.
