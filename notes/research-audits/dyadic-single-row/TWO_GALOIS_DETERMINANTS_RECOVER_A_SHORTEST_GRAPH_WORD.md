# Two Galois determinants recover a shortest graph word

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\pi=1-\zeta_{2n}\), with \(n\ge4\) dyadic. The input is a graph \(L=\{(x,y)\in R^2:y-ux\in kR\}\) in its two coefficient charts, for a binary-written power of two \(k\ge2\). Its squared cost is \(q(x,y)=q_0(x)+q_0(y)\), with \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). A verified isometry to such a graph transports the result. Recovery of hidden coordinate charts has its own cost.

Choose \(\sigma:\zeta\mapsto\zeta^{5^{2^a}}\), let \(F=K^{\langle\sigma\rangle}\) and \(f=[F:\mathbb Q]\), and compute
\[
  J_j=(k,u-\sigma^j u)R=(\pi)^{e_j},\quad
  D_j=(NJ_j)^{1/n},\quad Q_j=2^{\lfloor e_j/n\rfloor},
       \qquad j=1,2.
\]
In particular \(Q_j\le D_j<2Q_j\). For a rational squared cap \(B\), there is a deterministic decision and search algorithm returning an original shortest word if the ball through \(B\) is nonempty away from zero. Put \(G=B/\sqrt{D_1D_2}\). Its time, including all unsuccessful trials, is
\[
       2^{O\left(f+(1+G^4)\log^2(2n)\right)}\operatorname{poly}(\beta),
\]
where \(\beta\) is the original written bit length. Thus every fixed \(G\) and \(f=O(\log^2 n)\) give strict quasipolynomial complexity. The method enumerates two determinant values without an observer word. It complements the supplied-anchor determinant search and the Galois line count, which instead detects slopes over small subfields. [Exterior Fourier enumeration](ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md) · [Galois agreement and projective line count](GALOIS_AGREEMENT_AND_A_VANDERMONDE_BOUND_FOR_SHORT_GRAPH_LINES.md)

## Listing two determinants and using their recurrence

For a word \(w=(x,y)^t\), set \(d_j=\det(w,\sigma^j w)\). The two graph equations give \(d_j\equiv x(\sigma^j x)(\sigma^j u-u)\bmod kR\), so \(d_j\in J_j\subset Q_jR\). Write \(\operatorname{av}\) for the mean over all embeddings of \(K\). Hadamard at each embedding, followed by Cauchy–Schwarz across embeddings, gives
\[
       \operatorname{av}|\sigma' d_j| \le q(w),
\]
where the mean is over \(\sigma'\). If \(d_j\ne0\), the same mean is at least \(D_j\) by the norm of the ideal and AM–GM. In particular \(B<D_j\) forces \(d_j=0\) throughout the cap.

For \(d_1d_2\ne0\), list the integral elements \(d_j/Q_j\) with embedding absolute mean at most \(B/Q_j\), allowing a superset. At a proposed pair with \(d_1\ne0\), compute the kernel \(W\subset K\) of the rational linear operator
\[
       z\longmapsto d_1\sigma^2 z-d_2\sigma z+(\sigma d_1)z .
\]
At a true pair, Cramer's rule for the columns \(w,\sigma w,\sigma^2w\) gives this relation on both \(x\) and \(y\), since \(\det(\sigma w,\sigma^2 w)=\sigma d_1\).

For every proposed pair \(W\) has dimension at most two over \(F\). Three independent \(F\)-columns \(b_i\in K\) have nonzero determinant on the three rows \(b_i,\sigma b_i,\sigma^2 b_i\). To see this, divide the columns by \(b_1\) in the first row and by the corresponding conjugates in the other rows. Call the remaining first-row entries \(v,w'\). Subtract each preceding row from its successor, starting at the bottom. A zero minor would make \((\sigma w'-w')/(\sigma v-v)\) fixed by \(\sigma\). It would follow that \(w'-cv\in F\) for some \(c\in F\), contrary to independence. For columns from the kernel the three rows are dependent by the displayed equation and \(d_1\ne0\). This proves the dimension bound, including for false pairs. A fixed-order Galois determinant of this type has also been used to certify dependence of folded coordinates. [Consecutive Galois determinants](ONE_GALOIS_RATIO_AT_THE_COMPILED_UNARY_PRIME.md)

Form \(L\cap W^2\) by integer normal forms. If it has positive rank, compute a shortest word in its original induced metric, in ordinary dimension at most \(4f\). Test membership and physical cost on the original graph.

If \(d_1=0\), the projective line of \(w\) is fixed by \(\sigma\) and \(d_2=0\) as well. If \(d_2=0\), its slope belongs to \(\mathbb P^1(F_2)\), where \(F_2=K^{\langle\sigma^2\rangle}\) has degree at most \(2f\). One additional shortest-vector computation on \(L\cap F_2^2\) handles all these words, including the vertical axis. Here the integral reduction is essential. For a slope \((a,b)\in O_{F_2}^2\setminus\{0\}\), its parameter ideal lies between \(k(a,b)^{-1}R\) and \((a,b)^{-1}R\). At the unique dyadic prime this ideal is \(\pi^s I R\) for a fractional lower-field ideal \(I\) and \(0\le s<[K:F_2]\), by division of its extra exponent by the ramification index. All its power-basis packets belong to \(I\) with the same inherited lower weight \(a\bar a+b\bar b\). By trace orthogonality a word using at least two packets costs at least twice the lower minimum. Multiplying a lower minimizer by \(1+i\) gives a feasible lower word at precisely that cost, since the lower dyadic uniformizer divides \(1+i\). A single occupied packet rotates into the lower field. Thus each eligible line attains its own minimum on \(F_2^2\), including when the parameter ideal is nonprincipal. [Single-packet descent](SHARED_SUBFIELD_METRICS_FOR_SHORT_LINES.md)

If either \(B<D_j\), the lower section alone decides this cap. Otherwise compute both lists and compare all nonzero section winners and the lower winner. If the smallest verified cost exceeds \(B\) the cap is empty. A shortest word through a nonempty cap occurs in one of the sections, or its line supplies an equally short lower winner. This gives the exact first grade and a physical word. The general theorem does not promise a list of all ties.

## Cost of the Fourier lists and the geometric-mean condition

For \(z\in R\), extend its coefficient vector to the length-\(2n\) integer function \(h(j+n)=-h(j)\). Its normalized Fourier transform vanishes at even frequencies, and at each odd frequency it equals the corresponding embedding value of \(z\), up to the sign convention on the frequency, divided by \(n\). Hence \(\sum|\widehat h|=\operatorname{av}|\sigma' z|\). Given a bound \(A\) for this mean, set \(M=\max(1,\lceil\sqrt{2}A\rceil)\). Splitting real and imaginary parts represents \(h\) as the expectation of one of \(8n+1\) functions. These are zero or \(M\) times the real part of a character multiplied by \(1,-1,i,-i\). Use the absolute split coefficients divided by \(M\) as probabilities, with the unused mass at zero.

Hoeffding and a union bound show that some ordered sample of \(64M^2\lceil\log_2(4n+1)\rceil\) functions has average within \(1/4\) at every coordinate. Enumerate all such samples, evaluate the unscaled phases to absolute error at most \(1/(16M)\), and round the average. Recovering the true integer vector has a strict rounding margin on that sample. Reject non-antisymmetric outputs and verify all resulting physical candidates. Root-of-unity approximations at this precision, sample processing and the integer coefficients of every output have polynomial cost per sample in the dimension and written input. This is the elementary deterministic enumeration in the cited exterior search. The pair of lists costs
\[
   2^{O((1+B^2/Q_1^2+B^2/Q_2^2)\log^2(2n))}\operatorname{poly}(\beta).
\]
Computing the ideals and kernels, imposing the section by integer normal forms, and forming its inherited Gram take polynomial original height, including on false trials. Ordinary exact SVP adds a factor \(2^{O(f)}\operatorname{poly}(\beta)\) per pair.

When both \(D_j\le B\), each \(B/D_j\le B^2/(D_1D_2)=G^2\), giving the stated geometric-mean bound. The other cases required only the lower section. The Fourier lists measure an *arithmetic* mean of absolute values at the embeddings. A bound on a single element's absolute field norm alone does not imply that bound, as powers of \(1+\sqrt2\) already show in fields containing \(\sqrt2\).

There is also a promised-word version. If both taps of a first word are nonzero, the normalized means of \(d_j/Q_j\) are each at least one. An upper bound \(A_*\) on their product therefore permits listing each at budget \(A_*\), regardless of the original cap. A failure of this word-specific promise can leave only an incumbent. The input-only test above covers every word through its stated cap. To find the minimum without knowing a cap, double the integral trial grade starting at one and stop at the first successful search. The pure word \((0,k)\) bounds the number of trials by \(O(\log(2k))\). The last trial is less than \(2\mu\) when \(\mu>1\), and equals one when \(\mu=1\). This retains the same time bound with \(G=\mu/\sqrt{D_1D_2}\).

## A polynomial search at fixed Fourier bounds

Let \(L(M)\) be a nondecreasing upper bound for the least number of signed coset indicators needed to represent any integer-valued function of Fourier algebra norm at most \(M\) on a finite abelian group. Sanders's theorem gives a finite bound at every fixed \(M\) and permits \(L(M)\le\exp(M^{4+o(1)})\) as \(M\to\infty\). On \(C_{2m}\) with \(m\) a power of two, every nonsingleton subgroup contains the half turn. Subtracting the half-turn translate of a representation of an antisymmetric function \(h\) thus leaves only singleton differences. In the unnormalized counting norm its left side has size \(4\sum_{i<m}|h(i)|\) and each singleton contributes two. Consequently an integral coefficient vector of embedding absolute mean at most \(M\) satisfies \(\sum_{i<m}|h(i)|\le L(M)/2\). The exterior search previously used this support bound for an anchored determinant. [Sanders, Bounds in Cohen's Idempotent Theorem](https://doi.org/10.1007/s00041-020-09732-y) · [Above-modulus exterior Fourier search](ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md)

There is a uniform algorithm for listing all such taps that requires no numerical value for \(L(M)\). Fix the desired rational bound \(A\). Start at \(m=1\) with the integer coefficients of absolute value at most \(A\). At \(m=2d\), form all ordered pairs from the list for \(d\) and interleave their coefficients in the even and odd positions. For each resulting vector evaluate its embedding absolute mean in a certified rational interval of width at most \(1/4\). Keep it when the lower endpoint is at most \(A\).

For any wanted function on \(C_{2m}\), the two functions \(j\mapsto h(2j+b)\), \(b=0,1\), on \(C_m\) are antisymmetric under translation by \(d\). Restricting to a coset adds the Fourier coefficients of characters with the same restriction, after multiplication by unit phases. The triangle inequality bounds each restricted Fourier algebra norm by the original one. Induction therefore retains every wanted vector. At *every* step every retained vector has actual mean at most \(A+1/4\), directly from its own interval. Fourier inversion bounds each of its integer coefficients by the same quantity. To enclose the parent mean, one can evaluate its \(m\) conjugates from the coefficients with absolute error less than \(1/16\) per conjugate, followed by certified complex absolute values. Approximating each requisite root of unity to \(O(\log(2m)+\log(2+A))\) bits, with a fixed additive guard, suffices. Each trial has polynomial cost in \(m\) and written height with an absolute exponent.

The number retained at each degree \(m\) is at most \((2m+1)^{O(1+L(A+1/4))}\), by counting sums of signed coefficient units. Each level tries just the square of the preceding list size. Thus, with \(A=\max_j B/Q_j\) on the branch where \(D_1,D_2\le B\), the complete deterministic physical search costs
\[
   (2n+1)^{O(1+L(A+1/4))}\,2^{O(f)}\operatorname{poly}(\beta).
\]
If desired, one can run this supplier and the elementary Fourier supplier above in alternation and use the first complete lists. The same recurrence and physical checks apply to either superset.

In particular the search takes polynomial time for bounded \(A\) and \(f=O(\log n)\). For fixed \(0<\eta<1/4\) and \(A=O((\log\log(n+16))^{1/4-\eta})\), one has \(L(A+1/4)\le(\log n)^{o(1)}\le\lceil\log_2 n\rceil\) for all sufficiently large \(n\). Indeed one may choose \(\delta>0\) with \((4+\delta)(1/4-\eta)<1\). The search takes \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) in this regime for \(f=O(\log^2 n)\). On the nonzero branch \(A<2G^2\), so \(G=O((\log\log(n+16))^{1/8-\eta})\), \(0<\eta<1/8\), gives the same conclusion from the geometric-mean condition alone. The algorithm is complete for every \(n\), including dimensions before either asymptotic inequality applies. Doubling the trial grade as above preserves each bound.

More directly, if a first word is known to have \(\sum_i|(d_j/Q_j)_i|\le S\) for both \(j\), one can enumerate the two sums of at most \(S\) signed coordinate units. Together with the zero-determinant branch this returns an original winner in \((2n+1)^{O(1+S)}2^{O(f)}\operatorname{poly}(\beta)\), irrespective of the cap ratios. This last running time supplies a global winner under the stated promise on one first word.

## A family in which both determinants are nonzero

Take \(t\ge32\) dyadic, \(n=t^2\), \(k=2t^2\), \(u=t+1+t^2X\), where \(X=\zeta_{2n}\). The multiplier is a unit modulo \(k\). At the coarse modulus \(t^2\), use integral parameters \(a,b\in R\) defined by
\[
          x=a+(t-1)b,\qquad y=(t+1)a-b.
\]
The columns have determinant \(-t^2\), the first row contains one, and \(y-(t+1)x=-t^2b\). Consequently this is the full coarse graph. The remaining condition is \(b=X(a+b)\bmod2R\). This is the planar reconstruction used in the binary distance certificate, here with a monomial residual. [Planar parametrization and a Sidon residual](MEASURING_A_SIDON_DIGIT_AFTER_A_PLANAR_GRAPH_RECONSTRUCTION.md)

If \(h=a+b\bmod2\) vanishes, both parameters are even. Otherwise let \(r\) denote its Hamming weight. Then \(b=Xh\) has binary weight \(r\) and \(a=h+Xh\) has even binary weight. If \(2\le r\le3\), that latter weight is positive because a shift-invariant binary vector with positive weight below \(n\) cannot exist. If \(r>3\), the second parameter alone excludes cost three. Thus the least nonzero raw cost \(q_0(a)+q_0(b)\) is three and all raw ties have \(a=A X^i+C X^{i+1}\), \(b=D X^{i+1}\), for independent signs \(A,C,D\), with the signed wrap convention.

The physical cost is
\[
 (t^2+2t+2)q_0(a)+(t^2-2t+2)q_0(b)-4\langle a,b\rangle .
\]
On those raw ties it is least exactly at \(D=C\), giving \(\mu=3t^2+2t+2\). Raw squared cost at least four yields physical cost at least \(4(t-2)^2>\mu\), since after swapping the outputs the planar map is \(tI+\left(\begin{smallmatrix}1&-1\\1&-1\end{smallmatrix}\right)\) and the error has operator norm two. The full first shell comprises \(4n\) words, the signed rotations of
\[
       (1+\epsilon tX,\ t+1+\epsilon tX),\qquad \epsilon\in\{1,-1\}.
\]
Each slope generates \(K\), since the ratio of the second coordinate to the first is \(1+t/(1+\epsilon tX)\), an invertible fractional linear function of \(X\).

Use \(\sigma X=X^5\), so \(F=\mathbb Q(i)\). On each displayed representative the two determinants are \(\epsilon t^2(X-X^{5^j})\). Both survive. Also \(D_1=t^2 2^{4/n}\), \(D_2=t^2 2^{8/n}\) and \(Q_1=Q_2=t^2\), since the dyadic valuations of \(X^4-1,X^{24}-1\) are respectively four and eight for \(n>8\). Thus \(\mu/D_j\) tends to three. The number of distinct projective \(\sigma\)-conjugates of either first line is \(n/2\). The two determinants locate its coordinates in a field-linear section of ordinary dimension at most eight, even though the slope itself has degree \(n\). Both cubic projections already contain all \(2^n\) sign vectors through the original cap. This example has \(\mu/g(L)\to3/2\). The larger-minimum Sidon construction cited above uses a different residual and certifies its firsts by a binary distance bound.

For a finite replay take \(n=16,t=32\) in the same formulas. The elementary proof needs only \(n>8\) and \(t\ge32\) for the initial shell calculation. The following integer check visits every raw word through three, enforcing the cyclic binary constraint directly. The operator bound excludes all remaining raw words.

~~~python
from itertools import combinations, product

n, t = 16, 32
grades = []
for weight in range(1, 4):
    for sites in combinations(range(2*n), weight):
        for signs in product((-1, 1), repeat=weight):
            word = [0] * (2*n)
            for i, sign in zip(sites, signs):
                word[i] = sign
            a, b = word[:n], word[n:]
            if any((b[i]-a[i-1]-b[i-1]) % 2 for i in range(n)):
                continue
            x = [v+(t-1)*w for v, w in zip(a, b)]
            y = [(t+1)*v-w for v, w in zip(a, b)]
            grades.append(sum(z*z for z in x+y))
assert min(grades) == 3138
assert grades.count(3138) == 4*n
assert 4*(t-2)**2 > min(grades)
~~~

## Acquiring a bounded integral change of the graph multiplier

Suppose \(c\in R\) and \(\max_{\tau:K\to\mathbb C}|\tau c|\le H\). In the coordinates \((x,y')=(x,y-cx)\) the graph multiplier is \(u-c\). Write \(q'=q_0(x)+q_0(y')\), and retain the original cost \(q=q_0(x)+q_0(y'+cx)\). Both triangular coordinate changes have operator norm at most \(1+H\) at every embedding. Thus \(q/C\le q'\le Cq\) for \(C=(1+H)^2\). Compute both determinant ideals with \(u-c\), enumerate the taps through \(CB\), and minimize the original \(q\) on every section from the recurrence.

There is also a complete treatment of the zero determinants under this change of metric. On an \(F_2\)-slope in the new coordinates the parameter ideal is still \(\pi^s I R\) in the notation above. Let \(\lambda\) be the lower minimum on \(I\) in the common *untransformed* packet metric for \(q'\). A feasible fixed packet of \(q'\)-cost at most \(2\lambda\) exists. Any parameter using \(t\) packets has \(q'\)-cost at least \(t\lambda\). A physical minimum on this line therefore uses \(t\le2C^2\) packets, since its \(q\)-cost lies between \(t\lambda/C\) and \(2C\lambda\). Multiplication by the two lower slope coordinates preserves this common packet support.

Enumerate every subset of at most \(\lfloor2C^2\rfloor\) packet positions. Intersect the graph with the subspace in which *both* transformed coordinates have those positions, solve SVP in the inherited original cost, and undo the change of coordinates. This costs \(n^{O(1+C^2)}2^{O(f C^2)}\operatorname{poly}(\beta)\), since \(F_2\) has degree at most \(2f\). It handles each zero-determinant line attaining the cap without knowing its slope. The inequalities also suffice when all words through the cap have a zero determinant. Every returned word is checked in the original coordinates.

The graph supplies the change of coordinates. For \(\gamma=\sigma,\sigma^2\) and each dyadic divisor \(Q\) of \(k\), center the integral coefficients of \(u-\gamma u\bmod QR\) to obtain \(b\). Solve the exact rational system
\[
      (1-\gamma)c_0=b,\qquad \operatorname{Tr}_{K/K^{\langle\gamma\rangle}}c_0=0 .
\]
Keep any integral solution. The system has at most one, as a fixed element of relative trace zero vanishes. If a true \(c\) of house at most \(H\) satisfies \(u-\gamma u-(c-\gamma c)\in QR\) and \(Q>4H\), Fourier inversion bounds every coefficient of \(c-\gamma c\) by \(2H\). Centering therefore recovers its literal value. In this case
\[
   c_0=c-\operatorname{Tr}_{K/K^{\langle\gamma\rangle}}(c)/
                          [K:K^{\langle\gamma\rangle}]
\]
is integral of house at most \(2H\). Indeed the fixed field is a standard dyadic subfield, and the normalized relative trace on the power-basis packets retains exactly the constant packet. For \(\gamma=\sigma\), subtracting the fixed part preserves both measured ideals. For \(\gamma=\sigma^2\), it preserves the second, which suffices when its determinant must vanish. The case of the trivial automorphism gives \(c_0=0\).

There are \(O(\log(2k))\) proposed changes and their computation by coefficient reduction and rational linear algebra costs polynomial original height. For each candidate measure a rational upper bound on its house to absolute error at most one and use the corresponding \(C\) to perform a complete physical cap search. One can alternate their computations, including \(c=0\) and direct enumeration of the original integer ball, and stop at the first completed search. Thus a false trial cannot force the cost of its large lists on the other trials. Another complete way to acquire a bounded \(c\) is to enumerate the recursive Fourier list at budget \(H\) and measure the house of each candidate. This alternative also covers the small-modulus cases directly.

In particular take fixed \(H\), and write \(Q_j,D_j,G=B/\sqrt{D_1D_2}\) for the ideals measured at a successful unknown \(u-c\). If \(Q_1>4H\), select \(Q=Q_1\) for \(\gamma=\sigma\) to recover both ideals. If \(Q_1\le4H\) and \(A=\max_j B/Q_j\), then \(B\le4HA\), and even the direct coefficient search costs at most \((4n+1)^{\lfloor B\rfloor}\operatorname{poly}(\beta)\), by \(|a|\le a^2\) for integer coordinates. For a condition only on \(G\), use \(C_0=(2+2H)^2\), which also covers rounding the measured house. If \(Q_1\le4H\) and \(D_2\le C_0B\), then \(B\le C_0G^2D_1\le8C_0 HG^2\). If \(D_2>C_0B\) and \(Q_2>4H\), the change recovered at \(Q=Q_2\) with \(\gamma=\sigma^2\) forces the second determinant to vanish. If \(D_2>C_0B\) and \(Q_2\le4H\), then \(B<8H/C_0\). These cases prove polynomial time for bounded shifted \(A\) or \(G\) and \(f=O(\log n)\). They also give strict quasipolynomial time in the preceding growing-budget regimes for \(f=O(\log^2 n)\), with the same uniform exponent on original bit length.

## A native graph with small determinant ideals before the change

In the preceding family take \(n=t^2,\ k=2t^2\), \(t\ge32\) dyadic, and change the written multiplier to \(u=t+1+t^2X+X^2\). With \(\sigma X=X^5\) its two native determinant ideals now have dyadic exponents \(8,16\). Indeed the added terms in the differences are \(X^2(1-X^8)\) and \(X^2(1-X^{48})\), with both the \(t^2\)-multiples and \(k\) of strictly higher valuation. Both \(D_j\) therefore tend to one. Subtracting the bounded change \(c=X^2\) recovers \(Q_1=Q_2=t^2\).

The exact physical first orbit can also be checked directly. Write \(d=b,\ e=a+X^2b\) in the preceding integral parametrization, and put \(h=e-(1+X^2)d\). The physical word and the residual test are
\[
       (td+h,\ te+(1+X^2)h),\qquad
       e=(X^{-1}+1+X^2)d\pmod{2R}.
\]
The cyclic support \(\{-1,0,2\}\) meets any distinct shift in at most one point for \(n>6\). The multiplier is a unit modulo two since its evaluation at one is odd. The raw squared grade \(q_0(d)+q_0(e)\) is even. If \(d\bmod2\) has weight two or three, the output has weight at least \(3r-r(r-1)\) for \(r=2,3\), by subtracting twice all pairwise overlaps. If \(r\ge4\), the output is nonzero. When \(r=1\), the output has weight three. Thus raw grade four consists exactly of the signed rotations of \((2,0),(0,2)\), and of \(d=1,\ e=A X^{-1}+B'+C'X^2\) with independent signs. There is no positive raw grade below four.

The error term \((h,(1+X^2)h)\) has operator norm at most five on \((d,e)\). Raw grades at least six therefore cost at least \(6(t-5)^2>4t^2-8t+32\). The two double units give \(4t^2-8t+32\) and \(4t^2+8t+12\), respectively. In the three-sign case the coefficient of \(2t\) in the physical grade is \(2+B'C'-2C'\ge-1\), and the constant term is nonnegative. Hence the whole physical first shell is the single signed orbit of
\[
    \bigl(2(t-1-X^2),\,-2(1+X^2)^2\bigr),
    \qquad \mu=4t^2-8t+32 .
\]
In particular \(\mu>n\), and both original projections contain all \(2^n\) sign words through this cap. The first projection is \(R\). The second is \((u,k)=\pi^2R\) since \(u\equiv1+X^2\bmod2\), and every sign word reduces to \((1+X)^{n-1}\bmod2\). The native geometric-mean budget grows linearly in \(n\). The decoder above acquires a passing change from \(u\) and computes an original winner in polynomial time without a supplied shift.

For a finite check at \(n=16,t=32\), enumerate the signed supports of size at most four in the \(32\) raw coordinates, together with their single double units. Testing the binary congruence above leaves 320 nonzero words. Repricing gives minimum 3872 and 32 physical ties. The bound at raw grade six excludes all other words.
