# The optimal Gaussian orientation of two coupled real projections

Alexander Kolpakov

Given a lattice with two real coordinates and the integral rotation \(i:(u,v)\mapsto(-v,u)\), one Gaussian Smith factor determines the orientation of minimum coupling index over **every rational Gaussian slope**. It also maximizes the covolume of the normalized lattice of possible carries. The algorithm is deterministic and polynomial in the input bits. It uses the full coupling on the original lattice and works at arbitrary ordinary rank.

## The index identity

Let \(T\) be the real projection of the written lattice \(\Omega\). Its imaginary projection is the same \(T\) by the rotation. Assume \(T\) is a lattice of rank \(D\) in its real span and \(\Omega\) has full rank in \(T+iT\). Let \(A=\Omega\cap T\) be the pure real lattice. A lift \((u,v)\in\Omega\) determines \([v]=\eta[u]\) in \(G=T/A\), where \(\eta^2=-1\). In the cyclotomic application these lattices and the lifts of a basis of \(T\) are computed by rational linear algebra and integer Hermite forms. The physical energy is \(q_\beta(u)+q_\beta(v)\), with the same positive form on both coordinates. [Real-arm graph and its exact readout](REAL_IDEAL_PARITY_GRAPH.md)

Give \(G\) its \(\mathbb Z[i]\)-module structure by making \(i\) act as \(\eta\). There is an explicit Gaussian module isomorphism
\[
       (T+iT)/\Omega\ \longrightarrow\ G,\qquad
              u+iv\longmapsto [v]-\eta[u].
\]
It is surjective with the defining graph as kernel. On \(i(u+iv)\) its value is \([u]+\eta[v]\), which is \(\eta\) times the original value. Write \(H=|G|\).

Every \(0\ne g\in\mathbb Q(i)\) is a real rational multiple of a primitive Gaussian integer \(a+ib\), with \(\gcd(a,b)=1\). Such real multipliers preserve the coupling index. Write \(T_g=\operatorname{Re}(g\Omega)\), \(A_g=(g\Omega)\cap T_g\), and \(H_g=[T_g:A_g]\). For integral primitive \(g\), the real projection consists of \(a u-bv\). The two pure axes of \(\Omega\) give \(aA+bA=A\subseteq T_g\subseteq T\). Reducing its points modulo \(A\) gives
\[
       T_g/A=(a-b\eta)G=\bar gG,\qquad
       [T:T_g]=|G/\bar gG|.
\]
The real determinant of Gaussian multiplication on the two \(D\)-dimensional coordinates is \(N(g)^D\), where \(N(g)=a^2+b^2\). The new square ambient lattice \(T_g+iT_g\) has index \([T:T_g]^2\) in the old one. Dividing the indices gives
\[
           H_g=\frac{H\,N(g)^D}{|G/\bar gG|^2}.                       \tag{1}
\]

## The middle Gaussian Smith factor

Use a written integer basis of \(T\) to identify \(T+iT\) with \(\mathcal O^D\), \(\mathcal O=\mathbb Z[i]\). Compute the invariant factors
\[
       G\simeq\bigoplus_{j=1}^{D}\mathcal O/(d_j),\qquad
                 d_1\mid d_2\mid\cdots\mid d_D ,
\]
padding with units. They are all nonzero. Write \(m=\lceil D/2\rceil\), the lower median for even \(D\). Then
\[
        g_*=\overline{d_m},\qquad
        \min_{g\in\mathbb Q(i)^\times}H_g
          =\prod_{j<m}N(d_m/d_j)\prod_{j>m}N(d_j/d_m).                \tag{2}
\]
A Gaussian unit multiplying \(g_*\) has no effect.

Indeed, \(|G/\bar gG|=\prod_j N(\gcd(d_j,\bar g))\). At any Gaussian prime \(\mathfrak p\), let \(e_j=v_{\mathfrak p}(d_j)\) and \(t=v_{\mathfrak p}(\bar g)\). Its contribution to (1) is \((N\mathfrak p)^{\sum_j|e_j-t|}\). The ordered valuations have a simultaneous minimizing choice \(t=e_m\) at every prime, including the ramified prime and primes absent from the data. This yields (2) if the chosen \(g_*\) is primitive.

To verify primitivity, suppose that a rational prime \(p\) divides \(d_m\) as a Gaussian integer. Every one of the final \(D-m+1=\lfloor D/2\rfloor+1\) summands then surjects onto \(\mathcal O/(p)\). Additively \(\mathcal O/(p)\simeq\mathbb F_p^2\), also when \(p=2\). It follows that \(\dim_{\mathbb F_p}G/pG>D\). But \(G=T/A\) is additively a quotient of a free group of rank \(D\). This contradiction proves the unrestricted local optimum is achieved by a primitive Gaussian element. For \(D=1\) the formula gives minimum index one.

## Carries, determinants and using the output

For \(g=a+ib\), the carry \(c=a v-bu\) is the **imaginary** projection of \(\bar g\Omega\). Modulo \(A\) its image is \((a\eta-b)G=\eta gG=gG\). Thus for this convention the optimal *carry coefficients* are \(a+ib=d_m\) and the optimal *multiplication applied to the physical word* is \(\overline{d_m}\). Direct addition of the real and imaginary squares gives
\[
       q_\beta(u)+q_\beta(v)
        =\frac{q_\beta(a u+bv)+q_\beta(a v-bu)}{N(g)} .
\]
Consequently the normalized carry lattice has covolume
\[
   \operatorname{covol}_\beta(T_{\bar g})/N(g)^{D/2}
       =\operatorname{covol}_\beta(T)\sqrt{H/H_{\bar g}}.             \tag{3}
\]
The same number is \(\sqrt{\operatorname{covol}(\Omega)/H_{\bar g}}\) in the physical product metric. Hence (2) maximizes the actual normalized carry covolume. One forms the new lattice and its projections by exact arithmetic, prices words in the rotated chart with the factor \(1/N(g)\), and divides the resulting rotated word by \(\bar g\) to recover its original coordinates. The orientation can be used before the real-arm coset algorithm. The determinant does not determine the new projected lattice shape or its count of points through the true first energy.

## Factor-free bit cost

Here is a modular Smith algorithm sufficient for (2), without transformation matrices in its output. Ordinary integer Hermite form computes \(H=[T+iT:\Omega]\). An integer generating set of \(\Omega\) is also a generating set over \(\mathcal O\), since the lattice is \(i\)-stable. Write its Gaussian columns in the chosen \(T\)-basis. The integer \(H\) annihilates \(G\), so it suffices to diagonalize this rectangular presentation in \(\mathcal O/(H)\). If \(H=1\), all factors are units.

* At a fresh pivot, move a nonzero residue \(x\) to the upper left of the remaining submatrix and normalize it to \(d=\gcd(x,H)\mid H\) by multiplying its row by a unit modulo \(H\). Explicitly, \(x/d\) has an inverse \(u_0\bmod K\) for \(K=H/d\). Set \(H_1=\gcd(H,K^e)\) for \(e=\lceil\log_2 N(H)\rceil\), using modular powering. The Gaussian integers \(K\) and \(H/H_1\) are coprime. Use Bézout CRT to choose \(u\equiv u_0\bmod K,\ u\equiv1\bmod H/H_1\). This \(u\) is a unit modulo \(H\) and \(ux\equiv d\bmod H\).
* If an entry \(y\) in the pivot row or column is not divisible by \(d\), apply a two-by-two unimodular Gaussian Bézout transformation on the corresponding columns or rows. It places \(\gcd(d,y)\), a proper divisor of \(d\), at the pivot. Restart the test. Divisibility of residue representatives by \(d\) is unambiguous because \(d\mid H\).
* When all entries of the first column are divisible by \(d\), clear that column by row subtractions. Clear the first row by column subtractions when its entries are divisible, applying the preceding decrease otherwise. If any entry in the remaining interior fails divisibility, add its row to the cleared first row. The pivot remains \(d\) and the offending entry is now available for a column decrease. If every entry is divisible, freeze \(d\) and continue on the remaining submatrix. A zero remaining submatrix contributes \(H\) at each remaining diagonal position, since its free target modulo \(H\) is \(\mathcal O/(H)\).

All operations can be reduced modulo \(H\) after each step. Each restarted pass decreases a positive norm dividing \(N(H)\) by a factor of at least two. A completed pivot divides every following entry, a property preserved by subsequent row and column operations and reduction modulo \(H\). Thus there are \(O(D\log(2H))\) passes, each using polynomially many Gaussian divisions, exact Bézout operations and arithmetic operations on polynomial-bit integers. Gaussian Euclidean division by nearest lattice point halves the norm of a nonzero remainder at every step. The resulting diagonal factors have the required Gaussian cyclic cokernels and divisibility order. Their norms and the multiplier \(g_*\) have polynomial bit length. Reading the chart, verifying the integral action, forming the arithmetic indices and computing the new chart all have polynomial bit cost. [Gaussian integer arithmetic](https://fredrikj.net/fdoc/html/algorithms/number-theory/gaussian-integers.html) · [Smith forms over rings of integers](https://www.math.utoronto.ca/~ila/Cohen%20--%20Advanced%20topics%20in%20computational%20number%20theory.pdf#page=56)

The earlier Gaussian phase median concerns individual unary words \(et\), \(e\in\mathbb Q(i)^\times,\ t\in K^+\), through a supplied energy. It uses ideal valuations and enumerates corrections to a central phase before real-ideal SVP tests. Formula (2) optimizes the index of the **entire coupled module** in one Gaussian Smith computation at any rank, without a cutoff or ideal factorization. It retains all mixed words and leaves their energy minimization to a joint search. The conjugation-stable descent and uniform lower bounds for sorting by one arm still apply to the corresponding real-arm instances. [Gaussian phase median for individual words](GAUSSIAN_PHASE_MEDIAN_DESCENT.md) · [Real-arm joint minimum](REAL_IDEAL_PARITY_GRAPH.md) · [Reflection defect](REFLECTION_CHILD_PRICING.md)
