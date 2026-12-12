# One delayed coefficient suffices for the unrestricted first minimum

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and let \(X\) act by the signed cyclic shift in the coefficient basis. Write \(E=e_1 e_1^{\mathsf T}\) at track rank \(r\). Consider the graph
\[
 \Gamma=\{(x,y)\in R^r\oplus R^r:
           y=(A+bXE)x\bmod QR^r\},\qquad Q=2^k .
\]
The physical energy is \(q_0(x)+q_0(y)\), the sum of all integer coefficient squares. Here \(A\) is an ordinary integer matrix. Only the first output at a site reads the preceding site, and it reads one scalar there.

Every fixed-rank marked Euclidean first-minimum problem in the coefficient reduction has a deterministic polynomial-bit search reduction to this graph, at the same degree and with \(r\) input and \(r\) output tracks. One can prescribe any number of initial modulus bits to equal the graph of \(I+2XE\). A shortest graph word gives a shortest source word. A separate algorithm below solves the displayed graph in the requested time if a measured two-dimensional squared length is \(O_r(\log^2 n)\).

## The local equations for a cyclic numerator

Start with the [coefficient reduction](../../COEFFICIENT_REDUCTION.md), the [same-rank cyclic quotient](SAME_RANK_CYCLIC_CUBE.md) and its deterministic [all-coordinate unit construction](POLYNOMIAL_BIT_PATH_CHARTS.md#a-single-path-for-the-all-input-reduction). They give an odd integer \(m>1\) and the lattice
\[
       V=\mathbb Z^{rn}+\mathbb Z u/m,\qquad
       u_{j,i}=a_j \xi^i\bmod m,\quad i=0,\ldots,n-1 ,
\]
where \(a_j,\xi\) are units modulo \(m\) and \(\xi^n=-1\bmod m\). Their search decoder accepts any shortest word of \(V\). Its minimum lies strictly below the squared length of an integer axis. Set \(N=mV\). The integer \(B=m^2\) bounds its minimum. Every minimizing word of \(N\) has a nonzero parameter multiplying \(u\bmod m\), so **every coefficient in its first track is nonzero modulo \(m\)**.

Put \(\omega=\xi^{-1}\bmod m\) and \(\lambda_j=a_j/a_1\bmod m\). Use centered integer representatives. Define a square matrix over \(R\) by
\[
    (Cx)_1=(X-\omega)x_1,\qquad
    (Cx)_j=x_j-\lambda_j x_1\quad(2\le j\le r).
\]
Then \(N=\ker(C\bmod m)\). Indeed the first equation gives \(x_{1,i}=\xi^i x_{1,0}\). The signed seam equation is satisfied because \(\xi^n=-1\). The other equations fix every remaining track, and the unit \(a_1\) identifies its parameter. The proof holds at composite \(m\), including its prime powers. In coefficient operator norm \(\|C/m\|\le 2r\), by the triangle inequality on each shifted block.

## A binary modulus with a prescribed prefix

Take any written \(M=2^\ell\ge2\), put \(P=I+2XE\), and use \(K=3+2rM\), so that \(\|P+(M/m)C\|\le K\). Choose a multiple \(D\) of \(M\) with \(D\ge16(K+1)(B+1)\). Set
\[
       L=B[1+(D+K)^2],\qquad
       Q=\text{the least power of two strictly greater than } L,
       \qquad H=D I+P+M m^{-1} C\bmod Q .
\]
All integers and matrices have polynomial binary length in the source and \(\log M\). The inverse exists because \(m\) is odd. This slope has the displayed form \(A+bXE\) and reduces to \(P\bmod M\). In particular its only delayed coefficient is \(b=2+M m^{-1}\bmod Q\).

For \(0\ne x\in N\), take \(y=(D I+P+(M/m)C)x\) exactly in \(R^r\). This graph word has energy between \([1+(D-K)^2]q_0(x)\) and \([1+(D+K)^2]q_0(x)\). A numerator axis of length \(m\) gives the graph incumbent \(L\). Conversely any graph word at energy at most \(L\) has
\[
   m y-\big(mD I+mP+M C\big)x\ \in Q R^r,\qquad
   \big\|m y-(mD I+mP+M C)x\big\|
       \le m\sqrt{1+(D+K)^2}\sqrt L=L<Q .
\]
All these residual coefficients vanish. Since \(\gcd(m,M)=1\), this forces \(x\in N\) and exactly the stated \(y\). Nonzero words have \(x\ne0\).

For every integer \(s\le B\),
\[
      s[1+(D+K)^2]<(s+1)[1+(D-K)^2]
\]
by \(4DKB<1+(D-K)^2\). Therefore all graph minima project onto numerator minima, even if the final metric selects among tied numerator words. Dividing the first arm by \(m\) and applying the cyclic decoder recovers a shortest source word. For a graph-minimum value alone, dividing by \(1+D^2\) and rounding recovers \(\mu(N)\), since \((2DK+K^2)B<(1+D^2)/2\). The earlier value decoder then applies. The [separate unary proof](UNARY_DEGREE_ONE_DYADIC_GRAPH.md) uses a reciprocal ideal to give a scalar affine slope directly.

## Acquiring a short fraction and solving its entire graph

For arbitrary \(A,b,Q\), compute a shortest vector \((d,c)\) of the planar lattice \(c=db\bmod Q\) by Gauss reduction, and put \(\rho^2=d^2+c^2\). A vector \((1,[b]_Q)\) has squared norm \(<Q^2\) for \(Q\ge2\); hence \(d\ne0\). Choose its sign so \(d>0\). The algorithm below also works for any such pair, including even \(d\).

Write \(z=dy-cXEx\). At each site the coarse lattice is
\[
        \Lambda=\{(u,v)\in\mathbb Z^{2r}:v=dAu\bmod Q\}.
\]
The exact fine equation in these coordinates is
\[
           z-dAx-(db-c)XEx=0\bmod dQ .
\]
This equation implies \(z+cXEx\in dR^r\) and recovers the original graph by division. Every fine vector lies in \(\Lambda^n\). Conversely \(d\Lambda^n\) satisfies all fine equations because \(Q\mid db-c\). Division by \(d\bmod Q\) is unnecessary.

On a single site use the positive form
\[
   g(u,v)=\|u\|^2+d^{-2}(\|v\|^2+c^2|u_1|^2)
\]
and let \(\lambda\) be its minimum on \(\Lambda\setminus0\). An ordinary fixed-dimensional shortest-vector calculation computes it. Place a shortest local vector on one site and multiply it by \(d\). For \(n\ge2\) its shifted term occupies another site, so the physical energy is exactly \(d^2\lambda\). For all words the sum of the local forms differs from the physical energy only by a cross term \(2c\langle z,XEx\rangle/d^2\). Cauchy–Schwarz and twice the geometric mean bound its magnitude by
\[
         \frac{|c|}{\sqrt{d^2+c^2}}\sum_i g(x_i,z_i).
\]
Thus a minimizing word has at most
\[
       \frac{d^2}{1-|c|/\sqrt{d^2+c^2}}
        =d^2+c^2+|c|\sqrt{d^2+c^2}\le 2\rho^2
\]
occupied sites in \((x,z)\). Moreover those sites form a connected set of the cycle. If two occupied components are separated by a vacant site, their contributions to each fine equation have disjoint site supports. Each component separately satisfies the equation, and their physical energies add. Two nonzero components would contradict shortestness.

Rotate a winner into one fixed interval of length \(s=\min(n,2\rho^2)\). Set all other \((x_i,z_i)\) to zero, keep **all** fine equations including the signed seam, and obtain a basis by integer HNF. Exact ordinary SVP on the resulting lattice with its physical metric returns a global shortest word in \(2^{O(rs)}\operatorname{poly}(\beta)\) bit time using the single-exponential Euclidean SVP algorithm. One can use its integral physical lattice by mapping the HNF basis to \((x,(z+cXEx)/d)\). Thus \(\rho=O_r(\log n)\) gives \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) even when \(Q\) has arbitrarily many bits. An input and output need only one minimizing word. [Euclidean SVP algorithm](https://doi.org/10.1137/100811970)

On every cyclic-numerator output above the first input track is occupied at every site of every shortest graph word. A denominator shear preserves that track. Consequently \(2\rho^2\ge n\) on those outputs. The reduction and localized solver together identify a remaining problem even on this single nearest-neighbor equation: price a shortest word with full cyclic support when the planar fraction has large norm. Spatial bandwidth is already one there.

In fact the planar computation recovers the hidden odd modulus exactly on these outputs, even given only \(A,b,Q\). The primitive vector \(v=(m,2m+M)\) belongs to the planar lattice, and \(Q>\|v\|^2\) by the chosen scales. Every independent vector \(w\) in that lattice has \(|\det(v,w)|\ge Q\), hence \(\|w\|>\|v\|\). Gauss reduction returns \(v\) with the positive-first convention and gives \(m,M\). Centered modulo \(Q\), the entries \(m(A_{11}-1)\) and \(mA_{j1}\) for \(j>1\) are exactly \(mD-M\omega\) and \(-M\lambda_j\), respectively. Their magnitudes are below \(Q/2\). Reduction modulo \(m\) and inversion of \(-M\) recover \(\omega,\lambda_j\); the first centered integer then gives \(D\). The whole cyclic numerator and the fine metric are thus available in polynomial bit time. For any named parameter its centered numerator can be computed and repriced directly. Finding a minimizing parameter from these data remains the unrestricted operation.

## Exact transfer at small additive order

A complementary algorithm uses \(T=Q/\gcd(Q,b)\), the additive order of the tap. Use states \(s,t\in\mathbb Z/T\). A single transition minimizes \(\|u\|^2+\|v\|^2\) over ordinary integer \(r\)-vectors subject to
\[
               u_1=t\bmod T,\qquad v=Au+bs e_1\bmod Q .
\]
HNF and fixed-dimensional CVP give this minimum and a witness in polynomial bit time. Keep separate prices for a zero site and a nonzero site. When the coset contains zero, the nonzero price is the ordinary shortest-vector price of the homogeneous lattice. The enumeration of \((s,t)\) costs \(T^2\operatorname{poly}_r(\beta)\).

Compose \(n\) transitions using min-plus matrix products with a flag recording whether any site is nonzero. Take the cheapest flagged path from \(s\) to \(-s\), minimizing over the initial \(s\). The endpoint sign implements the negacyclic seam. The minimizing transition witnesses assemble into an actual graph word because \(b u_1\bmod Q\) depends only on its state. Repeated squaring costs \(O(T^3\log(2n))\) arithmetic operations; predecessor expansion takes polynomial time in \(n\). This is a specialization of [physical glue pricing](PHYSICAL_GLUE_TREE_COST.md). Both this algorithm and the short-fraction algorithm apply to any integer modulus \(Q\ge2\).

Taking the faster bound gives the target time for every coefficient at every \(Q\) with \(\log Q=O_r(\log^2 n)\), and also for arbitrary larger \(Q\) when \(\log T=O_r(\log^2 n)\) or \(\rho^2=O_r(\log^2 n)\). With \(M\ge4\) the compiler gives \(T=Q/2\). The transfer algorithm then has binary state length essentially \(\log Q\) even though its graph has only nearest-neighbor interactions.

An exhaustive small-instance check compared the local congruence graph against its cyclic numerator for \((n,r,m)=(2,1,65),(2,2,5),(4,1,17)\), with respective \(\xi=8,2,2\) and track multipliers \((1),(1,2),(1)\). At prescribed prefixes \(M=8,4,16\), the graph grades decoded to \(65,10,85\) respectively. All words through the proved incumbent were considered using the global norm bound on \(x\). These examples test the sign, composite modulus, grade decoder and coupling between tracks.

Seven additional scalar graphs at \(n=4,8\) and \(Q=4,8\) compared the flagged transfer, an exhaustive centered-residue search and the fixed support interval. Their minima agreed, including cases with even \(d\) and with \(c=0\).
