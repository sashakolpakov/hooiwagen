# Individual dyadic Brandt entries and the norm-six test

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(d=n/2\), \(R=O_K\), \(\pi=1-\zeta\), and \(\lambda=\pi\bar\pi\). The unique dyadic prime of \(F\) is \((\lambda)\), its residue field has two elements, and \((2)=(\lambda)^d\). In the totally definite quaternion algebra \(D=K+KS\), \(S^2=-1,\ Sz=\bar zS\), put
\[
 O_0=R+RS,\qquad B=R+R(1+S)/\lambda .
\]
The algebra splits at each finite place, \(B\) is maximal and \(\lambda B\subset O_0\). The ordinary coefficient energy of \(a=u+vS\) is \(q_0(a)=\operatorname{av}_F(\operatorname{nrd}a)\), the sum of squares in the two cyclotomic power bases. We use that \(F\) has odd class number and every totally positive unit is a square. [Order and normalization proofs](PROJECTIVE_RIGHT_ORDER_DESCENT.md) · [Class arithmetic](DYADIC_WITTPIC_CLASS_STATES.md)

**The standard diagonal entries through distance \(Cn\) are computable deterministically in polynomial time for each fixed \(C\).** Through the initial range \(k+2<3n/4\) they have an explicit formula. The particular sphere at depth \(n/2-1\) needed for the norm-six example contains \(2^{n/2-O(\log n)}\) different global conjugacy types. An off-diagonal algorithm below has a measurable chart-dependent cost.

## The sphere and its normalization

Vertices of the dyadic Bruhat–Tits tree are homothety classes of two-dimensional \(O_{F,2}\)-lattices, or their endomorphism orders. Adjacency means that one lattice has an index-two representative in the other. With the odd completions of a maximal order \(B_0\) fixed, each vertex gives a literal global order by changing just its dyadic completion. Write \(C_k(B_0,B_1)\) for the number of vertices **at distance exactly \(k\)** from \(B_0\) whose global order is rationally conjugate to \(B_1\). Each literal vertex is counted once. The sphere has size \(1\) at \(k=0\), and \(3\cdot2^{k-1}\) otherwise.

A nonbacktracking path on the tree is the unique geodesic to its last vertex. On the type quotient one counts all literal neighbors with multiplicity. In operator notation \(C_0=1\), \(C_2=C_1^2-3\), and \(C_k=C_1 C_{k-1}-2 C_{k-2}\) for \(k\ge3\). The ideal-class Hecke operator counting *all* subideals of relative norm \((\lambda)^k\) also includes primitive spheres at \(k-2,k-4,\ldots\), by removing common central powers of \(\lambda\).

Suppose \(a\in D^\times\) conjugates \(B_0\) to a vertex at distance \(k\), with \(B_1=B_0\). At every odd prime it normalizes the fixed matrix order, so its two elementary divisors have equal valuation. At two let their valuations be \(i\le j\), with \(j-i=k\). The norm ideal of \(a\) is \((\lambda)^\epsilon J^2\) with \(\epsilon=k\bmod 2\). Since \(J^2\) is principal and the class number is odd, \(J\) is principal. Central rescaling and taking a square root of the remaining totally positive unit give a representative with
\[
   \operatorname{nrd}(a)=\lambda^\epsilon,\qquad
   i=-\lfloor k/2\rfloor,\qquad
   \lambda^{\lfloor k/2\rfloor}a\in B_0 .
\]
A normalized representative of a given projective conjugator is unique up to sign. Each vertex in the orbit has as many such representatives as there are norm-one elements normalizing \(B_0\) everywhere. These are precisely its norm-one units, by the elementary divisors. These quaternion tree quotients have an established theory, including explicit computations at small conductors and asymptotic results on their coranks. [Ingalls–Jordan–Keeton–Logan–Zaytman, quotient graphs](https://arxiv.org/abs/2001.01695) · [Global coranks](https://doi.org/10.1112/jlms.12952)

For \(B_0=B\), set \(b=\pi^{-\epsilon}a\) by left multiplication. Its reduced norm is one, both coefficients are integral at odd places, and both have denominator exponent at most \(k+2\) at \(\pi\). Indeed \(\lambda^{\lfloor k/2\rfloor+1}a\in O_0\), \(v_\pi(\lambda)=2\), and division by \(\pi^\epsilon\) gives the stated exponent. Thus
\[
                  s_k=2^{\lceil(k+2)/n\rceil}
\]
clears \(b\), and \(q_0(s_k b)=s_k^2\). Enumerate all integral pairs of this energy. Their coordinate one-norm is at most \(s_k^2\), so \((4n+1)^{s_k^2}\) signed coordinate lists suffice. Deduplicate, test the full field equation \(\operatorname{nrd}(b)=1\), and test the radius of \(a=\pi^\epsilon b\). In the \(R\)-basis \(1,(1+S)/\lambda\), the coefficients of \(u+vS\) are \(u-v,\lambda v\). The least integer \(j\) with \(\lambda^j a\in B_2\) gives the exact distance \(\epsilon+2j\). All odd completions are unchanged since \(a\) is a unit there. Divide the successful count by the norm-one stabilizer size below. For \(k\le Cn\) the enumeration exponent is \(O(4^{C+1})\). The tests use polynomial-bit cyclotomic arithmetic. A supplied conjugation identifying an input order with \(B\) gives the same result.

## First positive radii

For \(k+2<3n/4\) the only positive entries are the listed columns which fall in this range.

| Radius \(k\) | \(0\) | \(1\) | \(d-2\) | \(d-1\) | \(d\) |
|---|---:|---:|---:|---:|---:|
| \(C_k(B,B)\) | 1 | 1 | \(n/2\) | \(n\) | \(n/2\) |

The first return beyond the adjacent vertex occurs at \(d-2\) for every \(n\ge8\). To prove the table, the two lanes of \(2b\) are integral with total energy four, and each lane has dyadic valuation greater than \(n/4\). If \(b\) is integral, the solutions are the \(4n\) signed monomials in one of the two lanes. They normalize \(B\). Indeed \(S\) fixes \((1+S)/\lambda\) by conjugation, and \((1-\zeta^2)/\lambda\in R\) verifies the claim for \(\zeta\). The element \(\pi\in B\) with reduced norm \(\lambda\) moves the standard vertex to its adjacent conjugate.

If \(b\) is nonintegral and only one lane is nonzero, its nonzero entry would have norm-product one, be integral away from two and have valuation zero at the conjugation-fixed dyadic prime. This precludes a pole. A nonzero even lane of \(2b\) would exhaust energy four. The two mod-two lanes are therefore nonzero, and each is divisible by \(1+X\). Each contains two odd entries, which exhaust the energy, so all four entries are \(\pm1\). The multiplicity of \(1+X\) in \(X^s+X^t\) is \(2^{v_2(t-s)}\). Since it exceeds \(n/4\), the two sites in each lane differ by \(d\). Here \(\pi\)-divisibility through exponent \(n\) can be checked on the mod-two polynomial since \(R/2R=\mathbb F_2[X]/(1+X)^n\). Writing \(i=\zeta^d\), the list is exactly
\[
              2b=(1+i)(\zeta^u+\zeta^v S),
                  \qquad u,v\bmod 2n .
\]
Every displayed pair has reduced norm four. The valuation of \(1+i\) is \(d\). The minimum valuation of the two \(R\)-basis coefficients of \(2b\) in \(B\) is \(d+2\) when \(u,v\) have the same parity and \(d+1\) otherwise. The second coefficient is \(\lambda(1+i)\zeta^v\) and \(v_\pi(\zeta^u-\zeta^v)\) is at least two or exactly one, respectively. Subtract \(n\) for division by two and add \(\epsilon\) for multiplication by \(\pi^\epsilon\). The radius is \(d-2\) or \(d\) for \(\epsilon=0\), and always \(d-1\) for \(\epsilon=1\). The integral cases supply all \(4n\) norm-one stabilizers. Division by \(4n\) gives the table. In particular \((1+i)(1+S)/2\) realizes the first nonadjacent return.

## Exponentially many types at the depth used by short words

Suppose two vertices of the radius-\(k\) sphere around \(B_0\) have conjugate global orders. A rational conjugator \(a\) between them normalizes the fixed completions away from two. Its determinant valuation at two is even since both vertices have the same parity relative to \(B_0\). Normalize \(\operatorname{nrd}a=1\) as above. Its displacement of \(B_0\) is at most \(2k\) by the triangle inequality, and \(\lambda^k a\in B_0\). For \(B_0=B\), the denominator of \(a\) consequently divides \(2^{\lceil(k+1)/d\rceil}\). At \(k=d-1\), each vertex has at most \((4n+1)^4\) normalized conjugators to vertices on its sphere. There are at least
\[
                  \frac{3\cdot2^{d-2}}{(4n+1)^4}
\]
distinct global types. For \(k=O(n)\) the loss is still polynomial in \(n\) with exponent depending on \(k/n\).

The same argument applies around the actual right order \(A_m\) of the numerator graph \(I_m=\{(x,y)\in R^2:y=fx\bmod m\}\), \(m=6\) or \(22\), in the benchmark family. Since \(m\cdot1\in I_m\subset O_0\), \(m A_m\subset O_0\). For \(k\le d\) this makes \(2ma\) integral of energy \(4m^2\), giving at least \(3\cdot2^{k-1}/(4n+1)^{4m^2}\) types at \(k\ge1\). The numerator frame is used to bound multiplicities.

The normalized norm ideal is \(\operatorname{nrd}(I_m)=(m\lambda)\), since the metric is \(\operatorname{av}_F(\operatorname{nrd}/m)\). For a shortest axis \(x=m e_j\), its relative norm ideal \((\operatorname{nrd}x)/\operatorname{nrd}(I_m)=(m/\lambda)\) has dyadic valuation \(d-1\). The element is primitive at \(\lambda\) in \(I_m\). Indeed \(x/\lambda\) fails the binary graph condition since its single nonzero lane has valuation \(n-2<n\) and the binary multiplier is a unit. Hence the dyadic elementary divisors of the principal left subideal generated by \(x\), relative to \(I_m\), are \((0,d-1)\). There is also an odd-prime step. Listing every reached type at the dyadic depth visits exponentially many of them. An implicit individual-entry calculation remains possible, as the diagonal example illustrates. [Original models](INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) · [Global benchmark](research-audits/sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md)

## Off-diagonal entries with given coordinates

**A shared dyadic placement gives all entries within linear total distance.** Suppose both \(X,Y\) are given as literal orders in \(D\) with the same odd completions as \(B\). Let \(r_X,r_Y\) be their dyadic distances from \(B\), and set \(H=r_X+r_Y+k\). Then \(C_k(X,Y)\) is computable in \((4n+1)^{O(4^{H/n+1})}\operatorname{poly}(\text{input bits},H)\). In particular every pair of orders, at distances bounded by \(Cn\), admits a polynomial-time individual-entry test at any radius \(k\le Cn\), including pairs of distinct types. The number of such types is exponential.

Indeed a conjugator \(a\) mapping \(Y\) to the \(k\)-sphere of \(X\) displaces \(B\) by at most \(H\). It normalizes \(B\) at odd places by the shared placement, and its determinant parity is \(\epsilon=(r_X+r_Y+k)\bmod2\). Normalize its reduced norm as before. Every such \(a\) occurs in the standard list of conjugators with displacement at most \(H\), which is obtained by enumerating \(2^{\lceil(H+2)/n\rceil}\pi^{-\epsilon}a\) at its specified coefficient energy. For each candidate test \(\operatorname{dist}(X,aYa^{-1})=k\). For two given maximal orders with identical odd completions, the distance is \(\log_2[X:X\cap aYa^{-1}]\), by the local matrix units in a diagonal elementary-divisor chart. Exact intersections and indices and the shared-placement check use rational lattices. Divide the hit count by the norm-one stabilizer size of \(Y\), computed by the same test with source and target \(Y\) and radius zero before division. This method needs a common placement of the two endpoints. An arbitrary rational identification with \(D\) need not place their odd completions together.

One explicit nondiagonal entry also follows from the standard diagonal alone. Of the three neighbors of \(B\), precisely one has type \(B\), and the other two have the same type \(Y\). Indeed the unit \(\zeta\) acts nontrivially and unipotently on the local residue plane since \(1-\zeta\in B_2\setminus\lambda B_2\) has determinant \(\lambda\). It fixes one residue line and exchanges the other two, and it fixes the unique returning neighbor. For \(k\ge2\) the adjacency recurrence now gives
\[
 C_k(Y,B)=\tfrac12\big(C_{k+1}(B,B)+2C_{k-1}(B,B)-C_k(B,B)\big).
\]
At \(k=1\) replace \(2C_0\) by \(3C_0\). For \(n=32\), for instance, \(C_{13}(Y,B)=8\) and \(C_{14}(Y,B)=8\) from the exact counts.

Let \(I\) be a charted fractional left \(B\)-ideal with a specified totally positive generator \(c\) of its reduced norm ideal. Normalized even unimodular inputs have \(c=\lambda/\gamma\) in a seed chart with metric \(\operatorname{av}_F(\gamma\operatorname{nrd})\). The adjacent conjugate left order can be handled by an initial known conjugation. Find a positive rational integer \(M\) clearing both coordinates of \(I\), so \(MI\subset O_0\). For fixed \(k\), put \(j=\lfloor k/2\rfloor,\ \epsilon=k-2j,\ s=2^{\lceil j/d\rceil}\). To count principal subideals \(Bx\subset I\) of relative norm \((\lambda)^k\) with local elementary divisors \((0,k)\), normalize
\[
          \operatorname{nrd}(x)=c\lambda^k,\qquad
          z=Ms\lambda^{-j}x\in O_0,\qquad
          q_0(z)=(Ms)^2\operatorname{av}_F(c\lambda^\epsilon)=E_k .
\]
Every totally positive unit is a square, so restricting to this normalization retains a generator of every qualifying subideal. The integrality follows from \((s)\subseteq(\lambda^j)\). If \(E_k\) is nonintegral the count is zero. Otherwise enumerate the ordinary integral vectors at energy \(E_k\), testing the full reduced norm identity, \(x\in I\), and \(x\notin\lambda I\) when \(k>0\). This last test is local since \(\lambda\) is a unit at all odd places. Equality of the relative norm at odd places and local inclusion force equality there. Divide by the \(4n\) norm-one units of \(B\). This is an **off-diagonal ideal-class entry**, in the direction counting principal subideals inside \(I\). In the component of principal norm ideals, the order type also identifies the ideal class via a central ideal whose square is principal and the odd class number. [Type fibers and normalization](PROJECTIVE_RIGHT_ORDER_DESCENT.md#even-unimodular-inputs-give-maximal-ideals)

The cost is \((4n+1)^{O(E_k)}\operatorname{poly}(\text{input bits},k)\). For example \(I_m\) in its native chart has \(M=1,c=m\lambda\), giving bounded \(E_k\) at \(k=O(n)\) for fixed \(m\). A prescribed totally positive generator of an additional odd relative-norm factor can be included in the field norm identity and energy, testing the corresponding local elementary divisors as required. For the shortest-axis test one can use the full value \(m^2\) which generates the required norm ideal. For this test one retains every normalized generator to count actual words, with physical squared length \(m\). Direct coordinate enumeration is also efficient in this native chart.

A hidden Gram and marking may supply a rational quaternion chart using an arbitrary seed. This need not bound \(E_k\). Even for the principal target \(I=B w^{-1}\), \(w=a+\zeta,\ a\ge2\) integral, clearing \(w^{-1}\in I\) alone requires \(a^n+1\mid M\) because \(R/(w)\cong\mathbb Z/(a^n+1)\). Taking \(c=1/(w\bar w)\) gives \(M^2\operatorname{av}_F(c)\ge(a^n+1)^2/(a+1)^2\). A different seed restores the standard bound on this example. Obtaining a uniformly inexpensive chart or off-diagonal test on arbitrary hidden cutoff-six inputs remains open. The published definite quaternion principalization bounds with a fixed base field do not give that growing-degree estimate. [Kirschmer–Voight, Proposition 6.9](https://arxiv.org/pdf/0808.3833#page=24)

## Exact SVP when the seed exposes a dyadic placement

There is a shortest-vector algorithm on the shared-placement class, without an oracle for individual Hecke coefficients. Start with a normalized free even unimodular marked lattice of ring rank two. Acquire a conjugate-linear quaternion marking \(S^2=-1\), or use one supplied with the Gram. A nonzero seed gives the rational quaternion chart \(I\subset D\), with scalar metric \(\operatorname{av}_F(\gamma\operatorname{nrd})\). Its left order is one of the two known adjacent maximal orders; use the known conjugation to take it to \(B\). Compute its right order \(Y\). Test whether \(Y\) and \(B\) have equal odd completions, by checking that both intersection indices are powers of two, and compute \(r=\log_2[B:B\cap Y]\) on success. All these tests are polynomial after acquisition of \(S\). They apply independently to any supplied or deterministically tried seed. [Quaternion chart and marked acquisition](PROJECTIVE_RIGHT_ORDER_DESCENT.md)

At every odd prime the left ideal \(I_v=B_v g_v\) has right order \(B_v\), so its elementary divisors are equal. At two their difference is \(r\). Consequently the known positive element \(c=\lambda/\gamma\) generating the norm ideal has \((c)=(\lambda)^\epsilon J^2,\ \epsilon=r\bmod2\). Odd class number and positive-unit squares imply that the element \(c/\lambda^\epsilon\) is a square in \(F^\times\). Compute an exact field square root \(a\) by factoring a quadratic over \(F\). Then \(I'=I/a\) agrees with \(B\) at odd primes and has norm ideal \((\lambda^\epsilon)\). Its two elementary-divisor exponents at two are \(-\lfloor r/2\rfloor,\lceil r/2\rceil\), giving
\[
     \lambda^{\lceil r/2\rceil}B\ \subseteq\ I'\
                   \subseteq\ \lambda^{-\lfloor r/2\rfloor}B.
\]
The squared length on \(I'\) is exactly \(q_0(\pi^{1-\epsilon}x)\). Set
\[
 s=2^{\lceil(\lfloor r/2\rfloor+1)/d\rceil},\qquad
 t=2^{\lceil\lceil r/2\rceil/d\rceil}.
\]
Then \(s I'\subset O_0\) and the nonzero rational integer \(t\) belongs to \(I'\). The latter has squared length \(t^2\operatorname{av}_F(\lambda^{1-\epsilon})\le2t^2\). Enumerate all nonzero coefficient pairs of \(O_0\) through energy \(2s^2t^2\), divide on the left by \(s\pi^{1-\epsilon}\), and retain the words in \(I'\) with the smallest positive cost. Map them back by the chart to obtain the **complete first shell**, in deterministic \((4n+1)^{O(s^2t^2)}\operatorname{poly}(\text{input bits})\) time once \(S\) is known. For \(r=O(n)\) this enumeration is polynomial. For \(r=O(n\log\log n)\) it is quasipolynomial. From a Gram and scalar marking the initial bounded-error quantum marked-isometry step is quasipolynomial under the stated free even unimodular promise.

Every literal vertex in the dyadic sphere gives a model of this form. Glue its locally principal left ideal with elementary divisors \((-\lfloor r/2\rfloor,\lceil r/2\rceil)\) to the standard left order at odd primes. Use the metric \(\lambda^{1-\epsilon}\operatorname{nrd}\) under normalized trace. This has the required normalization for a free even unimodular model. The rational-central line in the ideal supplies a compatible choice of seed. The preceding count gives exponentially many distinct right-order types already at \(r=d-1\). The computational guarantee requires a seed that passes the placement test. Existence of such a presentation by itself does not find it in a differently marked basis.

**A blind range.** Suppose merely that a compatible placement exists with \(r\le d+\ell\), without the seed or the local vertex. At \(r\le d-1\) the word \((1+i)/\pi^{1-\epsilon}\), and its left \(S\)-multiple, belong to the lower ideal \(\lambda^{\lceil r/2\rceil}B\) and have physical squared length two. Indeed their scalar coefficients have valuation \(d-1+\epsilon\ge 2\lceil r/2\rceil\). These two \(K\)-independent words give spanning marked root orbits. For larger \(r\), take the ancestor at the largest \(r_0\le d-1\) of the same parity. Glue it to the same odd completions and normalize its ideal with the same reduced norm \(\lambda^\epsilon\), so its metric is identical. Along this dyadic geodesic the two exponents in the common elementary-divisor coordinates of the row lattice change by \(\pm(r-r_0)/2\). Each side of the intersection therefore has local row index \(2^{(r-r_0)/2}\). There are two matrix rows, so each global index is \(2^{r-r_0}\). The ancestor is an integral marked neighbor with spanning roots. Applying the existing reflective-neighbor algorithm, or just its one-fractional-root consequence, obtains the whole first shell from the marked Gram alone in expected quantum \(2^{O(\max(0,\ell))}n^{O(\log n)}\operatorname{poly}(\text{input bits})\) time. The additive constant for choosing the same parity is absorbed. This uses an established acquisition algorithm with the geometric index bound above. [Fractional-root acquisition](FRACTIONAL_ROOT_CUTOFF_SIX.md) · [Spanning-neighbor theorem](REFLECTIVE_NEIGHBOR_SVP.md)

A longer range admits a blind **value** test. For \(r\le n-1\) the vector \(2/\pi^{1-\epsilon}\) lies in the lower ideal by the same valuation check and has squared length four. Since the lattice is even, its numerical minimum is two or four, and the marked norm-two listing test distinguishes the alternatives in bounded-error quantum quasipolynomial time. Finding a minimizing word on the rootless part of the longer range needs a further argument if the placement is hidden.

## Radius \(n\) realizes all Type II negacyclic graphs

At the even radius \(r=n\) the physical lattice is \(L=\pi I'\) with the ordinary two-lane coefficient metric. **Exactly one of the three initial branches gives the coordinate four-frame. Its \(2^{n-1}\) literal endpoints are in bijection with all Type II negacyclic graph slopes \(f\bmod4\) satisfying \(f\equiv\zeta\bmod\pi^2\).** Multiplication of the second lane by \(\zeta\) interchanges the two possible unit residues modulo \(\pi^2\). Thus every Type II graph occurs up to one signed cyclic rotation. This statement refers to the specified frame; an order on another branch might have different short vectors.

Write \(P=2I'\). This is an integral left \(B\)-ideal, standard away from two, with elementary divisors \((0,n)\) at two. Its image modulo \(\lambda B\) is one of the three nonzero proper left ideals of \(M_2(\mathbb F_2)\), each of dimension two. The frame condition \(2L=\pi P\subset O_0\) implies \(2O_0\subset L\) by self-duality, and vice versa. Write \(\eta=(1+S)/\lambda\). The set \(\{z\in B:\pi z\in O_0\}=R+R\pi\eta\) contains \(\lambda B\) and has index two in \(B\). Its image in the residue matrix algebra is a hyperplane which contains the left ideal \(B\pi/\lambda B\): indeed
\[
        \pi B\pi
         =\{(\pi^2a+(\pi/\bar\pi)b,\ b):a,b\in R\},
             \qquad \pi/\bar\pi=-\zeta .
\]
Since two different nonzero proper left ideals span all four dimensions, only this initial branch qualifies.

On that branch \(P+\lambda B=B\pi\). Both coordinates of \(\pi\lambda B\) vanish modulo \(\pi\), while \(\pi B\pi\) contains \((-\zeta,1)\). Hence \(N=\pi P\) contains an element with both coordinates units at \(\pi\). Both projections of \(N\) are \(R\) since they are also surjective away from two. The inclusions \(4O_0\subset N\subset O_0\) and unimodularity of \(L=N/2\) give \(|N/4O_0|=4^n\). Each of the two projections onto \(R/4R\), itself of size \(4^n\), is consequently bijective. The resulting code is the graph \(v=f u\bmod4\) of a unit slope. Self-duality gives \(f\bar f=-1\bmod4\) by pairing a graph generator with its scalar rotations, and evenness gives \(q_0(f)=7\bmod8\). From \(N\subseteq\pi B\pi\) and \(\pi/\bar\pi=-\zeta\) one gets \(f\equiv \zeta\bmod\pi^2\), since \(\zeta^{-1}\equiv\zeta\bmod\pi^2\) and signs agree there. The binary projection has dimension exactly \(n\) and is bijective on either marked lane.

Conversely take any such Type II graph, rotating its output lane once if necessary to arrange \(f\equiv\zeta\bmod\pi^2\). For an integral representative put \(c=(1+f\bar f)/4\in O_F\). Its normalized trace \((1+q_0(f))/4\) is even, hence \(c\in\lambda O_F\). Indeed a real integral cyclotomic element has zero coefficient at \(\zeta^{n/2}\) and its other nonconstant coefficients occur in opposite pairs. Its reduction modulo \(\pi\) therefore equals its constant coefficient modulo two, and \((\pi)\cap O_F=(\lambda)\). Let \(N\) be the full numerator graph. The \(R\)-module \(P=\pi^{-1}N\) lies in \(B\) because \(u-v\in\pi R\) for each \((u,v)\in N\). To show that \(P\) is a left \(B\)-ideal it remains to show that \(N\) is stable under \(\pi\eta\pi^{-1}=(1-\zeta S)/\lambda\). Its outputs on \(v=fu+4k\) are
\[
        u'=(u+\zeta\bar v)/\lambda,\qquad
        v'=(v-\zeta\bar u)/\lambda .
\]
They are integral since conjugation acts trivially modulo \((\lambda)=(\pi^2)\) in \(R\) and \(f\equiv\zeta\bmod\lambda\). Their graph check is
\[
            v'-fu'=4\,(k-f\zeta\bar k-\zeta c\bar u)/\lambda
                       \in 4R .
\]
The left ideal \(P\) agrees with \(B\) at all odd primes. Its index in \(B\) is \(4^n\), since \(N\) has that index in \(O_0\), multiplication by \(\pi\) on two lanes has determinant four, and \([B:O_0]=4\). Since \(N\) projects onto \(R\), it cannot lie in \(\pi\lambda B\subset\pi O_0\). Thus \(P\) is primitive at two and its two elementary divisors there are exactly \((0,n)\). This inverts the construction.

In particular the number of literal Type II slopes before fixing the residue modulo \(\pi^2\) is exactly \(2^n\). The uniform \(2^{n/2}\)-lift count for each attainable binary residue therefore gives exactly \(2^{n/2}\) attainable binary slopes. Independently, the finite binary-lift enumeration measured 16 attainable slopes with 16 lifts in degree eight and 256 with 256 lifts in degree sixteen, giving 128 and 32,768 literal endpoints in the respective frame sectors. [Lift count and replay](TYPICAL_QUATERNARY_INTERTWINERS.md#uniformity-over-binary-residues)

The hidden sign and small-index algorithms consequently cover genuine proper subfamilies here. Examples include binary support lying, after rotation, in a cyclic subgroup of polylogarithmic size, and the connected examples where the smaller half-multiplier has polylogarithmic rank. The general sector allows arbitrary Type II slopes including the ones excluded by those hypotheses. On a uniformly chosen endpoint, the prior rational semilinear overlap theorem applies with the same asymptotic exceptional bound, since this sector is exactly one half of the full uniform pool and the optional rotation preserves the marked lattice. With probability \(1-2^{-\Omega(n)}\), every nontrivial quadratic semilinear involution has overlap index greater than \(2^{n/64}\); the only exact semilinear symmetries in its listed components are signed scalar roots and their products with the quaternionic swap of square \(-1\). This rules out the short sign-splitting chain's first nontrivial step and the displayed low-index half-fold certificates on typical endpoints. It does not rule out another hidden shortest-vector algorithm. [Hidden sign algorithm](HIDDEN_QUATERNARY_DECODING.md) · [Low-index graphs](HIDDEN_QUATERNARY_LOW_INDEX.md) · [Typical overlap theorem](TYPICAL_QUATERNARY_INTERTWINERS.md)

## Finite check

The replay exhausts the norm-four integral numerator pairs for \(2b\), which suffice through \(k=n-2\) in both parities. It groups lanes by their full negacyclic autocorrelation, evaluates dyadic valuations, and divides by the measured norm-one stabilizer. At degree eight it independently exhausts the ambient coefficient-energy-four vectors using a separate negacyclic convolution and repeated exact division by \(1-X\). Both methods give identical counts. [Executable replay](../code/experiments/dyadic_brandt_paths.py)

| \(n\) | Norm-four numerator pairs | Stabilizer | First nonadjacent return \(k\) | \(C_k(B,B)\) there | \(C_{n-2}(B,B)\) |
|---:|---:|---:|---:|---:|---:|
| 8 | 2,848 | 32 | 2 | 4 | 56 |
| 16 | 19,520 | 64 | 6 | 8 | 192 |
| 32 | 143,488 | 128 | 14 | 16 | 704 |

Run the Python replay from the repository root to see every nonzero diagonal entry in the checked ranges. These are computations on the standard order.
