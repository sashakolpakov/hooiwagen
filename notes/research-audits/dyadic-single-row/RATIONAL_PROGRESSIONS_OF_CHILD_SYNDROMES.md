# Searching rational progressions of child syndromes on a tall split prime

One lattice reduction can search an entire specified region of child syndromes on a fixed affine prime. A syndrome may have an unknown, binary-large denominator. The algorithm constructs a rational affine space containing every captured word through the cutoff, intersects it with the original pole and minimizes there. Its answer is a feasible pole word as cheap as any captured word through the cutoff. In particular, a bank containing one minimizing syndrome suffices. The cost includes the sets that miss.

## A common denominator for several child readings

Let \(R=\mathbf Z[X]/(X^n+1)\) for dyadic \(n\), with \(r\) tracks. The prime \(p\) has a residue \(a\) of order \(2n\). The parent equation is \(\sum_i c_i z_i(a)=b\) in \(\mathbf F_p\), with \(c_r=1\) and \(b=(1-a)^{-1}\). Choose \(m\mid n,\ m\ge2\). Split each track into its \(m\) coefficient sections over \(E=\mathbf Q(X^m)\). Their evaluations at \(a^m\) give a tuple \(S(z)\in\mathbf F_p^{mr}\). The parent fixes one linear combination. One can specify just the other \(mr-1\) values and fill the pivot affinely using the parent. In unary at \(m=2\), for example, the value of the odd section suffices. [Fixed affine pole](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

Supply a base tuple \(s_0\), arbitrary steps \(g_i\), integer halfwidths \(T_i\ge1\) for \(1\le i\le k\), a denominator bound \(1\le T_0<p\), and a positive rational physical radius \(H\). A pole word is captured if \(\|z\|\le H\) and integers exist with
\[
  0<|h|\le T_0,\qquad |t_i|\le T_i,\qquad
  h(S(z)-s_0)=\sum_i t_i g_i\bmod p.                              \tag{1}
\]
At \(T_0=1\) this includes ordinary generalized arithmetic progressions. The algorithm needs no short integral lifts of their steps.

Put \(N=nr,\ D=N+k+1,\ V=T_0\prod_i T_i,\ C=2^D\sqrt{k+2}\) and \(\Lambda=p^{m/n}/(T_0 H\sqrt N)\). If \(\Lambda>1\), the final ordinary affine CVP has dimension at most
\[
       k+\left\lfloor\frac{\log V+D\log C}{\log\Lambda}\right\rfloor.       \tag{2}
\]
The actual dimension \(j\) is obtained by rational linear algebra before the CVP. At any chosen budget the algorithm may stop if \(j\) exceeds it. Its deterministic cost through the exact CVP is \(2^{O(j)}\operatorname{poly}(\text{written bits})\). An empty final lattice or a minimum above \(H\) certifies that (1) contains no word through \(H\). A returned word can lie outside (1).

## Constructing the affine space

Compute by integer normal forms the lattice of \((y,t,h)\in\mathbf Z^{N+k+1}\) satisfying
\[
       S(y)=h s_0+\sum_i t_i g_i,\qquad \sum_i c_i y_i(a)=hb\bmod p.
\]
Use the Euclidean metric on \((y/(T_0H),\,(t_i/T_i)_i,\,h/T_0)\). Every captured word has a lift \(y=hz\) of scaled length at most \(\sqrt{k+2}\). Compute a size-reduced \(3/4\)-LLL basis. Keep its prefix ending at the last Gram–Schmidt length at most \(\sqrt{k+2}\), taking the empty prefix if there is none. A lattice vector whose last nonzero basis coefficient is later already exceeds the cutoff in that Gram–Schmidt direction. Every earlier Gram–Schmidt length is at most \(2^{D/2}\sqrt{k+2}\) by the adjacent LLL inequalities. The covolume of the retained prefix of rank \(l\) in its own span is therefore at most \(C^l\). The comparisons use squared rational lengths. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

Project this prefix lattice to its scaled \((t,h)\) coordinates. A nonzero maximal minor witnessing the rank has an integer numerator and denominator dividing \(V\). The projected covolume is at least \(1/V\), including in deficient rank. Its kernel has rank \(s\ge l-k-1\). Before scaling, a nonzero kernel vector has a nonzero section in the degree-one prime of \(O_E\) defined by evaluation at \(a^m\). Its field norm is divisible by \(p\). The geometric mean of its absolute embeddings is at most its coefficient length, which is thus at least \(p^{m/n}\). Minkowski's cube bound in the kernel's own span gives kernel covolume at least \(\Lambda^s\), with the rank-zero value one. The covolume product uses orthogonal projection away from the kernel. Further projection to the scaled parameters can only reduce its volume. Hence \(\Lambda^s/V\le C^l\).

Undo the scalings. Project the rational span of the prefix to \((y,h)\). For a captured word it contains \((hz,h)\), so it contains \((z,1)\). Slice at tag one and intersect with the original integral pole by integer normal forms. Reimposing the pole here is essential. Every point in the resulting affine lattice is feasible for the parent. Its rank, when nonempty, is at most \(l-1\), proving (2). Minimize the ordinary physical norm on it by exact CVP, pricing a singleton directly. HNF, LLL and rational projection have polynomial written cost, including empty slices. [Deterministic exact CVP of Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

## Prime height and acquisition cost

On a strictly winning call take \(H=\lceil\sqrt{N}\,p^{1/N}\rceil\), computable by integer powering. The homogeneous parent has determinant \(p\), so its shortest length is at most \(\sqrt N\,p^{1/N}\) by Minkowski. The affine minimum is strictly smaller. In particular \(H\le2\sqrt N\,p^{1/n}\).

Suppose \(\log T_0\le(m-1-\epsilon)\log p/n\) for fixed \(\epsilon>0\), and \(\log V\le A(k+1)\log p/n\). Choose the prime so tall that \(\log(2N)\le\epsilon\log p/(2n)\) and \(D\log C\le\log p/n\). Then (2) is \(O((1+A)(k+1)/\epsilon)\). These lower cutoffs on \(\log p\) have polynomial cost in \(n,r,k,1/\epsilon\) in the prime compiler. At fixed \(r,A,\epsilon\), a written bank of \(2^{O(\log^2 n)}\) sets with \(k=O(\log^2 n)\) costs \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\), including unsuccessful searches, provided the bank is constructed within that bound. The measured rank can justify a cheaper call even when the sufficient bounds fail. [Same-rank reduction](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Prime-height control](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

One input-generated bank in unary takes \(m=2,\ T_0=1,\ s_0=0\) in the odd reading and uses powers of \(a^2\) at chosen coefficient positions as its steps. Set each halfwidth to \(\lceil H\rceil\). Enumerating all supports of size at most \(k\) costs \(n^{O(k)}\), and captures every word through the cutoff whose odd section has at most \(k\) nonzero coefficients. For \(k=O(\log n)\) this gives strict quasipolynomial cost on that class after prime generation. The argument also applies to sparse expansions in a supplied dictionary with stated coefficient bounds. General coverage of a minimizing syndrome by an input-generated bank remains open.

A sharper test follows from \(l\le s+k+1\): for \(\Lambda>C\) the final rank is also at most \(k+\lfloor(\log V+(k+1)\log C)/\log(\Lambda/C)\rfloor\). Thus \(\log(2NC)\le\epsilon\log p/(2n)\) suffices under the preceding width bounds. This gives a lower cutoff \(O_\epsilon(n^2)\) on \(\log p\) from this search at fixed rank and \(k=O(\log^2 n)\).

## Denominators in a small subfield

Take a written subfield \(F\subseteq E\) of degree \(d\) with a rational basis of algebraic integers \(e_j\). Allow \(\delta=\sum_j u_j e_j\), \(|u_j|\le U_j,\ U_j\ge1\), with nonzero evaluation at the prime. Let \(J\ge1\) bound \(\sum_j U_j\max_\sigma|\sigma e_j|\). Replace \(h\) in (1) by the residue of \(\delta\) and lift \(y=\delta z\). Since \(\delta\in E\), each coefficient section is multiplied by the same \(\delta\). The congruences in \(y,t,u\) are still linear. By Parseval \(\|y\|\le JH\). Scale \(y\) by \(1/(JH)\), each \(u_j\) by \(1/U_j\), and put \(V=(\prod U_j)(\prod T_i)\), \(\Lambda=p^{m/n}/(JH\sqrt N)\). The prefix radius is \(\sqrt{1+k+d}\), so \(l\le s+k+d\) and \(\Lambda^s\le VC^l\) with \(C=2^{N+k+d}\sqrt{1+k+d}\).

Project to \((y,\delta)\) and take the \(F\)-linear span by multiplying each rational spanning vector by each \(e_j\). It contains \((z,1)\) for every captured word. A nonzero tag projection now has rational dimension \(d\). The tag-one slice therefore has dimension at most \(d(l-1)\). Intersect it with the original integral pole and run the same CVP. For fixed \(A,\epsilon>0\), \(d,k=O(\log n)\), \(\log V\le A(k+d)\log p/n\) and \(\log J\le(m-1-\epsilon)\log p/n\), sufficiently tall primes give \(l=O(k+d)\). The cost is \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) without enumerating denominator elements.

## Checking the rational slice

At \(n=4,\ p=4194329,\ a=1133246,\ b=2940629\), direct CVP and a separate enumeration of both two-coordinate sections give the unique shortest pole word \(z=(-34,-11,-16,-4)\) of grade \(1549\), strictly below the homogeneous minimum. Its odd reading is \(s=1679359\). For a regression take \(s_0=0,\ g=2s\bmod p=3358718,\ T_1=1,\ T_0=2,\ H=91\). The step was selected using this optimum.

In coordinates \((y_0,y_1,y_2,y_3,t,h)\), use pivot rows \(p e_0,p e_1\). The other four rows have free coordinates \(y_2,y_3,t,h\) equal to the successive unit vectors and pivot coordinates \((-a^2,0),(0,-a^2),(-ag,g),(b,0)\) reduced modulo \(p\). With integral column scales \((1,1,1,1,2H,H)\), exact-Gram LLL at parameters \((0.75,0.501)\) retains just \((68,22,32,8,-1,-2)\) in unscaled coordinates. The tag gcd is two. Its rational tag-one slice is exactly the optimizer. The integral tag-one slice of this prefix is empty.
