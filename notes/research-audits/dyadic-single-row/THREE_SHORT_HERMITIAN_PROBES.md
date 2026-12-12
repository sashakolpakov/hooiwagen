# Three short Hermitian relations give a physical graph word

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge2\), \(K=\mathbb Q R\), \(F=K^+\), \(i=X^{n/2}\), and \(Q=2^k\ge2\). The graph \(L=\{(x,y)\in R^2:y=Hx\bmod QR\}\) has the ordinary squared coefficient norm \(q_0(x)+q_0(y)\). The input is \(Q,H\). A probe is an integral Hermitian matrix
\[
       A_i=\begin{pmatrix}T_i&\bar W_i\\ W_i&G_i\end{pmatrix},\qquad
       G_i-H\bar W_i-\bar H W_i+H\bar H T_i=0\pmod {Q'R},       \tag{1}
\]
where \(Q'\mid Q\) is common to the three probes. Define \(h_i=\|T_i\|_1+\|G_i\|_1+2\|W_i\|_1\), using the integer coefficient one-norm in the power basis. If three probes are independent over \(F\), then with \(t=Q/Q'\) the graph has an **explicit nonzero word of squared grade at most**
\[
                         t^2(h_1h_2h_3)^2.                         \tag{2}
\]
This applies to the covariance-lattice congruences when the integral matrix recorded there is \(Q A_i\), giving \(Q'=Q\). A general short matrix in that lattice need not be a rational scalar times a small integral numerator. [Integral Hermitian congruences](RECONSTRUCTING_A_COMPLEMENTARY_LINE_FROM_HERMITIAN_MATRICES.md#an-integral-lattice-of-matrices)

## Recover the word before searching for a minimum

Form the three-by-four matrix \(D\) with rows \((G_i,-\bar W_i,-W_i,T_i)\). Its rank over \(K\) is three. Indeed a \(K=F(i)\) dependence of the original Hermitian matrices gives two \(F\)-dependences by taking the adjoint and the sum and difference. The entry permutation and signs defining \(D\) preserve independence. With columns numbered from zero put \(p_j=(-1)^j\det D_{\widehat j}\). Equation (1) says \(D(1,H,\bar H,H\bar H)^{\mathsf T}=0\bmod Q'R\). Multiplying the last-three-column system by its adjugate gives
\[
              (p_1,p_2,p_3)=p_0(H,\bar H,H\bar H)\pmod {Q'R}.
\]
This identity holds even if the minor \(p_0\) vanishes or is a zero divisor modulo \(Q'\). If \((p_0,p_1)\ne(0,0)\), return \((tp_0,tp_1)\in L\). Otherwise a remaining minor is nonzero by rank and divisible by \(Q'\) as a polynomial in the coefficient ring. Then \(Q'\le\|p_j\|_1\), so the graph word \((0,Q)\) also meets (2).

Negacyclic multiplication is submultiplicative for the coefficient one-norm. In the four determinant expansions, each product picks three distinct columns, one from each row. Such a product occurs in just one expansion, since the omitted column is determined by the three choices. Therefore \(\sum_j\|p_j\|_1\le h_1h_2h_3\). The squared coefficient norm of any integer vector is at most its squared one-norm. This proves (2), including when \(Q'\) divides all four minors.

For an input-only test with numerical budget \(h\), enumerate the integer entries of Hermitian \(A\) with total coefficient one-norm at most \(h\), impose (1) and retain independent passing rows until rank three. Signed-symbol enumeration costs \((8n+1)^{O(h)}\operatorname{poly}(\beta)\) including duplicates and failed tests, where \(\beta\) is the written input length. Test a supplied triple directly in polynomial bit time. With incumbent grade \(U\) from the constructed word, every minimum has coefficient one-norm at most \(U\). Enumerating that ball, checking nonzeroness and the original congruence, and keeping the cheapest gives deterministic exact SVP in \((4n+1)^{O(U)}\operatorname{poly}(\beta)\) additional time. In particular a recognized full-precision triple with \(h^6=O(\log n)\) yields quasipolynomial time, and fixed \(h\) gives polynomial time. If a trial fails it only excludes triples within its given budget.

## Clearing rational scales

More generally suppose an admissible covariance-lattice matrix equals \(M_i=(Q a_i/b_i) A_i\), with \(a_i,b_i\) coprime positive integers and \(A_i\) integral. Its second shear congruence modulo \(Q^2R\) implies that the left side of (1) is divisible by the ordinary integer \(Q b_i/\gcd(Q b_i,a_i)\). Take \(Q'\) to be the gcd of \(Q\) and the three guaranteed divisors, or use the actual common divisor found from the three polynomials in (1). In particular a denominator in \(M_i/Q=A_i/b_i\) costs no modulus; (2) uses the sizes of the **cleared numerators**. Equivalently one may bypass \(M_i\) entirely and test (1) at each of the \(1+\log_2 Q\) dyadic divisors, charging all trials. When only embeddingwise entry bounds \(|\sigma(A_{i,jk})|\le H_i\) are known, the same minors give the alternate grade bound \(72t^2(H_1H_2H_3)^2\) by the determinant expansion and normalized Parseval. In the axis case a nonzero minor divisible by \(Q'\) has squared coefficient norm at least \((Q')^2\).

## Two probes leave a projective pencil

Two independent Hermitian linear equations leave a projective line of candidate four-entry directions. Rank one adds a homogeneous quadratic equation on that line. It can require a field extension. For example take any dyadic \(Q\) and a rational integer \(s\) with \(s^2=17\bmod Q\), and set \(H=s\). Such roots exist at all precisions: start with an odd root modulo eight, and at precision \(2^j\), \(j\ge3\), adding \(2^{j-1}\) to the root toggles the next bit of its square. Take \((T,G,W)=(0,0,i)\) and \((1,-17,0)\). The first relation holds since \(s=\bar s\), and the second since \(s^2=17\bmod Q\). Both probes have uniformly bounded coefficient norm. On the pencil the determinant is \(17t^2-u^2\) in projective coordinates; its two zeros require \(\sqrt{17}\notin K\), since the quadratic field it generates ramifies at 17 while the dyadic cyclotomic field does not. For every nonzero integer coefficient pair \((u,v)\) of a graph word, \(v^2-17u^2\) is a nonzero multiple of \(Q\), since 17 is not a rational square. Hence \(u^2+v^2\ge Q/17\). The two fixed tests therefore permit unbounded physical minimum. This particular graph decomposes into identical planar lattices and has an elementary exact solver of its own.

## Two small-subfield probes with separable quadratic eliminant

Suppose two probes satisfy (1) at full precision and all their entries belong to the standard dyadic subfield \(E=\mathbb Q(X^{n/e})\) of degree \(e\mid n\). Write each relation as \((T_iH-W_i)\bar H+G_i-\bar W_iH=0\bmod Q\). Elimination gives \(f(H)=0\bmod QR\) for the input-computable polynomial
\[
 f(Z)=(T_1Z-W_1)(G_2-\bar W_2 Z)-(T_2Z-W_2)(G_1-\bar W_1 Z)
      =aZ^2+bZ+c\in O_E[Z].
\]
Assume \(a\ne0\) and \(\Delta=b^2-4ac\ne0\). The coefficient one-norms of \(a,b,c\) are each at most \(2h_1h_2\) by expansion. Write \(D=20(h_1h_2)^2\), so every archimedean conjugate of \(\Delta\) has absolute value at most \(D\). Let \(v=v_2(\Delta)\) for the unique place over two, normalized by \(v_2(2)=1\). Total ramification gives \(ev=v_2(N_{E/\mathbb Q}\Delta)\), hence \(0\le v\le\log_2 D\). The norm and valuation are computable exactly. For \(k\le v\), the physical axis already gives grade \(Q^2\le D^2\), so signed-symbol enumeration solves the original problem.

For \(k>v\), work in the completion \(K_2\). At any integral lift of \(H\), the identity \(f'(H)^2=\Delta+4a f(H)\) gives \(v_2(f'(H))=v/2\). Strong Hensel lifting gives an integral root \(\eta\in K_2\) with \(v_2(H-\eta)\ge k-v/2\). Indeed the first Newton displacement has valuation at least \(k-v/2>v/2\), and later displacements have strictly larger valuation. A lift that is already a root can use \(\eta=H\). Thus only \(t=\lceil v/2\rceil\) upper bits need be discarded. [Strong Hensel lemma](https://www.math.rwth-aachen.de/~Gabriele.Nebe/Vorl/AZTI.pdf#page=37)

The field \(E_2(\eta)\subset K_2\) has degree at most two over \(E_2\). For \(e\ge2\) the local Galois group of \(K_2/E_2\) is the subgroup of residues congruent to one modulo \(2e\) in \((\mathbb Z/2n)^\times\). It is cyclic, since \(4\mid 2e\), and the whole dyadic cyclotomic extension is totally ramified. Its unique quadratic subextension, when present, is the completion of the standard degree-\(2e\) field. For \(e=1\), the subgroup of squares of \((\mathbb Z/2n)^\times\) fixes every quadratic subfield and, for \(n\ge4\), consists of the residues congruent to one modulo eight. Thus \(\eta\) belongs to the standard completed field of degree \(d=\min(n,2e)\) for \(e\ge2\), or \(d=\min(n,4)\) for \(e=1\). As \(\eta\) is integral, the relative integral power basis \(1,X,\ldots,X^{n/d-1}\) over that subfield's local integers shows that all tap offsets outside multiples of \(n/d\) are divisible by \(M=Q/2^t\). The exact root and its coefficients need never be computed: the taps of the written \(H\bmod M\) certify this directly.

At modulus \(M\) the graph is an orthogonal direct sum of blocks with at most \(d\) coefficient sites. Compute the least block minimum \(b_0\) by ordinary exact SVP in dimension at most \(2d\). A corresponding block word scaled by \(2^t\) is fine-feasible at cost \(4^t b_0\). Every strict improvement occupies at most \(4^t-1\) blocks; each active block costs at least \(b_0\). Enumerate those supports, impose all fine equations by HNF including outputs off the support, and solve ordinary exact SVP in dimension at most \(2d4^t\). The scaled incumbent handles equality. With \(4^t\le4D\) this costs \((n+1)^{O(D)}2^{O(dD)}\operatorname{poly}(\beta)\) in the large-precision case; the small-precision cost above is \((4n+1)^{O(D^2)}\operatorname{poly}(\beta)\). At fixed probe heights this is polynomial for fixed \(e\) and quasipolynomial for \(e=O(\log^2 n)\). For a budget \(h\) enumerate the subfield probes up to \(h_i\le h\) and test every pair, at \((8n+1)^{O(h)}\operatorname{poly}(\beta)\) acquisition cost including failures. Alternatively, scan all \(k+1\) moduli for the block sizes in the written graph and choose the cheapest support bound directly. The proof guarantees a small price under the stated separability condition without any restriction on the actual minimum. [Block-support solver and cost](DYADIC_PHASE_SYNDROME_SELECTION.md#an-arbitrary-correction-in-the-top-bits)

## Complete solver for any two independent small-subfield probes

The remaining degrees of the eliminant give a deterministic exact solver under the same two-probe acquisition condition, with no separability or minimum assumption. Put \(P=h_1h_2\). From the expansion of \(f=aZ^2+bZ+c\), the end coefficients are the minors \(-T_1\bar W_2+T_2\bar W_1\) and \(-W_1G_2+W_2G_1\). The middle coefficient is
\[
             b=(T_1G_2-T_2G_1)+(W_1\bar W_2-W_2\bar W_1).
\]
The terms in parentheses are fixed and negated, respectively, by conjugation. Hence \(f\equiv0\) would kill these two minors separately and, by the end coefficients and their conjugates, all six minors of the two rows in the four entries. This contradicts independence. If \(f=c\ne0\), divisibility by \(Q\) gives \(Q\le\|c\|_1\le2P\); use the axis. If \(f=bZ+c\) with \(b\ne0\), the congruence modulo the **full** \(Q\) puts \((b,-c)\) in the graph, with squared grade at most \((4P)^2\). Both cases give an exact search by signed-symbol enumeration.

**A double root bounds the physical residual.** Assume \(a\ne0\) and \(b^2-4ac=0\). Set \(d=2a\ne0\), \(c_1=-b\), \(M=2^{\lfloor k/2\rfloor}\) and \(A=\|d\|_1+\|c_1\|_1\le6P\). Since \((dH-c_1)^2=4af(H)\), total ramification at two gives \(dH-c_1\in MR\), including when \(k\) is odd. The physical anchor \((Q/M)(d,c_1)\) is therefore fine-feasible and nonzero. Write \(U\) for its squared grade, at most \((Q/M)^2 A^2\). Every graph word through \(U\) has an integral residual
\[
             z=(d y-c_1x)/M,\qquad
             q_0(z)\le A^2 U/M^2\le A^4(Q/M^2)^2\le4A^4.
\]
The first inequality uses the operator norm bound by coefficient one-norm for negacyclic multiplication. Enumerate all integer coefficient vectors of one-norm at most \(\lfloor4A^4\rfloor\). This contains every required \(z\) and costs \((2n+1)^{O(A^4)}\) trials including repetitions and empty fibers. For each, ordinary HNF solves \(dy-c_1x=Mz\), \(y-Hx\in QR\), producing a particular graph pair \((x_0,y_0)\) or rejecting it. When \(z=0\) take \((x_0,y_0)=(0,0)\).

**Exact cost of a named fiber.** Let \(g=n/e\), \(Y=X^g\), \(\lambda=1-Y\), \(\pi=1-X\), so \(\lambda R=\pi^gR\). Before imposing the graph congruence, all integral directions are \((d t,c_1t)\) with \(t\in I_E R\), where \(I_E=(dO_E+c_1O_E)^{-1}\). Indeed each of the \(g\) coefficients of \(t\) in the relative basis \(1,X,\ldots,X^{g-1}\) independently belongs to \(I_E\). The congruence cuts out the ideal \(J=\{t\in I_E R:(c_1-Hd)t\in QR\}\). It contains \(Q I_E R\), so \(J=\pi^j I_E R\) with \(0\le j=\log_2[I_E R:J]\le nk\) by uniqueness of the prime above two. These lattices, including the fractional \(I_E\), follow from integer normal forms after clearing denominators. Write \(j=gq+s\), \(0\le s<g\), and set \(I'=\lambda^q I_E\). Then \(J=\pi^s I'R\). The local bit space \(I'/\lambda I'\) has order two for every invertible fractional ideal \(I'\), by the norm of \(\lambda\). Choose its nonzero residue once by HNF. On its \(g\) copies, multiplication by \(X\) shifts cyclically since \(Y\equiv1\bmod\lambda\). Consequently \(t=\sum_{i<g}X^i t_i\) belongs to \(J\) exactly when all \(t_i\in I'\) and their bits form the binary code \((1+X)^s\mathbb F_2[X]/(X^g+1)\). Here \(\lambda I'R\subseteq J\) gives the reverse implication from the bits. For \(e=1\), \(Y=-1\) and \(\lambda=2\), with the same argument.

At position \(i\), for each allowed bit minimize
\[
          q_{0,E}(x_{0,i}+d t_i)+q_{0,E}(y_{0,i}+c_1t_i)
\]
over the indicated coset of \(\lambda I'\). This is ordinary affine CVP in rank \(e\), using the physical pair as a Euclidean realization. The global cost is the sum because \(d,c_1\in E\) and the relative coefficient blocks are orthogonal. For \(z\ne0\) every completion is nonzero. For \(z=0\) distinguish zero and nonzero local choices. In the zero-bit coset find its least nonzero choice by homogeneous SVP, since both target blocks are zero. The nonzero bit already forces a nonzero choice. Thus the local tables and their witnesses cost \(g2^{O(e)}\operatorname{poly}(\beta)\).

For completeness, at code length \(2N\) split a binary word into lower and upper halves \(u,v\). The polynomial is \((u+v)+(1+X)^Nv\) in characteristic two. If the current exponent \(s\le N\), merge position pairs to output \(u_i+v_i\) and require the shorter output word to have exponent \(s\). If \(s>N\), require \(u_i=v_i\), output that bit, and use exponent \(s-N\). At length one exponent zero admits either bit and exponent one requires zero. For each output bit minimize the sum of the child table entries over the stated bit pairs. Propagate any nonzero flags by logical OR, requiring a nonzero flag at the root for \(z=0\). This recurrence is exact for arbitrary costs at individual positions, including the offset-dependent CVP prices above. There are fewer than \(g\) joins and traceback restores a physical word. [Earlier weighted repeated-root recursion](../../RAMIFIED_BLOCK_TRANSFER.md#the-algorithm) · [Exact fixed-rank leaf pricing](PHYSICAL_GLUE_TREE_COST.md#affine-minimization-and-the-excluded-point)

The double-root branch costs \((2n+1)^{O(P^4)}2^{O(e)}\operatorname{poly}(\beta)\). It compares all feasible minima with the original graph norm. Together with the separable case, every pair of independent probes of coefficient heights at most \(h\) in the same standard degree-\(e\) field gives deterministic exact SVP in \((n+1)^{O((1+h)^8)}2^{O(e(1+h)^4)}\operatorname{poly}(\beta)\), including input-only pair acquisition. In particular constant-height probes give quasipolynomial time for \(e=O(\log^2 n)\) at every dyadic modulus. A failed search at the supplied budgets certifies absence of such a pair in the tested field.

## A deterministic height bound at the native prefix

Suppose \(Q=2^k\ge4\) and \(H\equiv1+2X\bmod 4R\). For every standard subfield of degree \(e\le n/4\), any two \(F\)-independent probes over that field satisfying (1) at full precision obey
\[
                              h_1h_2\ \ge\ Q/2 .
\]
This holds for every choice of the higher bits of \(H\). At a tested precision \(Q'\mid Q\) with \(Q'\ge4\), the same bound applies with \(Q'\) in place of \(Q\).

Choose any integral lift and set \(P=(H-1)/2\), \(g=n/e\). For \(0\le d<g\), the coordinate matrix of \(1,P,\ldots,P^d\) in the relative \(O_E\)-basis \(1,X,\ldots,X^{g-1}\) has an identity minor modulo two, since \(P\equiv X\bmod 2R\). Its determinant is a unit modulo \(Q\), so these columns admit a left inverse over \(O_E/QO_E\). For any \(f\in O_E[Z]\) of degree \(d<g\), write \(f(1+Z)=\sum_{j=0}^d c_j Z^j\). The left inverse gives the exact test
\[
       f(H)\equiv0\bmod QR
          \quad\Longleftrightarrow\quad
       c_j\in 2^{\max(k-j,0)}O_E \quad(0\le j\le d).
\]
In particular every ordinary coefficient of \(f\) is divisible by \(2^{\max(k-d,0)}\), by expanding in powers of \(Z-1\). The strict degree condition is necessary for this argument. For the literal lift \(H=1+2X\), the monic polynomial \((Z-1)^g-2^gX^g\in O_E[Z]\) already vanishes in \(R\).

For the quadratic eliminant the three conditions are \(Q\mid f(1),\,2f'(1),\,4a\) in \(O_E\). Thus each coefficient is divisible by \(Q/4\). Independence makes \(f\) nonzero. If the sum of its coefficient one-norms were \(Q/4\), it would be a single monomial with coefficient a signed basis element times \(Q/4\), contradicting \(Q\mid f(1)\). This sum is therefore at least \(Q/2\). In the displayed factored eliminant put \(s_i=\|T_i\|_1+\|W_i\|_1\) and \(t_i=\|G_i\|_1+\|W_i\|_1\). Submultiplicativity bounds the same sum by \(s_1t_2+s_2t_1\le h_1h_2\), proving the claim. The relation \((Q/4)(Z^2-1)\) attains the polynomial one-norm bound for every such \(H\). Equality for probe heights would additionally require a realization by two probes.
