# Exact range parity from paired additive factors

Let \(P=2^b\) and let an input present \(m\) sparse polynomials \(F_i\) in \(R_P=\mathbb F_2[X]/(X^P-1)\), with at most \(s\ge2\) monomials per factor. The coefficient of \(X^x\) in their product counts histories of total score \(x\bmod P\) modulo two. Local choices with the same exponent are combined modulo two. A query asks for the sum of the coefficients in a cyclic interval \(I\), including a singleton. An interval after any prescribed odd change of gauge is also allowed by multiplying all exponents by that unit before running the construction. The integer \(P\) can be exponential in the input length.

## Acquiring the pairs from the input

Choose a power of two \(K\). At a level of modulus \(P'>K\), reduce the live factors modulo \(X^{P'/K}-1\). Partition them into classes up to monomial translation. Two nonempty sparse supports can be compared by mapping a fixed member of the first to each member of the second and checking equality. Two zero reductions always match. In each class pair the factors arbitrarily, declaring one representative per pair. Record one translation per pair and leave one singleton for an odd class. Pass the representatives, reduced modulo \(X^{P'/2}-1\), to the next level. The modulus and the number of factors both decrease by at least a factor of two whenever the level has at least two factors. A zero representative is allowed. A level stops if it has at most one factor or \(P'\le K\). All these operations use sparse supports and polynomial bit arithmetic. At a fixed level no pairing with this reduction-and-translation rule can have fewer singletons than the number of odd classes. The measured total number of planned singletons is denoted \(L\), and the number of pairing levels is at most \(h=\lceil\log_2(2m)\rceil\).

Here is a bound for this single written hierarchy. The parity of any queried interval, after omitting any specified \(t\) input factors, can be found in
\[
             \operatorname{poly}(b,m,s,K)\,
             m^{O(Kh)}s^{\,O(L+th+Kh^2)} .
\]
The bound charges the complete computation and permits the interval to depend on the input. In particular, \(K,L,t\) polylogarithmic in the input size suffice for quasipolynomial work. The same holds when \(L\log s\) is polylogarithmic. The plan and its bound are available before any occupied target is known.

## The characteristic-two cancellation

At a live planned pair use its recorded shift \(d\) to write \(B=X^d(A+E)\). The reduction rule gives
\[
                       E\in (X+1)^{P'/K}R_{P'} .
\]
Indeed \(X^{P'/K}-1=(X+1)^{P'/K}\) in characteristic two, and \(R_{P'}\) is the truncated ring \(\mathbb F_2[u]/u^{P'}\), \(u=X+1\). With all fixed shifts collected, the pair contributes \(A^2+AE\). Expand the product of fully present pairs by the subset \(T\) on which \(AE\) is used. Any \(|T|\ge K\) contributes zero to the entire group algebra, independently of the queried interval. For a surviving \(T\), expand the at most \(2s^2\) monomials of each \(AE\) and the at most \(s\) monomials of each unmatched live singleton. Each resulting term has the form
\[
                   X^z\Big(\prod_{i\notin T}A_i\Big)^2
\]
where the product runs only over fully present pairs. Frobenius squaring doubles exponents and depends only on the product of their representatives in \(R_{P'/2}\). The new query is the preimage of \(I\) under \(x\mapsto 2x+z\bmod P'\). Subtract \(z\), unwrap the resulting cyclic interval, and retain its even integers. Their halves form a cyclic interval modulo \(P'/2\), possibly empty or full. Thus one new interval suffices even when the old interval crosses zero. Sum these recursive answers in \(\mathbb F_2\). The terminal case with \(P'\le K\) is an ordinary length-\(P'\) residue table. With zero or one live factor a sparse lookup suffices.

To bound the number of calls, suppose \(t_j\) planned factors are absent in a branch at level \(j\). A planned pair losing either member produces no representative in the next recursive product. Each such pair costs at most one extra singleton expansion; a fully absent pair costs none. The explicit errors remove at most \(K-1\) further representatives. Hence \(t_0=t\), \(t_{j+1}\le t_j+K-1\). The total number of singleton expansions along any branch is at most \(L+th+(K-1)h(h-1)/2\). Choosing the error subsets at all levels costs \(m^{O(Kh)}\) and expanding them costs \((2s^2)^{O(Kh)}\). This proves the stated bound including the calls on branches where the layout ceases to be exactly paired.

One can charge the actual discrepancies instead of the uniform cutoff. If \(e_i\) is the \(u\)-adic order of the normalized nonzero \(E_i\), only subsets with \(\sum_{i\in T}e_i<P'\) contribute. For a sparse nonzero \(F\) of canonical degree less than \(P'\), write \(F=F_0+X^{P'/2}F_1\) using its low and high halves. In the \(u\)-variable this is \((F_0+F_1)+u^{P'/2}F_1\). If \(F_0+F_1\ne0\), its order is less than \(P'/2\) and is the requested order. Otherwise add \(P'/2\) and recurse on \(F_1\). The order of zero is infinite. Computing all orders costs polynomially many sparse operations in the bit length. These orders and the presence of zero discrepancies can substantially shorten the expansion.

## One marked leaf at an isolated grade

Suppose a canonical bounded verifier has been compiled into the local choices, with one consistent accepting transcript per history. The wire and gate construction uses an additive integer discrepancy \(V=\sum_i3^i d_i\) with \(|d_i|\le1\). Its zero preimage is exactly agreement at every gate pin. Signed window endpoints, the original metric comparison and any input constraints can be included in this verifier. The number of wire occurrences and the bit length of \(V\) are polynomial in the written verifier. A binary isolating grade \(g\) of polynomial numerical range can be appended as another positional digit, using a stride greater than \(2\max|V|\). Choose \(P\) larger than twice the absolute range of every packed score, including queried targets. Thus a coefficient at the prescribed integer means literal agreement and that grade. The pairing condition is checked on the **graded** factors. Including a grade or a new verifier can change the measured plan. [Canonical full-input compiler](PARITY_CUT_COMPLEXITY.md) · [Isolation for window histories](FULL_METRIC_RADIX_WINDOWS.md)

For each physical output bit, restrict its own wire factor to choices with value one, sum over its at most \(s\) monomials, and use the unmarked plan with that one original factor omitted. At a unique occupied grade the resulting vector of relative-to-the-grade marked parities is exactly the physical bit string. One can try each polynomially many grades and verify every decoded candidate against the original input. This prices a simultaneous readout via one-hole queries at the singleton, without assuming that successively pinned verifier instances remain compressible. Standard random linear isolation of the labeled history choices gives a unique least grade with probability at least one half when the ungraded query is occupied. The probability of successful readout is bounded below by the **joint** event of isolation and an affordable plan on the graded factors. An ungraded odd count alone does not identify a word.

## A second terminal calculation

Let \(e_i\) be the \(u\)-order of \(F_i\), and \(H=\sum_i e_i\). If \(H\ge P\), the entire product vanishes. If \(0\le P-H=k\) is small, compute just its \(k\) coefficients \(c_j\) at \(u^{H+j}\), for \(0\le j<k\). For each factor the normalized truncated coefficients at \(u^{e_i+l}\) are obtained from its sparse monomials \(X^a=(1+u)^a\). The coefficient at degree \(v\) is one exactly when every binary one-digit of \(v\) is a one-digit of \(a\). Multiply the normalized truncations to degree \(k-1\). For \(u^v=(1+X)^v\), its coefficient sum on \(I\) is the parity of the integers \(x\in I\) satisfying the same digit inclusion \(x\subseteq v\), found by binary digit counting at the endpoints. This is an exact \(\operatorname{poly}(m,s,b,k)\) terminal price, even for intervals of exponential length. It also applies at intermediate recursive levels.

The hypotheses concern arithmetic of the actual input factors. Signed rotation need not induce agreement modulo a high power of \(X+1\) on a packed score. Even a perfect untagged symmetry can give an identically even shell. Such an identity is a parity statement and supplies no emptiness certificate at that grade. For unrestricted metrics, neither the number of unmatched factors nor the defect cutoff has a known uniform bound for isolating presentations of occupied windows.

## Random isolation on the original factors

There is a readout that keeps the ungraded plan exactly as acquired. Each requested output bit is a function of one local choice, such as its own wire in the canonical compiler. Let \(S\) be the set of output bit strings with **odd** multiplicity among the histories in the interval. For a one-transcript-per-word presentation this is the set of attained words. Write \(W=|S|\), \(D\) for the number of output bits, and fix a budget \(k_{\max}\). Every polynomial of degree at most \(k_{\max}+1\) over \(\mathbb F_2\) in the bits can be summed on the interval from its monomials, by replacing at most \(k_{\max}+1\) individual factors per monomial. When several marks come from one factor, first restrict that factor to the intersection of their local events. Expand the resulting restricted factors sparsely and invoke the original plan with the corresponding omissions. Even-multiplicity output strings contribute zero.

For each \(k=0,\ldots,k_{\max}\) draw a uniform affine map \(h:\mathbb F_2^D\to\mathbb F_2^k\). Its evaluations at distinct strings are independent and uniform in pairs. Measure the parity of the bucket \(h(x)=0\) and the same parity marked by each output bit. The bucket indicator in characteristic two is
\[
                       \prod_{j=1}^k(1+h_j(x)).
\]
It and its one-bit variants expand into at most \((D+1)^{k+1}\) terms. The random score never enters the input factor support. If \(W=1\), the unfiltered \(k=0\) readout is already exact. If \(2\le W\) and \(k=\lceil\log_2(2W)\rceil\le k_{\max}\), the expected bucket count \(\lambda=W/2^k\) is in \((1/4,1/2]\). With \(Z=|S\cap h^{-1}(0)|\), pairwise independence gives
\[
             \Pr(Z=1)\ \ge\ \mathbb E Z-\mathbb E[Z(Z-1)]
                            \ \ge\ \lambda-\lambda^2
                            \ \ge\ 3/16 .
\]
On that event the unmarked parity is one and the marked bits give the unique odd-multiplicity string in the bucket. Verify the word. Trying all the prescribed \(k\)'s needs no prior estimate of \(W\). At a quasipolynomial bound on \(W\), this preserves the stated quasipolynomial cost when the ungraded plan is affordable. If canonical history labels are used, verify their decoded physical words. When an output string can have arbitrary even multiplicity an empty odd support is possible on an occupied interval.

A deterministic consequence of the same prices is a cardinality test. If every squarefree bit monomial of degree at most \(k\) has sum zero and \(S\ne\varnothing\), then \(|S|\ge 2^{k+1}\). For \(k=0\) this is nonzero even cardinality. For \(k>0\) a nonempty \(S\) then has a varying coordinate. On either slice, sums through degree \(k-1\) vanish by multiplying by that coordinate or by one plus that coordinate. Apply induction to both nonempty slices. This is a statement about physically distinct labels on the original query and all its affordable degree-\(k\) measurements. It gives no lower bound on their mass under an unrelated preparation distribution.

## The same pairing plan prices counts modulo powers of two

For \(a\ge1\) keep the actual sparse local choice polynomials over \(\mathbb Z/2^a\mathbb Z\), retaining even coefficients. Acquire the plan by their reductions modulo two as before. In this paragraph \(s\) bounds the number of original local monomials, including ones that might disappear modulo two. At each level pass representatives with their actual coefficients to the smaller modulus. With \(Q=P'/K\), put
\[
   R=(\mathbb Z/2^a\mathbb Z)[X]/(X^{P'}-1),\qquad J=(2,X^Q-1)\subset R .
\]
Reduction modulo two gives \(J^K\subseteq 2R\), since \((X^Q-1)^K=X^{P'}-1=0\) in that reduction. Hence \(J^{aK}=0\). For a matched pair with recorded shift \(d\), use the identity
\[
           X^{-d}AB=A(X^2)+E',\qquad
           E'=X^{-d}AB-A(X^2)\in J.
\]
The equality modulo \(J\) follows from the match and Frobenius in the quotient of characteristic two. The explicit difference has at most \(s^2+s\) monomials, regardless of coefficient valuations. Every product of \(aK\) such differences vanishes identically modulo \(2^a\). The other factors are already dilations \(A(X^2)\), with the original coefficients, so the preimage-interval and omitted-factor recursion applies literally. Use cutoff \(aK\) in the work bound, replace \(2s^2\) by \(s^2+s\) in the branching proof, and charge polynomial \(a\)-bit arithmetic. In particular, all fixed plans affordable under the parity bound remain quasipolynomial for \(a=\operatorname{polylog}\). This extension uses the elementary length-\(P'\) terminal when \(P'\le K\). The special Lucas terminal above was only stated in characteristic two.

Suppose the multiplicities of every output string are divisible by \(2^j\). Any sum of integer bit monomials on the histories is then divisible by \(2^j\). Compute its residue modulo \(2^{j+1}\), divide by \(2^j\), and reduce modulo two, **before** forming the Boolean hash expressions above. The priced moments now belong to the set of actual distinct strings of multiplicity exactly \(2^j\) times an odd integer. Thus the readout still works when every original marked parity is zero. One can try each \(j\) up to the budget; only \(j\) equal to the minimum valuation of a positive multiplicity needs to have the stated guarantee, and all reported words undergo verification. This lets a uniform multiple introduced by a documented augmentation be removed at cost polynomial in its bit length in the defect cutoff. A general nonuniform source still needs at least one affordable valuation layer with a small enough set of physical labels.

## Simultaneous binary readings of arbitrary rank

Give each local choice an additional tag in \(A=\mathbb F_2^g\), using vector addition. This includes writing arbitrarily many binary linear observations of the entire physical bit string at once. We can ask for both the raw cyclic interval and any polynomial-time test on the sum of all the tags, including a named value, an affine subspace or a window on its binary interpretation.

At the first level set \(Q=P/K\) (assume \(P\ge K\)). Suppose some subspace \(H\subset A\) of dimension at most \(h_0\) allows all but \(l_0\) sparse factors to be paired up to translation after reduction to \(C_Q\times(A/H)\) in characteristic two. Both \(H\) and the pairs can be found within
\[
                       (1+m^2(s+1)^4)^{O(h_0+1)}
                       \operatorname{poly}(b,g,m,s).
\]
This price has no \(2^g\) factor. With a found \(H\), use a first-layer cutoff \(K+\dim H\) in the characteristic-two algorithm. Only the original raw untagged algorithm is needed in subsequent levels. Arbitrary range tests on the tags add just their evaluation cost per branch. The same result for modulus \(2^a\) uses the cutoff \(a(K+\dim H)\).

To see the cutoff, map the group algebra of \(C_P\times A\) to that of \(C_Q\times(A/H)\) in characteristic two. Its kernel is generated by \(X^Q-1\) and by the elements \([v]-1\) for a basis of \(H\), where \([v]\) is the tag monomial. This presentation follows by imposing the relations identifying all kernel group elements with one. The first generator has \(K\)-th power zero and the other generators have square zero. Every product of \(K+\dim H\) elements of the kernel vanishes by expansion and pigeonhole. Over integers modulo \(2^a\), the same power of the kernel of the reduction lies in twice the full ring. The pair identity with the dilation by two therefore works as above. Crucially, every dilated representative has **zero tag** because \(2A=0\). After choosing an explicit term from each defect and each singleton, the whole tag is known from these terms and the fixed translations. Test it immediately. Only a raw-score interval reaches the recursive product. Its unmarked sparse representatives and remaining hierarchy are computed explicitly. Large tag rank is harmless under this measured first-layer fit.

To find \(H\), start with \(H'=0\) and retain a branch with \(H'\subseteq H\) in the proof. At every node find the sparse translation classes in \(C_Q\times(A/H')\) and count the odd classes. Reduction to \(A/H\) induces a map of these classes, since it commutes with monomial translation. If the current count exceeds \(l_0\), two distinct current odd classes must coalesce after that map. Otherwise every odd class would remain odd, even if joined by any number of even classes. Try every pair of odd classes, using one sparse representative of each, with equal terms canceled modulo two at the current quotient.

When such two representatives coalesce, either two distinct entries of one support collide in \(C_Q\times(A/H)\), or both nonempty supports map injectively and agree up to translation. In the first case their same-raw-coordinate tag difference belongs to \(H\setminus H'\). In the second, select one matched pair of entries to fix a lift of the translation from the two observed supports. If every other match already agreed under that translation modulo \(H'\), the two current classes would have coincided. Thus the discrepancy at another match gives an element of \(H\setminus H'\) that is the sum of four observed tags. Zero reductions also obey this argument: a nonzero current support that maps to zero has an internal collision. Choose arbitrary tag lifts of the current support entries; changing lifts by \(H'\) does not affect the claim. Branch on all nonzero-modulo-\(H'\) candidates of these two types and adjoin the chosen vector to \(H'\). Stop at dimension \(h_0\) or a sufficient fit. Each iteration on the covered branch raises dimension; this proves the acquisition bound.

Sparse representatives with even multiplicity must be retained in the actual integer computation and in each restricted local wire, even if they disappeared when acquiring a mod-two plan. The unmarked higher-level costs are measured on the representatives from the returned pairs. Thus the computation can certify its cost from the tag maps and local data; the existence of a compact first-layer fit, and the later raw costs, still require examination on the actual input.

### Listing complete physical words at the first layer

In fact the first tagged layer alone gives a list independent of the raw interval. For every term of its expansion, collect its fixed tag from the translations, defects and singletons. Discard the remaining unmarked product entirely for list construction. The resulting explicit set contains every tag at which **any** raw coefficient is nonzero, since an absent tag has no contributing summand at any raw score. At modulus two this costs at most \((1+m(s^2+s))^{O(K+\dim H+l_0)}\) operations per fitted plan, up to polynomial bit factors. At modulus \(2^a\) replace \(K+\dim H\) by \(a(K+\dim H)\). Deduplication is optional.

For a one-transcript-per-word original verifier, take \(g=D\) and mark the whole \(D\)-bit physical word, assigning each bit to its own wire choice. At the accepting raw target, each valid word has coefficient exactly one at its own tag. Enumerating the first-layer list and applying the original verification to each tag therefore returns **every** valid word on that query. It also decides emptiness, even if none of the first-layer candidates has any raw continuation. This particular readout requires neither later raw-table contractions nor isolation of a single grade within the query. For an encoding with padded histories, the same conclusion applies to physical words of multiplicity nonzero modulo the chosen \(2^a\). A smaller selection of tagged readings yields a list for the corresponding occupied classes only under the same coefficient-nonvanishing condition. Thus a compact fitted input can name a next window before the common raw target is selected; the compactness of such a first layer on general lattice verifiers is unproved.

### Moving the physical marks onto gate choices

There is an obstruction to the literal wire-only marking above. Suppose its \(D\) physical wire factors have two choices carrying tags \(0,e_i\) respectively and every other factor has only zero tags. Mark reductions are in \(C_Q\times(A/H)\). If \(e_i\notin H\) the two terms are distinct there, so this wire cannot match a zero-tag factor. Matching it with a different physical wire \(j\) requires \(e_i+e_j\in H\), regardless of translation and ordering. If \(z\) of the \(e_i\)'s are in \(H\) and at most \(l_0\) factors are unpaired, \(H\) must contain the \(z\) independent axes and the sums of axes of at least \((D-z-l_0)/2\) disjoint other pairs. All these directions are independent. Thus
\[
                            2\dim H+l_0\ \ge\ D .
\]
This rules out a cheap complete-word fit by placing independent marks on the original wires alone when \(D\) is large.

The verifier supplies a simultaneous price for moving those marks. For each local choice \(c\) let \(\delta(c)\in\mathbb F_2^v\) be its vector of contributions to all wire–gate-pin disagreements modulo two, including signs reduced modulo two. On every accepting raw history the total \(\delta\) is zero. Consequently any matrix \(C:\mathbb F_2^v\to A\) gives new valid local tags
\[
                              a'(c)=a(c)+C\delta(c).
\]
Their total on a valid word is still the original requested vector; their total on a foreign history can change. Additional known additive binary identities of every valid history may be appended to \(\delta\).

Here is an exact minimization over all these matrices, with no search over their entries. Select disjoint prospective first-layer pairs from the raw local factors. Within each pair prescribe a bijection of its actual choices that matches raw exponents modulo \(Q\) up to one constant translation. This is a sufficient input-testable configuration, and uses all local choices, including duplicate labels. Each candidate pair map of bounded-size factors can be tried locally. The following minimization is for one complete set of prescribed maps; it makes no simultaneous search claim for exponentially many plans.

For a pair and each matched choice \(c,d\), form \(u=a(c)+a(d)\) and \(v'=\delta(c)+\delta(d)\). Subtract the values at one reference match in the same pair (addition in characteristic two). Stack the resulting contrast columns from all pairs into maps \(B:\mathbb F_2^t\to A\) and \(E:\mathbb F_2^t\to\mathbb F_2^v\). The repaired tags match in \(A/H\) up to one tag translation per pair precisely when \(\operatorname{im}(B+CE)\subseteq H\) for these prescribed matches. Consequently the minimum dimension of such an \(H\) over all \(C\) is
\[
                             \operatorname{rank}(B|_{\ker E}).
\]
In fact \(B+CE=B\) on \(\ker E\). Conversely choose any complement \(U\) to \(\ker E\), define \(C(Eu)=Bu\) for \(u\in U\), and extend \(C\) to the ambient space. Then \(B+CE\) vanishes on \(U\) and has image exactly \(B(\ker E)\). All matrices, repairs and per-pair translations come from binary elimination on the given input.

Combining this fit with first-layer list construction prices the *physically correct* total of any number of binary readings across all the chosen pairs, including the output word. One sufficient measured condition is that the discrepancy contrast matrix has polylogarithmic nullity, even if no uncorrected wire-only tag fit would be affordable. The sharper measured cost uses only the rank of the requested readings on that nullspace. When it is large, its basis gives explicit dependencies of the binary pin contrasts. Simultaneous nonlinear gate validity and exact raw cancellation for an actual changed history do not follow merely from such a binary dependency.
