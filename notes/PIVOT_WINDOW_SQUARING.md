# Exact squaring of pivot windows on a physical digit tree

Fix a punctured shell of energy \(e>0\), a proposed signed pivot \(a\), and an original native prime. Write \(s(y)=\sum_{i\ne0}\omega^iy_i\), so the physical output is \((\operatorname{center}_p(-s(y)),y)\). Suppose an input rational detector \(L(y)\) vanishes on \(s(y)+a=0\bmod p\) and satisfies \(1\le L(y)\le C\) on every miss of the shell, with a written rational upper bound \(C\ge1\). The deterministic doubling construction supplies such a detector with \(C=O(\log p)\) as a sum of univariate rational polynomials in additive centered rows. Both its gauge list and its coefficient precision are charged. The same construction below works with input detectors of a different price. [Rational native pivot detector](RATIONAL_PIVOT_DETECTOR.md)

Let \(D=2\lfloor\sqrt e\rfloor+1\). On the whole product of the \(n-1\) digit alphabets set
\[
   W(y)=1[\|y\|^2=e]\,\bigl(1-L(y)/C\bigr),\qquad A=D^{n-1}.
\]
Then \(0\le W\le1\), every hit has value one, and every other word has value at most \(1-1/C\). Choose a power of two \(K\ge C\log(4A)\), with the natural logarithm, using any certified integer upper bound on the right. Consequently the sum of \(W^K\) on all misses is at most \(1/4\). For **every prefix** the nearest integer to its \(W^K\)-sum is the exact number of hits extending it. This conclusion also holds for an empty shell. The exponent is polynomial at native numerical caps, even though \(A\) can be exponential.

## Starting representation and choice of ranks

Choose a rooted binary tree on the actual digit positions, for example the even/odd conductor tree with the pivot removed and unary nodes suppressed. At each edge use an auxiliary index. Leaves have one array per possible physical digit, and internal nodes combine their two child indices into a parent index. Contracting the tree at given digits evaluates its tensor. For a node \(S\) the matrix with rows indexed by strings on \(S\) and columns by strings on its complement is the *unfolding* across that edge.

If \(L\) is a sum of \(m\) degree-\(d\) polynomials in additive rows, each summand has an explicit representation of edge dimension \(d+1\). Store powers \(0,\ldots,d\) of the partial row sum and combine by binomial expansion. Sum the tensors by direct sum, and include the shell indicator by subtree energy counters through \(e\), dropping larger totals. The initial edge dimensions are at most \((e+1)(1+m(d+1))\). Constants, coefficients and the factor \(1/C\) are included in the root or leaves. This construction works on any of the stated trees.

Squaring a represented tensor pointwise takes the product of each local core with a second copy of itself, pairing corresponding indices. Its provisional edge dimensions are the squares of the old dimensions. Compress after each square, starting with \(W\) if desired. Test the rank of the resulting **actual physical unfolding**, including the shell restriction, rather than inferring rank from its provisional dimension.

## Extracting the exact unfolding ranks and their witnesses

For a provisional tree, cut an edge. Contracting an actual digit string on either side gives a vector indexed by the cut index. The unfolding entry is the pairing of the two vectors. Compute bases of these vectors on all edges in two sweeps.

* From the leaves upward, retain independent vectors together with the actual subtree strings giving them. At a parent combine each pair of retained child strings using the core and reduce the resulting list to a basis. Bilinearity shows that this spans the vectors from *all* subtree strings.
* From the root downward, start with the empty exterior string. At each edge combine the retained parent-exterior strings with the retained strings in the sibling subtree. The same bilinearity yields a basis of actual exterior strings.

If the provisional edge dimension is \(r'\), at most \(r'\) strings are retained on each side. The small matrix of pairings between those bases has the exact rank of the full unfolding. If the allowed cap is \(R\) and that rank exceeds \(R\), elimination gives **\(R+1\) actual strings on each side** whose matrix of full tensor entries has a nonzero \((R+1)\)-minor. This certifies the insufficiency of that edge dimension for that particular power and tree. Its entries can be confirmed directly by concatenating the strings and evaluating the scalar window. A nonzero minor can consist entirely of missed-pivot words.

Otherwise choose rows \(A_S\) and columns \(B_S\) of a nonsingular full-rank minor for every edge \(S\). For the current tensor \(f\), define the interpolation row
\[
     I_S(x_S)=f(x_S,B_S)\,f(A_S,B_S)^{-1}.
\]
For every exterior string \(z\) one has \(f(x_S,z)=I_S(x_S) f(A_S,z)\), since the selected rows span and the selected columns recover their coefficients. At a node \(S=U\sqcup V\) this gives a new core
\[
              f(A_U,A_V,B_S)\, f(A_S,B_S)^{-1},
\]
where the two child row indices are grouped and \(B_S\) is the column index. Contract it with \(I_U(x_U)\otimes I_V(x_V)\). The leaves use \(I_S\) directly and the root uses \(f(A_U,A_V)\). This exact reconstruction has the true unfolding rank on every edge. It needs no nesting assumption on the independently chosen minors. A zero-rank unfolding proves \(f=0\) and can terminate the computation.

## Arithmetic cost and recovery

Let \(Q\) be a common positive denominator for all values of \(W\). Its logarithm is polynomial in the written rational detector data and degrees. For the additive polynomial construction, clear each polynomial's denominators, account for any row scaling in its polynomial coefficients, and use the product of the resulting denominators, including the division by \(C\). For a power \(f=W^u\), all evaluated entries have denominator dividing \(Q^u\) and lie in \([0,1]\). Hence \(Q^uf\) has integer entries of at most \(1+u\log_2 Q\) bits. Each normalized interpolation coefficient above is a ratio of two determinants of an actual \(r\times r\) submatrix, with one row replaced in the numerator. Its bit size is \(O(r(u\log(Q+1)+\log(r+1)))\). This bound also covers each parent core, whose row is the interpolation row of a particular pair of child strings. It resets after each compression. Point evaluations at any selected strings can be made from the input window directly, by exact integer powering.

For the two sweeps, take a common denominator at each provisional core by multiplying its written entry denominators. A partial contraction for a fixed actual string uses each participating core once per summand, with at most \(r'^{O(n)}\) summands, where \(r'\) bounds the provisional dimensions. Every coordinate of a retained vector thus has bit length polynomial in the total written provisional data, \(n\), and \(\log(r'+1)\). Select actual independent vectors by exact rank tests, retaining their original values. Pairings and minor extraction then use matrices of polynomial size in \(r'\) with polynomial-bit entries. Neither the full unfolding nor a list of all prefix strings is formed.

If the initial core dimensions are at most \(r_0\), and all compressed ranks before the last attempted square are at most \(R\), the largest provisional dimension encountered is at most \(\max(r_0,R^2)\), also when this last test fails. Each sweep tries at most the product of two basis sizes per internal node, or the leaf digit count, and checks their independence in the provisional dimension. Thus rank discovery, reconstruction and overflow detection cost \(\operatorname{poly}(n,D,r_0,R,K\log(Q+1),S_{\rm in})\) bit operations per square. There are \(O(1+\log K)\) rounds. Large binary \(K\) is charged through the actual bit length \(K\log(Q+1)\). Here the chosen \(K\) has polynomial numerical size.

On completion, restrict leaves to the requested digit prefix and sum each other leaf array over its alphabet. The resulting tree contraction is exactly the signed rational prefix sum of \(W^K\). It costs \(\operatorname{poly}(n,D,R,K\log(Q+1))\) bit operations, including intermediate cancellations. Round to obtain the integer hit count. A uniform rank in the root count and bisection on digit prefixes prepare the uniform set of punctured words with the prescribed pivot, to the selected circuit precision. Append the original centered native digit, which equals \(a\) on the hits. An empty count certifies an empty trial at that signed pivot.

Testing all energy and signed pivot choices through an input incumbent below \(p^2/4\) covers every minimum without knowing its energy or its pivot. A zero tail cannot form a nonzero, affordable native word by itself in this range. Completed trials can be pooled by their exact counts to prepare distinct true words of the selected energy. A discarded overflow trial may contain a minimum. For a certificate at the first occupied energy, charge every lower trial needed to rule out smaller words, together with any same-energy trials whose words are requested. Input-detected quasipolynomial ranks on all these trials suffice for the full cost.

## An input condition that bounds every power

For the additive polynomial detector, a local linear-algebra test suffices on a growing class of windows. On a cut \(S,\bar S\), call a detector row crossing if both its restrictions are nonzero. Put all summands supported only on \(S\) into a single scalar \(A_S(y_S)\), including any offsets. Do the same on \(\bar S\). Suppose the crossing rows restricted to \(S\) have rational rank \(r\). For fixed exterior digits, \(1-L/C\) is a polynomial in \(A_S\) and \(r\) independent additive readings on \(S\), of degree at most one in \(A_S\) and at most \(d\) in the additive readings. Its \(u\)-th power therefore lies in a common span of at most
\[
                         (u+1)\binom{du+r}{r}
\]
functions of \(y_S\). Multiplication by the exact shell indicator costs a factor at most \(e+1\), by splitting on the subtree energy. Either side of the cut can supply the rank bound by transposition. Constants in the centered pivot and scalings of the rows do not affect the argument. The test uses the actual lifted row coefficients over \(\mathbb Q\).

Consequently, if every edge admits such a side with \(r=\operatorname{polylog}(S_{\rm in})\), and \(e,d,K\) are polynomial in input size, **all powers through \(K\)** have quasipolynomial physical unfolding rank on that tree. The full exact pivot sampler and empty-trial decisions follow at the cost above. The criterion permits arbitrarily many rows contained wholly on one side of each cut. Low rank modulo the native prime alone gives no bound on these rational restrictions. More generally the exact sweeps may find small physical ranks even if this sufficient linear test fails. No rank bound for all dense native prime inputs is established here.

### Selecting an unknown low-rank family from the input

Let a catalogue of \(m\) scalar rows give rational polynomial losses \(0\le l_g\le1\) on the trial shell, each zero on a pivot hit. Suppose some unknown subfamily \(T\) has
\[
                  \max_{g\in T} l_g(y)\ge\delta
\]
on every physical miss, for a proposed \(0<\delta\le1\). This separation only needs to hold on the actual punctured shell. Suppose also that the rows in \(T\) have full coordinate support and satisfy the preceding rank criterion with bound \(r\). The standard nonzero centered native rows have full support because their coefficients are all nonzero modulo \(p\).

The global rational row rank of \(T\) is at most \(3r\) for \(r\ge1\). Indeed if its total rank exceeds \(2r\), every tree edge has exactly one side of restricted rank above \(r\). Orient each edge toward that side. At a sink the components separated from it all have rank at most \(r\). An internal sink has at most three such components. If the sink is a leaf, include its own one coordinate at rank at most one. Subadditivity proves the claim.

Enumerate all choices of at most \(3r\) catalogue rows. For each, take the set \(G\) of all catalogue rows in their rational span, discarding an empty set. One tested \(G\) contains \(T\). For this choice the average \(\bar l=|G|^{-1}\sum_{g\in G}l_g\) lies in \([0,1]\), is zero on hits and is at least \(\delta/m\) on misses. The detector \(1-\bar l\) on the shell has ranks bounded as above with \(3r\) at every cut through any chosen power. Raise it to a power of two \(K\ge(m/\delta)\log(4 C_* A)\). Here \(L_*\) is a separately supplied full detector which is zero on hits and between \(1\) and \(C_*\) on misses, e.g. the full doubling detector.

The successful span need not be recognized from the unknown misses. Test each powered tensor \(f=1[\|y\|^2=e](1-\bar l)^K\) by computing \(E=\sum_y f(y)L_*(y)\). When \(L_*\) is a sum of univariate row polynomials, this costs one contraction per summand with an extra edge factor bounded by its degree plus one. It uses no high power of the full detector. An \(E<1/2\) certifies exact nearest-integer prefix counts for that span. For the covering \(G\) we have \(E\le1/4\). An earlier accepted span also gives correct counts. The work is \(m^{O(r)}\) times the polynomial tree arithmetic in the stated power and ranks. It is quasipolynomial for polylogarithmic \(r\) and polynomially bounded \(m,d,e,1/\delta,C_*\) and input bit lengths. The same search works given a direct promise of a global row-rank bound without the full-support assumption.

If at most \(J\) missed *words* evade the gap, that covering \(G\) still has \(E\le C_*J+1/4\). For any prefix, its true integer count lies between \(\sum f-\sum fL_*\) and \(\sum f\) on the prefix. Bisect only if this interval contains more than one integer. Each ambiguous prefix has \(\sum fL_*\ge1\), so at a fixed depth there are at most \(\lfloor E\rfloor\) of them. This gives an exact count and rank queries under a quasipolynomial exception budget even when the genuine hit count is large. An input cap on \(E\) can be used before expanding the prefixes. The covering span meets the displayed bound. [Ambiguous-prefix counting](RATIONAL_PIVOT_DETECTOR.md)
