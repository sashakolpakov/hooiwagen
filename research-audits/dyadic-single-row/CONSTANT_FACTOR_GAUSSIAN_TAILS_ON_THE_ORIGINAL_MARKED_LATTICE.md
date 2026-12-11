# Exact shortest words from factor-two estimates of nonzero Gaussian mass

Let a positive rational lattice be given in an integer basis. Write its dimension as \(N\). Clear the Gram denominators once, obtaining an integral positive Gram matrix \(G\) and \(q(x)=x^tGx\). This preserves the minimizing words. For a rational center \(c\) and a positive inverse temperature \(t\), the query asks for
\[
       \log\sum_{0\ne x\in\mathbb Z^N}\exp(-tq(x-c))
       \quad\hbox{to absolute error at most }\log 2 .
\]
The omitted word is the original zero, at every center. An integer exponent and bounded mantissa suffice to communicate a factor-two approximation. The absolute size of the logarithm can be large. All the queries below have logarithms of polynomial *binary length* in the written input.

There are two reductions. For every rational lattice, one deterministic query suffices at a temperature of polynomial binary length. For every original fixed-rank dyadic marked lattice, a uniformly acquired dual frame gives a polynomial number of queries at one common temperature of polynomial **numerical** size in integral-grade units. The query lattice and its Gram are the same throughout. Postprocessing is deterministic, and every tie is allowed. The second reduction uses the existing quantum independent-vector preparation. In the original rational metric the temperature is multiplied by the denominator-clearing scalar. [Original fixed-rank frame](../../TIGHT_ORBIT_READINGS.md) · [Earlier warm one-call reader](ONE_NEARLY_CENTERED_GAUSSIAN_VALUE_FOR_A_SHORTEST_WORD.md) · [Earlier cold one-call reader](COLD_GAUSSIAN_TAIL_THROUGH_ONE_ISOLATED_FIRST_WORD.md)

## Reading a support value

Let \(\mu=\min_{x\ne0}q(x)\), \(U\ge\mu\) a written upper bound, and \(l\) an integral covector. Define \(s(l)=\max_{q(x)=\mu} l(x)\). It is nonnegative by antipodal symmetry. Choose an integer \(D>8\max(1,\|l\|_*\sqrt{U+1})\), where \(\|l\|_*^2=lG^{-1}l^t\). Use \(k=16(N+1)\), \(t=kD\), and \(c=G^{-1}l^t/(2D)\). Thus \(\sqrt{q(c)}<1/(16\sqrt{U+1})\). Adding the known rational \(kDq(c)\) to the returned log yields an approximation to
\[
     \log Z_l=\log\sum_{x\ne0}\exp[-k(Dq(x)-l(x))].
\]
The least exponent cost is the integer \(F_*=D\mu-s(l)\). Indeed, at grade \(\mu+j\), \(j\ge1\), Cauchy–Schwarz gives \(|l(x)|\le\|l\|_* j\sqrt{U+1}<Dj/8\), since \(\mu+j\le j^2(U+1)\). Each such cost exceeds \(F_*\) by at least \(7Dj/8\).

Packing balls of radius \(\sqrt\mu/2\) gives at most \(3^N\) words at the first grade and at most \((1+2\sqrt{1+j/\mu})^N\le 3^N\exp(Nj/2)\) at grade \(\mu+j\). In particular
\[
 1\le e^{kF_*}Z_l\le
 3^N\left(1+\sum_{j\ge1}\exp[-(7kD/8-N/2)j]\right)\le2\cdot3^N.
\]
Even after including the factor-two query error, the error in \(-\log Z_l/k\) as an estimate of \(F_*\) is below \(\log(4\cdot3^N)/k<1/4\). Nearest-integer rounding therefore yields \(F_*\) exactly. Because \(0\le s(l)<D/8\), rounding \(F_*/D\) recovers \(\mu\), and subtraction gives \(s(l)\). The log can equivalently be returned rounded to the nearest half-integer. The margin permits fixed additional arithmetic guard precision.

## One deterministic query for an arbitrary rational lattice

Take \(U=\min_i G_{ii}\), and choose \(H\ge1\) integral with \(H\ge\max_i\sqrt{U(G^{-1})_{ii}}\). Every shortest word has integer coefficients in \([-H,H]\). Use \(l(x)=\sum_{i=1}^N(2H+1)^{i-1}x_i\); its values on that box have unique balanced digits. Its maximum on the shortest shell therefore gives one signed shortest word in the original basis. Choosing \(D\) by an outward dyadic bound on the displayed rational square costs polynomially many written bits, including when \(U\) and \(H\) have large numerical values. Compute \(F_*\), decode \(s(l)\), and check the original grade. This is a polynomial-time one-query reduction with binary temperature.

For these single packed queries there is a converse using one ordinary exact SVP call. Take a positive rational \(\gamma\) with \(\gamma\|l\|_*^2\le1/[4(U+1)]\). Every word above the first grade has \(q(x)-\gamma l(x)^2\ge(1-1/[4(U+1)])(\mu+1)>\mu\). A shortest word for this perturbed positive form maximizes \(|l|\) on the original first shell. Choose its sign to recover \(F_*\). At this injective probe, the sum of the other first-grade terms relative to the leading term is at most \(\sum_{j\ge1}e^{-kj}\), since their integer losses are distinct. Higher grades contribute at most \(3^N\sum_{j\ge1}\exp[-(7kD/8-N/2)j]\). The total is below one. Thus \(-kF_*-kDq(c)\) meets the specified log accuracy for the raw punctured query. The reverse uses an ordinary rank-one metric perturbation, which can break a cyclotomic marking.

## Common polynomial temperature on every fixed-rank marked input

The existing independent-vector construction on the original marked lattice and its dual gives a feasible \(U\) and \(N\) independent integral covectors \(v_i\), with \(b=\max_i\|v_i\|_*\) and \(b\sqrt U\le N\Phi_N^2\), \(\Phi_N=O(N)\). This follows from \(\sqrt U\le\Phi_N\sqrt\mu\), \(b\le\Phi_N\lambda_N(L^*)\), and Euclidean transference. The acquired covectors need only be rationally independent. The matrix \(V\) of their rows has a rational inverse even when its integer image has large index. Preparation carries the fixed-ring-rank quasipolynomial quantum running time and its stated failure convention. [Frame construction and bit bounds](../../TIGHT_ORBIT_READINGS.md) · [Independent-vector calls](../../TRANSLATED_PREFIX_PREPARATION.md)

Let \(R=\max(1,\lceil b\sqrt U\rceil)\). The finite set \(S=\{Vx:q(x)=\mu\}\) consists of integral vectors in \([-R,R]^N\). We can query its support function \(h(w)=\max_{y\in S}w^ty\) by using \(l=w^tV\) above. Consider the integer potential
\[
                       P(w)=2h(w)-\|w\|_2^2.
\]
Start at \(w=0\). Test all \(2N\) coordinate neighbors and move to any with a strict increase. For every \(w\),
\[
 P(w)=\max_{y\in S}(\|y\|_2^2-\|w-y\|_2^2)\le NR^2.
\]
If a maximizing \(y\ne w\), choose a coordinate \(i\) on which they differ and set \(s=\operatorname{sign}(y_i-w_i)\). Then \(P(w+s e_i)-P(w)\ge2|y_i-w_i|-1\ge1\). After at most \(NR^2\) strict increases, the stopping point is itself the unique maximizing label. Return \(V^{-1}w\) and verify its integrality and original energy. No tie-breaking assumption enters any oracle call.

Every visited \(w\) has \(P(w)\ge0\), whence \(\|w\|_2\le2\sqrt N R\). The probes, including all its neighbors, have \(\|w\|_1\le2NR+1\). Since \(U\ge\mu\ge1\), choose the same dyadic integer \(D>8\max(1,(2NR+1)b\sqrt{U+1})\) for every query, within a factor two of the threshold. Both \(D\) and \(kD\) are numerically polynomial in \(N\). There are at most \(1+2N(NR^2+1)\) queries. All readings, coordinates of centers, rational changes of scale and exponent corrections take polynomial written bits. A bounded-error forward algorithm can be amplified per call to keep the probability of any error below a chosen constant, using the given polynomial query bound.

This identifies a forward computation sufficient for the general fixed-rank shortest-word bound. Efficiently estimating the nonzero mass at these probes is still open. A factor-two estimate for the ordinary sum including zero has a different error guarantee: the omitted zero can dominate the entire nonzero mass. On inputs admitting a complete first-shell enumeration, summing the first-shell terms already evaluates each of the specified punctured queries within a factor two. The omitted higher grades have relative mass at most \(3^N\sum_{j\ge1}\exp[-(7kD/8-N/2)j]<1\) on every probe, taking one first-grade maximizer as denominator. Weighted summation can be carried out after subtracting its leading exponent, with compact logarithmic output.

## A comparison of positive moments suffices

There is a weaker forward specification for the same marked inputs. For each pair of coordinate neighbors actually tested during ascent, ask which has the larger **quadratic-weighted** Gaussian sum
\[
 T(w)=\sum_{x\in\mathbb Z^N}q(x)\exp\!\left[-k\big(Dq(x)-w^tVx+\|w\|_2^2/2\big)\right].
\]
The weighting vanishes exactly at the original zero. This query returns a single bit. It requires no estimate of the absolute normalization or the original minimum value.

In the preceding packing calculation divide the sum by its first maximizing term. Inserting the weight \(q(x)\) adds \(1+j/\mu\le 1+j\) to the higher-grade bound, which still has sum below one after removing the common \(3^N\) factor. Consequently
\[
 \log T(w)=\log\mu-kD\mu+\tfrac{k}{2}P(w)+e_w,
 \qquad 0\le e_w\le\log(2\cdot3^N).
\]
For two coordinate neighbors \(w,w'\), \(P(w')-P(w)\) is odd because their squared lengths have opposite parity and their support values are integers. Therefore the larger sum exceeds the smaller by a factor at least \(\exp(k/2)/(2\cdot3^N)>\exp(6N)\). Comparing them gives the exact ascent decision. At most \(2N(NR^2+1)\) such comparisons return a word in the first shell. All comparisons have the stated gap, including on the last iteration. A sample of the port label from the two normalized positive masses would give the heavier port with probability at least \(1-e^{-6N}\); independent repetitions and a majority vote can price a desired overall failure bound. Acquiring the comparison or the normalized port law on unrestricted inputs remains the forward problem. This formulation isolates it even when the shared term \(-kD\mu\) is numerically larger than every polynomial in the dimension.

A finite check used the marked rank-two Gaussian lattice with \(N=4\),
\[
 q(a,b,c,d)=2^{120}\big(2(a^2+b^2+ac+bd)+3(c^2+d^2)\big)+a^2+b^2+c^2+d^2 .
\]
The common quarter rotation on \((a,b)\) and \((c,d)\) is an isometry. Completion of squares gives the four first words \(\pm e_1,\pm e_2\) at the odd grade \(2^{121}+1\). With \(Vx=(2a+3b,a-b,c,d)\), \(D=4096\) and \(k=80\), a direct log-sum over the nonzero words in \([-2,2]^4\) at 90 decimal digits, perturbed by alternating \(\pm\log2\), returned successive labels \((0,0),(1,0),(2,0),(3,0),(3,-1)\) in the first two entries; the other entries remained zero. Inverting the last label gave \(e_2\). This replay used a finite box. The packing proof bounds the omitted grades of the full lattice at the same probes.

## Ordinary shifted Gaussian sums on the ramified flag

A further version uses ordinary **unweighted** Gaussian evaluations with every point of each query lattice included. It uses the existing index-two ramified flag. With \(n\) the degree of the dyadic field and \(N=rn\), refine the quotients of \(L\supset(1-\zeta)L\supset\cdots\supset(1-\zeta)^nL=2L\) into \(N\) successive index-two inclusions of marked modules. The scalar action on each intermediate vector space factors through \(\mathbb F_2\). For each inclusion choose a representative \(v_i\) of its nontrivial coset over the smaller module \(J_i\). The disjoint cosets \(v_i+J_i\) partition \(L\setminus2L\), including **every** first word. HNF computes all the bases and representatives with polynomial original bit length. [Construction and verification of the ramified flag](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

For the probe \(l=w^tV\), ask for constant-factor estimates of the positive ordinary sums
\[
              Z_i=\sum_{z\in J_i}\exp[-kDq(z-(c-v_i))].
\]
In coordinates of \(J_i\) this is a full-lattice query at a written rational center. The unperturbed center \(-v_i\) has exact order two modulo \(J_i\). Summing the positive estimates gives a factor-two estimate of the sum over \(L\setminus2L\). The lower bound in the support-value proof uses one first maximizer, which is still present; its upper bound only decreases. The same integer rounding therefore recovers the original \(s(l)\) and \(\mu\), with all failed or irrelevant cosets charged. Neither solving affine CVP nor finding an occupied flag branch is assumed. Positive sum aggregation from compact logs can subtract their maximum, omit terms smaller than \(1/(16N)\) times that maximum, and use constant guard precision; this adds less than the existing rounding margin.

Thus the polynomial-temperature reduction also works with ordinary factor-two estimates on original-field fixed-rank modules, up to \(N\) calls per probe. For \(J_i\) the quadratic remains the restriction of the same integralized source metric, with no fresh rescaling by its own grade step. The targets are explicit perturbations of order-two points, and their exponents have polynomial written length in the original input. This removes the need for a special punctured-sum primitive when changing to the flag submodules is allowed. An efficient ordinary evaluator at these cold affine targets would give the general bound.

## Exact ramified torsion targets with one extra ring coordinate

The rational perturbations of those targets can be eliminated by changing the metric and adjoining one copy of the original ring \(R=\mathbb Z[\zeta_{2n}]\). This composes the marked unit-tag construction for directional moments with the ramified flag. The resulting oracle asks for an ordinary positive Gaussian, to a factor of two, **exactly at a nonzero target killed by \(\pi=1-\zeta\)**. The ring rank increases from \(r\) to \(r+1\), the field degree stays \(n\), and the numerical inverse temperature is \(k=16(N+1)\) in the following metric. [Unit-tag construction](TWO_DIRECTIONAL_THETA_MOMENTS_FROM_SMALL_ORTHOGONAL_COMPONENTS.md#a-scalar-oracle-reduction-with-one-unit-tag)

Let \(q_0\) be the ordinary coefficient sum of squares on \(R\). For the selected probe \(l\), define \(A:L\to R\) with coefficient \(j\) equal to \(l(\zeta^{-j}x)\) for \(0\le j<n\). This map is \(R\)-linear by signed coefficient rotation, and \(q_0(Ax)\le n\|l\|_*^2q(x)\). Define the invariant positive quadratic
\[
    Q_l(x,y)=Dq(x)+Cq_0(y)-\langle Ax,y\rangle_0,\qquad
    \alpha= n\|l\|_*^2/(2D).
\]
Choose a written integer \(C\ge\max(4D(U+1),8\alpha,4)\) by outward rounding. Cauchy–Schwarz gives \(Q_l(x,y)\ge Dq(x)/2+(C-\alpha)q_0(y)\). The form is integer-valued with rational Gram; doubling its Gram and halving the temperature gives an integral-Gram convention. The height of \(C\) is charged, and its numerical value can be large.

For each flag pair query \(J_i\oplus\pi R\) in this metric at the target \((v_i,1)\). Both \(\pi v_i\in J_i\) and \(\pi\in\pi R\), while the second component is nontrivial. This is exact ramified torsion. The translated coset is \((v_i+J_i)\times(1+\pi R)\); changing the sign of the target gives the same coset. The norm-one words of \(1+\pi R\) are precisely the \(2n\) signed monomials. For each such tag the cross term equals a rotated original probe, and rotations permute \(L\setminus2L\). Hence, after summation over the flag, the full contribution of these tags is
\[
        2n\,e^{-kC}\sum_{x\in L\setminus2L}\exp[-k(Dq(x)-l(x))].
\]

Every other allowed tag has \(h=q_0(y)\ge2\). With \(F_*=D\mu-s(l)\), the choice of \(C\) gives
\[
 Q_l(x,y)-(C+F_*)\ge Dq(x)/2+Ch/4
\]
because \((3C/4-\alpha)h-C-D\mu+s(l)\ge C/2-2\alpha-D\mu>0\). After the leading term is factored out, the total contribution of these unwanted tags is below one. Indeed it is bounded by the product of \(\sum_{x\in L}e^{-kDq(x)/2}<2\) and \(\sum_{h\ge2}3^n e^{nh/2-kCh/4}<1/2\), using integral-grade packing in the source and standard tag lattice. Divide the sum of oracle outputs by \(2n\) and add \(kC\) to its log. The resulting soft minimum still rounds to \(F_*\): the positive residual factor lies between one and \(2\cdot3^N+1\), before the factor-two approximation. All \(N\) calls per probe, including arbitrarily expensive empty-through-the-first-grade cosets, are included in the query count. Their compact log outputs have polynomial bit length, bounded using a written coset representative and the displayed positive lower bound on the form. This is an ordinary same-conductor fixed-rank forward target with a specified torsion class. The construction leaves its unrestricted quasipolynomial evaluation open.

## If the forward routine returns a sample

There is a simpler same-rank target for a sampler. Use just the original flag cosets \(v_i+J_i\), their inherited integralized Gram, and the common inverse temperature \(k=16(N+1)\). Sample one ordinary affine lattice word from each distribution proportional to \(e^{-kq(x)}\). At least one coset contains a global shortest word. In any such coset the probability of drawing a higher-grade word is at most
\[
            3^N\sum_{j\ge1}\exp[-(k-N/2)j].
\]
This follows by dividing the higher-grade mass by a single attained first term and using the same original packing bound. It holds even at binary-large \(\mu\). A sampler with total variation error at most \(1/8\) still returns a true shortest word on the winning call with probability exceeding \(3/4\). Take the cheapest verified original word over all calls; independent repetitions amplify success. No dual frame, knowledge of the winning coset, or small displacement is needed here. The classical front end uses \(N\) calls, with no increase in rank or conductor and exact nonzero ramified-torsion targets. The distributional input is substantial: a Gaussian sampler guaranteed only at wide parameters does not supply this cold affine law.

For a **scalar** evaluator at these same exact torsion targets, the known invariant search-to-value reduction also avoids the extra ring coordinate. To implement one of its integral squared-minimum queries, estimate each affine sum on the ramified flag at \(k=16(N+1)\) to a factor of two and add. The sum over \(L\setminus2L\) lies between \(e^{-k\mu}\) and \(3^N e^{-k\mu}(1+\sum_{j\ge1}e^{-(k-N/2)j})\). Rounding the negative log divided by \(k\) gives the exact minimum, regardless of its numerical size. Apply this to each query of the earlier invariant search-to-value theorem. Its same-field branch uses verified quantum factorization and polynomially many marked value or threshold calls, with rank-one calls optionally padded to the original rank. Its deterministic branch uses at most \(\log_2 n\) value calls down the conductor tower, at ring rank at most \(\max(r,2)\). All its auxiliary bit heights are polynomial in the initial input size. This composition needs the evaluator on the invariant metrics generated by that reduction. The tag construction above instead reads specified linear support values directly. [Invariant search from exact values, including height resets and original-word recovery](../../INVARIANT_SEARCH_TO_VALUE.md)

The **sampling** promise can be narrowed further. In the nested index-two flag, take the deepest module containing an original shortest word. Its next submodule \(J_i\) has strictly larger minimum, so its affine coset satisfies \(\min q(v_i+J_i)<\min_{0\ne x\in J_i}q(x)\). It suffices to sample with the stated accuracy on cosets satisfying this promise. Cap the computation on each other call at the same promised resource budget and retain only outputs that verify as nonzero original words. The good branch ensures a first word with the claimed probability; the caller need not identify that branch. [Strict-winning flag argument](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

A guarantee for a separately specified, arbitrary ramified-torsion target would be stronger. In any affine coset of an integral lattice, write \(\gamma\) for its minimum squared distance to the origin. Less than \(\gamma+j+1\) contains at most \(m_j^N\) coset points, for the even integer \(m_j=2(\lfloor\sqrt{j+1}\rfloor+1)\). Two distinct points congruent modulo \(m_jJ_i\) would have a coset midpoint of cost below \(\gamma\), by the parallelogram identity and unit separation. Thus when the affine grades are integral, even a single arbitrary-coset factor-two evaluator at \(k=16(N+1)\) gives \(\gamma\) by rounding the negative log divided by \(k\): the scaled mass is between one and \(\sum_{j\ge0}(4\sqrt{j+1})^N e^{-kj}<2\cdot4^N\). The existing rank-two reduction makes this individual affine minimum NP-hard, and its hard instances have a cheaper homogeneous partner. It supplies no hardness implication for the strict-winning sampler or the comparisons on the original source. [Rank-two reduction and its homogeneous partner](RAMIFIED_AFFINE_CVP_COMPLEXITY.md)

Even an unconditional comparison of two nonzero torsion classes of *one* index-four kernel can encode this individual affine problem. In the cited rank-two construction let \(K_0=\pi L\), \(v=b_2\), \(H_0=K_0+\mathbb Z v\), and let \(B\) be its integral threshold. The minimum \(g_*\) on \(v+K_0\) is \(B\) in YES instances and at least \(B+16\) in NO instances. Use \(T=H_0\oplus R\), \(K=K_0\oplus\pi R\), with squared metric \(q_X+(B+4)q_0\) on the added coordinate. These are marked modules, \(T/K=\mathbb F_2^2\), and the two nonzero classes labeled \(10,01\) have respective minima \(g_*\) and \(B+4\). At \(k=16(\dim T+1)\) the preceding single-coset bound implies that their Gaussian mass ratio favors opposite labels by more than \(e^{6\dim T}\) in the two cases. Both targets have the same kernel and differ only by the residue label. Yet \(K\) contains the original cheaper horizontal vector, so comparisons elsewhere can be arbitrary for retention of a parent shortest word on these instances. The promise that a comparison is needed only when one class contains a parent first word makes a genuine difference. [Affine reduction used here](RAMIFIED_AFFINE_CVP_COMPLEXITY.md) · [Underlying principal-ideal CVP theorem](https://arxiv.org/abs/2608.23828) · [Parity-based search](SHORTEST_WORD_FROM_TWO_PARITY_BITS_OF_A_CENTERED_GAUSSIAN.md)
