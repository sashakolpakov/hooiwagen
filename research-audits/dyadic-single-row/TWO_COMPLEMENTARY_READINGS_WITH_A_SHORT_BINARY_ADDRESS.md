# Two complementary readings with a short binary address

Let \(n\ge4\) be dyadic, \(L\) any projective marked lattice of rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\), \(J\) its mark and \(q\) any positive rational mark-invariant squared metric. Choose a power of two \(2\le m\le n\) and write \(d=n/m\). There are two explicit integral readings \(a=P(J)x,b=Q(J)x\) with a common binary residue drawn from at most \(2^{rd}\) labels. They satisfy the exact physical identities
\[
 q(a)+q(b)=2m q(x),\qquad
 x=\frac{P(J)^*a+Q(J)^*b}{2m}.
\]
Thus \(d=O(\log^2 n)\) gives a deterministic quasipolynomial list of **all possible common residues** at fixed marked rank. This trades a growing squared-length factor for shortening the address. At the original near-\(2\mu\) pair budget the common binary address can retain nearly the full ordinary dimension. [Odd shifts with small physical correlation](ODD_ROTATIONS_WITH_SMALL_PHYSICAL_CORRELATION.md)

A separate construction uses one arm and its own rotation, retains the same address count, and attains the sharp individual cap. [Single-arm difference reader](ONE_ARM_DIFFERENCES_AT_A_SHORT_BINARY_ADDRESS.md)

## Complementary polynomials and the code modulo two

Start with \(P_0=Q_0=1\). At stage \(i\) put \(P_{i+1}=P_i+X^{2^i d}Q_i\), \(Q_{i+1}=P_i-X^{2^i d}Q_i\), stopping after \(\log_2 m\) stages. This is the Rudin–Shapiro complementary pair evaluated at \(X^d\). Since \(J\) is orthogonal, each stage doubles the sum of the two squared norms. The adjoint identity follows by polarization. All computations and the list of generators for their binary images have polynomial original bit complexity. Previous complementary-row methods treat supplied graph readings with their actual image and kernel ideals. [Complementary recursion](https://www.math.umd.edu/~jjb/benedetto_sugar-moore_2009.pdf#page=3) · [Full-field complementary rows](THIN_GAUSSIAN_READINGS_AT_THE_FIRST_MINIMUM.md#supplied-full-field-rows-with-constant-squared-length)

Modulo two both final polynomials are
\[
     S=1+X^d+\cdots+X^{(m-1)d}=(1+X)^{n-d}
                \quad\text{in }\mathbb F_2[X]/((1+X)^n).
\]
Their image on \(L/2L\) has exact binary dimension \(rd\), by freeness at the unique prime over two. It can be generated in the original basis by binary elimination on the columns of \(S(J)\). At a word of positive valuation the actual set can be smaller, including the zero label.

There is a matching physical cost in the coefficient metric for any scalar multiplier whose mod-two image has positive dimension at most \(d\) on \(R\). Its degree-below-\(n\) residue belongs to \(S(R/2R)\). These are repetitions of \(m\) consecutive copies of a length-\(d\) block, because reduction of the other factor modulo \(X^d+1\) suffices. Any nonzero word of the code has Hamming weight at least \(m\). Thus the sum of the squared coefficients of any such multiplier is at least \(m\). Two multipliers with the same nonzero residue of this kind cost at least \(2m\) on the unit input, and the complementary pair attains equality identically in the metric-transfer identity. This lower bound concerns integral scalar readings with a nonzero residue map. It does not apply to a classifier choosing a separate nonlinear subset of source words. [Earlier repeated-block valuation bound](SHORTEST_VALUATION_LAYERS.md#sharpness-in-the-ordinary-coefficient-metric)

## Exact optimization with the inverse congruence

Allow arbitrary \(a,b\in L\) with equal binary residue and require only that \(y=(P^*a+Q^*b)/(2m)\) be a nonzero word of \(L\). Restricting their common address to the computed list is also permitted. The minimum of \(q(a)+q(b)\) is exactly \(2m\mu(L)\). In fact \(A=(P,Q)^t\) satisfies \(A^*A=2m\,\mathrm{Id}\), so \(q(a)+q(b)=2m q(y)+\|(a,b)-Ay\|^2\). Conversely \(Ax\) is feasible for every nonzero \(x\in L\). Consequently every minimizing pair recovers a true original first by the displayed left inverse. The stated equality costs and reconstruction use no random readout or unknown phase.

On the full binary-equality lattice \(\Omega\) the inverse congruence is an additional restriction. Write \(b=a+2z\) and let \(P_-,Q_-\) be the penultimate pair. The numerator after dividing by two ranges over \(P_-^*L+Q^*L\). Its coefficient ideal is \((1-\zeta)^{n/2-d}R\). Away from two, a common divisor of \(P_-,Q\) would divide \(Q_-\) and then \(P_-\bar P_-+Q_-\bar Q_-=m\). At two the valuations are \(n/2-d\) and \(n-d\), as their binary supports are the repetitions of lengths \(m/2\) and \(m\) respectively. Conjugation preserves the ideal. The exact index of inverse integrality in \(\Omega\) is therefore
\[
                   m^{nr}/2^{r(n/2-d)} .
\]
This index refers to \(\Omega\) before restricting its common label. HNF can impose it without enumerating that number. On the resulting integral lattice the orthogonal projection \(A(A^*A)^{-1}A^*\) has image precisely \(AL\) and is integral. This exhibits the original optimization as a scaled summand even after the affordable binary addresses have been listed.

## A known zero address for arbitrary lower inputs

Take any lower lattice \(L_0\) over \(R_0=\mathbb Z[\eta]\) of degree \(n_0\), with its invariant metric. Choose dyadic \(d,e\) with \(e\ge8d\), extend via \(\zeta^e=\eta\), set \(n=en_0\) and give \(M=L_0\otimes_{R_0} R\) the orthogonal coefficient-packet metric. It has the orthogonal decomposition \(\sum_{i<e}\zeta^i L_0\), and the cyclic packet shift with wrap by \(\eta\) is an isometry. Set \(T=(1-\zeta^d)^{-1}M\). This integral-module construction has polynomial original bit cost when \(e\) is polynomial in the original dimension. For integral lower Grams, an overall factor four gives integral upper Gram, because \(2T\subseteq M\).

For \(y\in T\), packet classes modulo \(L_0\) are constant along each step-\(d\) chain, with the wrap twisted by \(\eta\). Each belongs to \((1-\eta)^{-1}L_0/L_0\). A nonzero chain class requires \(e/d\) nonzero packets of squared cost at least \(\mu(L_0)/4\), since multiplication by \(1-\eta\) has operator norm at most two. Thus all firsts of \(T\) are integral packets and are precisely the singleton lower firsts, up to upper rotation. Every such word belongs to \((1-\zeta^d)T= M\), of valuation at least \(d\). Its two complementary readings both belong to \(2T\), and their common residue is **known to be zero on every first**, without solving the lower instance. The exact minimum and an attaining pair with the inverse congruence still recover a lower first word. This is an all-input reduction for unrestricted weighted lower lattices, with fixed module rank. It isolates the optimization remaining after even a guaranteed label has been supplied.

## Number of actual words in the winning address

There is an unconditional lower bound at the precise closed individual cap, even when the correct common label has already been supplied. Fix any first word \(x\), and consider the \(2^m\) sign sums
\[
                    y_\epsilon=\sum_{i=0}^{m-1}\epsilon_i J^{id}x.
\]
They are distinct by the degree-\(m\) minimal polynomial of \(\zeta^d\) and torsion freeness, and they all have the same binary label as \(Px,Qx\). At least \(2^m/324\) of them satisfy \(q(y_\epsilon)\le m\mu\).

To see this, write \(Z=q(y_\epsilon)-m\mu\) for independent uniform signs. It is a mean-zero homogeneous quadratic polynomial in those signs. If it vanishes identically the claim follows immediately. Otherwise \(\|Z\|_4\le3\|Z\|_2\). For a direct proof of this last estimate write an arbitrary multilinear polynomial as \(A+\epsilon_m B\). Expansion and Cauchy–Schwarz give \(\|A+\epsilon_m B\|_4^2\le\|A\|_4^2+3\|B\|_4^2\). Inducting on the signs bounds the squared fourth norm by the sum of squared Walsh coefficients with weight \(3^{|S|}\), which is \(9\|Z\|_2^2\) in degree two. Interpolation now gives \(\mathbb E|Z|\ge\|Z\|_2/9\). Since the positive and negative parts have equal means, Cauchy–Schwarz gives \(\Pr(Z\le0)\ge1/324\).

For \(d=O(\log^2 n)\) and \(m=n/d\), explicit listing of all words in the true label up to \(m\mu\) alone requires \(\exp(\Omega(n/\log^2 n))\) outputs. It already exceeds the intended time before testing which pairs pass the joint inverse condition. The calculation applies to every original marked lattice, including canonical high-minimum examples. It only charges algorithms required to list the candidates individually.

Individual root normalization preserves this multiplicity in one actual slice and one actual binary class. Each sign polynomial has exact valuation \(n-d\), and two such polynomials differ by a multiple of two. After division by their common valuation and the valuation of \(x\), the primitive words therefore agree modulo \(\pi^d L\). Their pivot choices agree and their normalizing root exponents agree modulo \(d\), since the prescribed bits at powers strictly below \(d\) agree throughout the shared rotations. Any remaining rotation by \(J^d\) fixes the common binary class, as \((1-J^d)S(J)=0\bmod 2\). A root taking one sign sum to another belongs to \(\mathbb Q(\zeta^d)\) by canceling the nonzero \(x\), so there are at most \(2m\) sign sums per root orbit. Hence the normalized affine slice containing the normalized \(Px,Qx\) still contains at least \(2^m/(648m)\) distinct words through \(m\mu\) in that same binary class. Separate normalizing rotations need not preserve the joint inverse equation literally. When checking two returned representatives, all original rotation pairs can be restored in polynomially many trials. [Affine normalization](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md)

### Integral coordinates after imposing the code

There is a more precise description when the common label is required to lie in the displayed code. For the complementary column \(A=(P,Q)^t\), set \(B=(-\bar Q,\bar P)^t\). These are orthogonal columns, with the same squared metric factor \(2m\). Every pair obeying inverse integrality has a unique decomposition \(Ay+Bt\) over the ambient rational module, with \(y\in L\). Away from two the generators \(\bar P,\bar Q\) are coprime, so \(Bt\in L^2\) implies \(t\in L\) locally there. At two the preimage of the binary code in either lane is precisely \(\pi^{n-d}L\), since it contains \(2L\). Therefore \(\bar Q t=Py-a\) is in \(\pi^{n-d}L\) locally and \(v_\pi(Q)=n-d\) gives \(t\in L\) there as well. Conversely, every \(y,t\in L\) gives an integral pair in the code. Indeed \(P,Q,\bar P,\bar Q\) all reduce to \(S\), since the subgroup of multiples of \(d\) modulo \(n\) is closed under negation.

Thus the joint lattice is exactly \(AL\perp BL\), and its pairs have common residue \(S(y+t)\) and grade \(2m(q(y)+q(t))\). Its inverse-integrality index *inside the code-restricted ambient lattice* is \(m^{nr}/2^{r(n-d)}\). To check, the two-column transformation has determinant \(2m\), giving index \((2m)^{nr}\) in \(L^2\), whereas imposing equality and code membership on the two binary residues has index \(2^{r(2n-d)}\).

This also provides an exact optimization with no enumeration of the long sign sums. For each \(u\in L/\pi^dL\) compute its least grade \(\lambda(u)\), including zero at \(u=0\), by affine closest-vector optimization on \(\pi^d L\). Compute \(\mu(\pi^dL)\) separately. Multiplication by \(S\) identifies these classes with the common labels. For a nonzero address with preimage \(w\), the least pair grade divided by \(2m\) is \(\min_{u+v=w}(\lambda(u)+\lambda(v))\). Interchanging the two coordinates makes \(y\ne0\) when necessary. At address zero the answer divided by \(2m\) is \(\min(\mu(\pi^dL),2\min_{u\ne0}\lambda(u))\). These formulas price all sums given the \(2^{rd}-1\) nonzero affine calls and one homogeneous call. Their unrestricted physical cost remains a separate part of the problem.

### Reading a first from one difference

For \(m\ge4\) one may dispense with the inverse congruence if a close pair in the physical ball can be found. In the sign cube above, flipping bit \(i\) gives \(\epsilon^{(i)}\) with
\[
           \sum_i Z(\epsilon^{(i)})=(m-4)Z(\epsilon).
\]
Each quadratic monomial changes sign at its two indices, proving the identity. Every vertex through the \(m\mu\) cap consequently has at least one single-flip neighbor through the same cap. Their half-difference is exactly \(\pm J^{id}x\). Thus at least \(2^m/648\) unordered edges in the correct binary class attain a first word by subtraction. Conversely any two distinct words in a single binary class have half-difference a nonzero lattice word. The least nonzero half-difference grade in these affordable lists, minimized over the enumerated labels, is exactly \(\mu\). This removes parity conditions beyond that single common label from the *closest-pair* version of the readout.

In a normalized slice the two vertices may use different rotations, but their exponents agree modulo \(d\). Restoring their relative rotation takes at most \(2m\) trials. If distinct representatives are required, an edge folds into a single root orbit only if \((1-\zeta^{kd})F_\epsilon=\pm2\zeta^{id}\) for some nonidentity lower root and some flip index, by torsion freeness. Each such equation determines the polynomial as a field element and hence determines all its signs. There are at most \(4m^2\) such directed choices including the signs. For sufficiently large \(m\) an edge between distinct normalized representatives therefore survives. Pricing a closest pair inside an implicitly specified large list remains the acquisition needed here.

The single-flip assertion is about the particular common class of \(Px,Qx\) and even its common normalized slice, which can exclude zero. Merely allowing every pair in the zero class already admits \(0,2x\) once \(m\ge4\). That elementary pair carries the original shortest-word search unchanged.

On the high-minimum window ideals having \(O(n)\) first words, two independent uniform draws among the affordable words of the correct normalized class have success probability \(O(n^2m/2^m)\) even if *all* \(2n\) possible relative rotations are tried. Indeed, for fixed first draw \(a\) and rotation \(\rho\), the equation \((a-\rho b)/2=w\) determines \(b\) for each original first \(w\). Divide this numerator bound by the normalized cardinality above. A sampler with pointwise density at most a factor \(D\) times uniform for its second draw, even conditional on the first, pays at most a factor \(D\) in the probability bound. This distinguishes the existence of exponentially many useful edges from the probability of obtaining both endpoints when sampling this individual cap. [High-minimum windows](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md) · [An effective conditional law on the smaller mixed stratum](TWO_CONDITIONAL_DIFFERENCES_ON_GUARDED_CANONICAL_IDEALS.md)

### A polynomial bank at the sharp individual cap

No sign pattern of an unknown word needs to be specified in order to get a simultaneous individual cap. For \(m\ge4\), take the \(m\) rows \(\epsilon_s\) of the order-\(m\) Walsh–Hadamard matrix, and for each row take all \(m\) patterns differing in a single position. Form the \(m^2\) ordered pairs of polynomials \((F_s,G_{s,i})\) with
\[
       F_s=\sum_{j<m}\epsilon_{sj}X^{jd},\qquad
       G_{s,i}=F_s-2\epsilon_{si}X^{id}.
\]
Orthogonality of the sign columns gives the average identity \(m^{-1}\sum_s q(F_sx)=m q(x)\) for every \(x\). Choose a row of no greater cost than its average. The single-flip identity supplies a neighbor of cost at most \(m q(x)\) as well. These two arms occupy the compressed binary address of \(Sx\), and their half-difference recovers \(\pm J^{id}x\). Each of the \(m^2\) maps is known from the mark. Each rational graph and its integral lattice constraints can be constructed by integer linear equations in polynomial written-bit time. One of these public graph choices therefore realizes an original first with **both** arms in the optimal individual cap \(m\mu\). On the coefficient unit all signs have grade exactly \(m\), giving sharpness.

In fact \(F_s\) factors into \(\prod_{j<\log_2m}(1\pm X^{2^jd})\). Each factor at \(\zeta\) is supported only at the dyadic prime and has the same valuation for either sign. Thus \(F_sR=\pi^{n-d}R\) for all these Walsh choices. A supplied qualifying arm can be tried under all these actual field inverses with original membership and metric checks. The proof of the sharp cap concerns the image of a minimizing word; other affordable arms in the same address need not yield a first under any listed inverse.

For the cap alone just \(2m\) graph choices suffice. Take \(F\) to be one of the two complementary polynomials above, and \(G_i\) its flip at each position. At least one of \(P,Q\) has grade at most \(m q(x)\), and the same flip argument applies. The Walsh version additionally makes every first-lane ideal exactly \(\pi^{n-d}R\).

A single fixed Littlewood filter on these positions cannot uniformly attain this arm bound at all shortest words when \(m\ge4\). In the degree-\(m\) field generated by \(\zeta^d\), every such filter has valuation \(m-1\). Hence its squared absolute profile has valuation \(2(m-1)\), whereas the rational integer \(m\) has valuation \(m\log_2 m\). The profile is nonconstant and has normalized trace \(m\). On \(R\) give the coefficient metric the invariant positive weight \(h=1+\epsilon(F\bar F-m)\), for a sufficiently small positive rational \(\epsilon\). The first shell still consists of the roots, by the unperturbed next grade of two. But \(q_h(F)-m q_h(1)=\epsilon\operatorname{av}((F\bar F-m)^2)>0\), and rotation gives the same excess on every first. The choice between the public filters is therefore genuine.
