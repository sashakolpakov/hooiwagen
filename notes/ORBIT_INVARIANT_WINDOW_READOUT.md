# Recovering physical scalar orbits from moments at a prime over three

At a primitive denominator, positive monomials of degree at most six distinguish all scalar rotations in the same local ring. This holds at every precision. Four of the factors already suffice to recover the projective slope when an input window contains one complete orbit. Several orbits can be recovered by a bounded number of higher moments. The required queries are ordinary polynomial marks on additive physical coordinates. Their price includes the join defining the window.

## Local setting

Let \(F=\mathbb Q(\eta)\), where \(N=2m\) is the order of \(\eta\) and \(m\ge4\) is a power of two. Fix either prime \(\mathfrak q\) over three and put \(A_t=O_F/\mathfrak q^t\). Write \(k=\mathbb F_{3^{m/2}}\) for its residue field. The decomposition group is
\[
 H=\langle 3\rangle=\{a\bmod N:a\equiv1,3\pmod8\}.
\]
Indeed \(3^2=9\) generates the units congruent to one modulo eight, since \(v_2(9^{2^j}-1)=j+3\) by repeated squaring. For \(N=8\) that subgroup is trivial. The Frobenius at the unramified prime over three acts on the roots of unity by cubing. Consequently each \(\sigma_a:\eta\mapsto\eta^a\), \(a\in H\), acts as an additive ring automorphism of \(A_t\), including above the first residue digit. A local basis of a lattice module gives coordinates \((u_1,\ldots,v,\ldots,u_r)\) in this ring. The scalar rotation by \(\eta^j\) multiplies every coordinate by \(\eta^j\). [Local bases, primitive denominators and the tower](PROJECTIVE_WINDOW_DESCENT.md)

In particular \(-7\in H\). Write \(v_a=\sigma_a(v)\) and form
\[
 D(v)=v\,v_3^2v_{-7},\qquad C(u,v)=u\,v_3^2v_{-7}.
\]
Their rotation weights are zero since \(1+3+3-7=0\). If \(v\) is a unit, every displayed conjugate is a unit. Over a full scalar orbit these sums are \(N D(v)\) and \(N C(u,v)\), so their ratio in \(A_t\) is \(u/v\). Both \(N\) and \(D(v)\) are invertible. This still returns the common slope from several orbits sharing that slope whenever the denominator sum is a unit.

## An explicit separating family of degree six

Label a formal coordinate by each residue \(a\in H\), and give it additive rotation weight \(a\bmod N\). Use the following equal-weight relations, with all indices reduced modulo \(N\):
\[
 e_a+e_9=e_{a+8}+e_1\quad(a\in H),\qquad e_3=3e_1,\qquad e_9=3e_3 .
\]
Turn each side into a monomial in the \(v_a\). For each pair multiply both monomials by the same positive monomial of complementary weight, and retain both resulting features. In the two-versus-two relations the complementary weight is \(2,4,6\bmod8\). It is the sum of two members of \(H\) by starting from \(1+1,1+3,3+3\), respectively, and adjusting one summand by a multiple of eight. For the one-versus-three relations the complementary weight is \(5\) or \(7\bmod8\). Use \(1+1+3\) or \(1+3+3\) and make the same adjustment. Thus at most \(2(|H|+2)\) invariant features are needed, all positive monomials of degree at most six. Duplicates can be removed. Smaller field degrees can be priced directly.

Suppose two unit denominators give equal feature vectors. All factors are units, so taking ratios recovers the displayed relations on their quotient \(z\) and its conjugates. In additive presentation notation set \(b=e_9-e_1\). The relations give \(e_{a+8}=e_a+b\), \(e_3=3e_1\), and \(b=8e_1\). Stepping \(N/8\) times around the residue class of 1 gives \(Ne_1=0\). Hence \(z^N=1\). The reduction of \(\eta\) has order \(N\), since reduction at three is injective on this group of order prime to three. The polynomial \(Z^N-1\) has no other roots modulo the residue field, and each of these simple roots lifts uniquely to \(A_t\). The two denominators therefore differ by a scalar rotation. Conversely every feature is invariant by its weight. Adding \(D(v)\) and \(C(u_i,v)\) for the other coordinates separates the entire local vector up to that same rotation.

There is a constructive inverse. The ratio of each pair of its two *measured* features gives
\[
 r_a=\frac{v_a v_9}{v_{a+8}v_1},\qquad
 r_1'=\frac{v_3}{v_1^3},\qquad r_2'=\frac{v_9}{v_3^3}.
\]
In these formulas the subscript 1 on \(v_1\) is the identity automorphism. Multiply \(r_a\) over the \(N/8\) members \(a\equiv1\pmod8\). The cyclic factors telescope and \(v_9/v_1=r_2'(r_1')^3v_1^8\), giving
\[
 v_1^N=\frac{\prod_{a\equiv1\ (8)}r_a}{(r_2'(r_1')^3)^{N/8}} .
\]
Factor this one degree-\(N\) polynomial over \(k\) and lift its simple roots by Newton iteration. This costs expected polynomial bit time in the written input, \(N\) and \(t\). The small replay tries all eight residue units in its degree-two residue field instead. Recover each \(u_i\) by multiplying the recovered \(v\) by \(C(u_i,v)/D(v)\). No representative orientation was supplied.

For a fixed-rank module \(L\) carrying the rotation-compatible metric, \(\mathfrak q=(1\pm\sqrt{-2})\) acts as a similarity of squared scale three. If \(3^t\mu(L)>4B\), two distinct words through the cap \(B\) cannot have the same full local vector. Apply this to a word and each rotation of the other word to lift orbit separation to the original metric. For efficient physical decoding one can use the stronger \(3^t\mu(L)>9 D_0 B\) with \(D_0\) the rational dimension. Every rank-\(j\) sublattice has root covolume at least \(\sqrt{\mu(L)/j}\) by the elementary Hermite bound. Hence the minimum root covolume of \(\mathfrak q^t L\) exceeds \(3\sqrt B\). The fixed-rank bounded-distance theorem at approximation three can decode each named class containing a point through the cap. Always verify the returned original word. An input approximation lower bound on \(\mu(L)\) suffices to set the precision. If only a projective continuation is wanted, feed the recovered slopes directly to the named tower children. [Local tower and its costs](PROJECTIVE_WINDOW_DESCENT.md) · [Fixed-rank bounded-distance theorem](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

## Several orbits and finite precision

Here is a sufficient pricing condition with no prespecified separator, phase or residue value. Suppose the complete rotation-stable window gives one record per physical word and contains at most \(s\) nonzero physical scalar orbits. The same argument permits at most \(s\) distinct full-precision unit orbit representatives at the chosen pivot with repeated copies of each representative, provided the multiplicity of each orbit is prime to three and every orientation has that same multiplicity. Give all local separating features, including the coordinates' quartics, the name \(W(x)\). Choose \(t\) at which the distinct unit orbits are separated. The injectivity condition above is one way to guarantee this. Try all denominator coordinates if the unit pivot is unknown. Shortest words are primitive at \(\mathfrak q\) by division by its similarity generator.

Set \(t_0=t+\lceil\log_{|k|}(8s^2)\rceil+1\), \(V=s(s-1)t_0\), \(h=t+V+1\), and \(T=V+sh+2\). Use a common input basis lifted to precision \(T\). Take a random \(A_T\)-linear combination \(Z(x)\) of the entries of \(W(x)\). This is still an ordinary polynomial of degree at most six. A difference vector between two unit orbits has some coordinate of valuation \(d<t\). Conditional on the other random coefficients their collision modulo \(3^{t_0}\) has probability at most \(|k|^{-(t_0-d)}\). Thus with probability greater than \(7/8\) all their scalar values \(z_j\) are distinct modulo \(3^{t_0}\). The powers of 3 here denote the local maximal-ideal filtration.

Compute the following sums in \(A_T\):
\[
 m_i=\sum_x D(v(x))^T Z(x)^i\quad(0\le i<2s),\qquad
 m_{i,W_l}=\sum_x W_l(x)D(v(x))^T Z(x)^i\quad(0\le i<s).
\]
The weight kills every nonunit denominator at precision \(T\) without a residue-zero gate in the input transfer. At the unit orbits the aggregate weights \(w_j\) are units. Each unmarked moment is \(\sum_j w_j z_j^i\). If there are \(d\) unit orbits and the separator succeeded, the leading \(d\)-square Hankel determinant is the squared Vandermonde determinant times \(\prod_j w_j\), of valuation at most \(V\). Larger determinants vanish. Take the largest size with a nonzero leading determinant, or report no unit readings on this trial if all vanish. By the adjugate formula the monic recurrence polynomial \(\prod_j(Z-z_j)\) is determined through precision at least \(T-V\). This argument uses no division by an orbit count divisible by three.

Recover the roots modulo \(3^h\) by successive finite-field factorizations. At a prefix \(a\bmod 3^e\) substitute \(Z=a+3^e Y\) and divide out the common coefficient valuation. For the true split polynomial that valuation is \(\sum_j\min(v_3(a-z_j),e)\le se\), by multiplicativity of polynomial content over a valuation ring. The roots of the normalized reduction are exactly the next digits of true roots in this prefix. As \(T-V>sh\), discarded precision cannot alter them. At any level at most \(s\) prefixes are occupied. Solve the resulting Vandermonde systems on the roots for the \(w_j\) and \(w_jW_l(x_j)\), using the first \(d\) moments of each kind. Their determinant valuations are at most \(V\), and the roots and moments are known beyond \(t+V\) digits. Division by the recovered units gives every feature through precision \(t\). Apply the constructive inverse above. A trial that fails a rank or root budget can be discarded, and every returned physical candidate is checked.

The needed marks have degree at most \(4T+12s+6\). For fixed module rank and polylogarithmic \(s,t\) this degree is polylogarithmic. If the input supplies an additive-digit transfer with an affordable number of states and original joins, augment each state by sums of monomials through this degree in the local additive coordinates. Translation by a known digit updates them by the binomial formula. The automorphisms are base-linear, and local ring multiplication is bilinear in an explicit integral basis. At most \((2+D_0)^{O(T+s)}\) scalar components per state are needed at fixed module rank. The bit length for modular arithmetic is polynomial in \(D_0,T\). This is also a sufficient condition when an independent exact polynomial-moment backend prices just the displayed aggregates. A high numerical grade or a large compatible-key table still needs its own price. The small-orbit condition alone does not implement any of these transfers.

Once the recovered slopes are available, a uniform index in the list gives an initial state with probability at least \(1/s\) of choosing a specified covered orbit's slope, conditional on a successful separator and a correct pivot. Trying all pivots and verifying their named children is an alternative. The window can be an input-priced superset if its recovered choices are verified on the original problem. Neither a supply of such a window nor the cost of its full physical contraction has been bounded on arbitrary inputs.

## Pricing the same marks on a dual Gaussian

The subgroup \(H\) is a CM type, since \(H\) and \(-H\) partition all embeddings. A local linear readout on the projective module \(L\) lifts to an \(O_F\)-linear map into \(O_F\): apply the defining lifting property to the surjection \(O_F\to A_T\). A lift may be found by solving the integer linear equations for an integral linear map intertwining the scalar action and the prescribed congruences. Use these global lifts when making an archimedean mark. Every positive feature above is holomorphic on the complex vector space belonging to this CM type. Indeed its \(b\)-embedding for \(b\in H\) only involves the coordinate embeddings \(ba\in H\). Each homogeneous part \(P\) of degree \(d\) is therefore harmonic for the original scalar-compatible Hermitian metric. This remains true for products and powers of the positive features. The integral lift of a random separator coefficient may be chosen once and used in each homogeneous part.

Identify dual vectors by this real metric, let \(D_0\) be the real dimension, and measure covolume in its Lebesgue measure. With Fourier kernel \(e^{-2\pi i\langle x,y\rangle}\) one obtains
\[
 \sum_{x\in L}P(x)e^{-\pi\|x\|^2/s_0^2}
 =\frac{(-i)^d s_0^{D_0+2d}}{\operatorname{covol}(L)}
       \sum_{y\in L^*}P(y)e^{-\pi s_0^2\|y\|^2}.
\]
Apply the formula embedding by embedding. For a direct derivation differentiate the Fourier transform of the Gaussian with the polynomial differential operator corresponding to \(P\). All lower-order terms contract two indices of \(P\) with the metric and vanish by harmonicity. Poisson summation then gives the displayed identity. In particular the transformed monomial vanishes at the origin for \(d>0\).

This supplies a certificate for an original grade if the *omitted dual contributions* have a sufficient absolute bound. For integral squared energies put \(\rho=e^{-\pi/s_0^2}\). Subtract any already priced lower grades. Given a bound on each integral-basis coefficient \(|P(x)|_{\rm coeff}\le C(1+\|x\|)^d\) and a lower bound \(\lambda_0>0\) on the nonzero physical length, an upper bound on the higher-grade error after dividing by \(\rho^B\) is
\[
 C\sum_{g>B}(1+2\sqrt g/\lambda_0)^{D_0}(1+\sqrt g)^d\rho^{g-B}.
\]
It follows from packing balls of radius \(\lambda_0/2\). Choose \(s_0\) to put this below \(1/4\). On the dual, allow an analytically priced sublattice and compute a certified residual sum through a radius \(R\). A tail bound follows, for example, by the same packing estimate in integer radial shells multiplied by the embedding bound for \(P\) and the Gaussian decay. Include the displayed Poisson prefactor and the conversion from embedding coordinates to the chosen integral basis. If the combined dual and numerical error per coefficient is below \(\rho^B/4\), rounding recovers the exact marked grade. Charge the precision, tail bound and cost of actually finding or aggregating the residual points. Resolving the factor \(\rho^B\) can require a number of bits depending on the numerical scaled energy.

For the native dual \(P^*=\mathbb Z^n+\mathbb Z a/p\) in coefficient coordinates, the \(\mathbb Z^n\) part of a Gaussian polynomial sum is a product of one-dimensional theta moments after monomial expansion. For the even/odd numerator \(u(\sigma_3v)^2\sigma_{-7}v\) with \(u\) the even and \(v\) the odd block, the complete \(\mathbb Z^n\) contribution vanishes by sign reversal on the even block. These simplifications remove that full sublattice from the relevant residual calculation. Bounds for the remaining cosets and for the absolute precision still enter the price. The finite replay below computes the grades by transfer.

## Independent finite checks

At \(N=16,t=2\) the replay uses \(A_2=(\mathbb Z/9)[Y]/(Y^4+4Y^2-1)\). Its six distinct catalog features have degree at most six. On all 6,480 units they give exactly 405 fibers, each of size 16. Restricting to the degree-at-most-four subcatalog in this construction gives 135 fibers of size 48. This comparison concerns the tested subcatalog. [Executable invariant and moment checks](../code/experiments/orbit_invariant_window_readout.py)

On the native input \((n,p,\omega)=(8,881,767)\) the replay tries all grade splits and both denominators using the original prime. It constructs 321 occupied single-child grade-residue bins from 625 candidate four-digit words. Each bin stores a count and five scalar moment sums. At cap eight, 863 unmarked compatible-bin probes identify the first positive grade, seven. Splits \((3,4)\) and \((4,3)\) each contain eight words, exactly one full rotation orbit under \(\eta=X^2\). The 112 marked compatible-bin probes recover all 16 full local records at precision four. Unit root lifting here requires only residue-field trials and Newton steps. A second traversal of the 625 possible four-digit words decodes the selected local keys in the physical metric. The independent enumeration of all 390,625 original tuples confirms exactly these 16 minima and no lower word. Directly retaining physical representatives in these small tables would also be affordable. This part tests the constructive local inverse and physical acquisition using scalar sums. [Native replay](../code/experiments/orbit_invariant_window_readout.py)


A further pass uses one chart across the whole grade, with fixed \(u=a,v=a+b\) for the even and odd physical blocks. It acquires both unknown slopes at once. At order eight, \(\sigma_{-7}\) is the identity. Read the four homogeneous moments \(\sum C(u,v)^iD(v)^{3-i}\) for \(0\le i\le3\). Their integrands are \(a^i(a+b)^{6-i}(\sigma_3(a)+\sigma_3(b))^6\). Expanding these products gives 49 single-child monomial marks. Their actual opposite-native-residue contraction across all grade splits took 297 bin probes and 2,464 product terms. The two-square Hankel determinant was a unit, so one quadratic recurrence and two simple residue roots lifted uniquely to precision four. The selected slopes had coordinates \((33,15)\) and \((61,57)\) modulo 81. Every original minimum had one of these two slopes. This run exercises two-orbit moment recovery with distinct reductions. The general higher-valuation interpolation and its larger precision budget are proved above.
