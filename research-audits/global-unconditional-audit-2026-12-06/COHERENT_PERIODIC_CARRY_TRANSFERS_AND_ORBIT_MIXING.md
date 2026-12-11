# Coherent periodic carry transfers on the all-input cyclic cube

Analytical note, 11 December 2026. No mathematical programs, numerical experiments, tests or builds were used.

## 1. The exact finite input and objective

Let q>1 be odd, n>=2 dyadic, N=rn, and let t,a_1,...,a_r be units modulo q with t^n=-1. The written cyclic cube is

    V=Z^N+Z u/q,       u_(j,i)=a_j t^i mod q.

The cited same-rank compiler produces this input, with an original-word inverse, from every fixed-rank marked Gram. Its minimum is strictly below the integer-axis grade, so selecting a nonzero label of minimum centered length suffices for original exact SVP. The compiler itself is not an optimizer.

Write [z]_q in [-(q-1)/2,(q-1)/2], and define integer functions

    h_q(k)=[k]_q^2,
    w(k)=sum_(j<=r) h_q(a_j k),
    C(k)=sum_(i=0)^(n-1) w(t^i k),
    E(k)=C(k)/q^2.                                         (1)

The cost C(k) and its centered physical word are computed exactly with O(N) modular multiplications and polynomial bit arithmetic. This works coherently by reversible evaluation and uncomputation. For k!=0 the original inverse and energy checks are also available at polynomial bit cost.

Put Omega=(Z/q)\{0}, M=q-1. Every t-orbit on Omega has length exactly 2n. At any prime p dividing q, the order of t modulo p is 2n: its order divides 2n, is a power of two, and does not divide n because t^n=-1 in odd characteristic. If t^j k=k, reduce modulo a prime dividing q/gcd(q,k) to obtain 2n|j. This covers nonunit labels too. Thus

    Omega=disjoint union of L=(q-1)/(2n) orbits,
    C(tk)=C(k),       w(-k)=w(k).                           (2)

Neither the proof nor the algorithms below require factoring q. Unit amplitudes are the setting of the written periodic-carry notes; the universal compiler's separate unit-amplitude step is charged before this analysis.

## 2. An unconditional fast-forwarded signed transfer

Consider the actual unitary

    U_theta |k> = exp(i theta w(k)) |t k>.                  (3)

Its weights are source-derived and computed from the original taps. A rational theta/pi can be implemented with a prescribed error by binary phase arithmetic; all errors and scratch registers can be charged in operator norm. It is not a transfer table with q entries.

For any nonnegative integer m in binary,

    U_theta^m |k>
      =exp(i theta sum_(j<m) w(t^j k)) |t^m k>.             (4)

Write m=2n b+d with 0<=d<2n. Periodicity gives the exact exponent

    sum_(j<m)w(t^j k)=2b C(k)+sum_(j<d)w(t^j k).           (5)

Both this integer and t^m mod q are computable in poly(N,log q,log(2+m)) bit time. In particular

    U_theta^(2n)|k>=exp(2i theta C(k))|k>.                  (6)

Thus a large inverse spectral precision is not by itself a time obstruction for this explicitly fast-forwardable operator. The usual black-box price of applying U successively m times would be an inappropriate bound here.

There is a complete block diagonalization. Let a be the smallest integer representative in the t-orbit of k, and write k=t^j a, 0<=j<2n. Compute a and j by inspecting 2n residues. This is a reversible bijection between Omega and the valid pairs (a,j); the set of valid a need not be listed. Put c_a=C(a)/n and

    g_(a,j)=sum_(l<j)(w(t^l a)-c_a),       g_(a,0)=0.

The full-period sum is zero. If G_theta multiplies |a,j> by exp(i theta g_(a,j)), then

    G_theta^(-1) U_theta G_theta |a,j>
                    =exp(i theta c_a)|a,j+1>.             (7)

The length-2n binary Fourier transform diagonalizes the remaining shift. Its eigenvalues on orbit a are

    exp(i theta C(a)/n) exp(2pi i l/(2n)),
                         0<=l<2n.                         (8)

The gauge is unitary and its rational exponents have polynomial bit length. All 2n eigenvectors in a specified orbit are therefore explicitly preparable. This is an unconditional polynomial-bit spectral transform for the whole family (3).

One may even avoid an uncharged phase gap. Let C_max=N(q-1)^2/4 and choose a power of two B>4C_max. For theta=2pi/B, every phase in (8) has denominator nB and integer numerator C(a)+lB/2. Phase estimation to this binary denominator, using the fast powers (5), returns that numerator in the ideal binary-rotation circuit. Its reduction modulo B/2 returns C(a). Standard finite-gate approximation gives any prescribed error with polynomial overhead in log q, log N and the accuracy bits. Of course direct reversible computation of C(a) already supplies the same cost label. This construction shows that hiding cost extraction inside a spectral algorithm does not make extraction harder, or make optimization automatic.

## 3. What this transform does to the initial state

Prepare the uniform state on Omega with its known modulus and exclude zero. Reversible bounded uniform-range preparation has polynomial bit cost; the rejection probability is bounded away from one, and it can also be removed by the standard finite preparation circuit. The orbit-coordinate bijection gives

    (1/sqrt(M)) sum_(k in Omega)|k>
     =(1/sqrt(L)) sum_a |a>
           tensor (1/sqrt(2n)) sum_(j<2n)|j>.              (9)

Thus the orbit label is already a uniform register. The diagonal gauge, the orbit Fourier transform, U_theta, all its powers and phase estimation on them act within each orbit label. They preserve its total probability exactly, even if the position, cost and work registers are entangled and later measured with all outcomes retained.

If g labels minimize C, the total probability of their orbits in (9) is g/(q-1). Conditioning on a measured favorable energy can raise the conditional fraction, but the probability of that conditioning event is precisely part of the cost. This is an invariant-subspace statement about (3), not an uncertainty argument and not a lower bound for algorithms allowed additional mixing between orbits.

The issue occurs on a completely solved input family with an elementary shell proof. Take even v>=8, q=v^n+1, r=1 and t=v, and identify the coefficient lattice with R=Z[zeta], zeta^n=-1. Put b=v-zeta^(-1). Then

    V=b^(-1)R.

Indeed u/q=(sum_(i<n)v^i zeta^i)/q=(1-v zeta)^(-1)=-zeta^(-1)b^(-1) lies in b^(-1)R, which contains R. Both V/R and b^(-1)R/R have order q: the first coordinate of u is 1, and |Norm(b)|=v^n+1. This proves the claimed equality. For a nonzero integral z that is not a signed coefficient monomial, q0(z)>=2. At every embedding v-1<=|b|<=v+1, so

    q0(z/b)>=2/(v+1)^2>1/(v-1)^2>=q0(zeta^j/b).

The strict inequality holds for v>=8. All signed coefficient monomials have the same quotient norm, since multiplication by zeta is an isometry. Thus the first shell consists exactly of the 2n words +/-zeta^j/b. Their residue labels form one t-orbit, because scalar multiplication by zeta acts on V/R as t^(-1). Therefore the initial probability of that orbit is

    2n/v^n.                                                (10)

The displayed first words are computed directly in polynomial bit time. Equations (7)--(10) do not deny this elementary solver; they show that the general phase-transfer diagonalization alone has not implemented its arithmetic selection. Arbitrarily accurate phase estimation retains the same orbit weights on this easy family.

## 4. Positive weights expose the exact normalization

Replace the phase by a positive contraction,

    K_beta |k>=exp(-beta w(k)/2)|tk>,       beta>=0.         (11)

A reversible cost calculation followed by one controlled rotation implements this as the successful block of a unitary. Finite precision is polynomial in log q, the written beta and the requested accuracy; large negative exponents can be truncated with an explicit absolute error. The mathematical contraction, however, is not normalized as a state-preparation map.

The full monodromy is

    K_beta^(2n)|k>=exp(-beta C(k))|k>.                      (12)

On the uniform nonzero-label state the probability of retaining all successful blocks is exactly

    p_beta=Z_(2beta)/(q-1),
    Z_(2beta)=sum_(k in Omega) exp(-2beta C(k)).             (13)

Conditioned on success, the cost distribution is the normalized Gibbs law. If mu is the least C and g its multiplicity, its minimum mass is g exp(-2beta mu)/Z_(2beta). Their product is the actual unconditional probability g exp(-2beta mu)/(q-1). Even if mu were supplied and one directly implemented the shifted contraction exp(-beta(C-mu)), the large-beta success probability tends to g/(q-1), not to one.

Ordinary amplitude amplification can change the success cost to a square-root cost, but cannot omit p_beta. The essential new operation would be normalized preparation with a separately established overlap or a different source-derived input state. Fast-forwarding (12), a large spectral separation, or an exact symbolic expression for each matrix entry does not supply that normalization.

There is also a nonunitary version of (7). On an orbit, the positive weighted cycle is diagonally similar to exp(-beta C(a)/(2n)) times the shift. Its diagonal similarity factors involve exp(-beta g_(a,j)/2); their condition number is exp(beta( max_j g_(a,j)-min_j g_(a,j))/2). This is not the unitary gauge of Section 2. A quantum use of that similarity must price its contraction and inverse; treating it as a norm-preserving basis change loses exactly the relevant conditioning.

## 5. The signed carry map does not remove the residual label

The periodic source notes acquire, on their passing classes, an integer matrix T with rows b_i x_i-c_i(Sx)_i, such that TV is integral. Its determinant and complement index are computed. For a centered x(k), the actual integer carry z(k)=T x(k) can be computed reversibly in polynomial bit time, and nonsingular T makes this map injective.

The physical objective is then

    E(k)=||T^(-1)z(k)||^2,       z(k) in TV.                (14)

Consequently a uniform label becomes a uniform state on the q-1 actual centered carry vectors. It is not a uniform state on an integer Euclidean ball, nor on all vectors in TV of a chosen grade. The carry map is linear on physical vectors but centered representatives obey

    x(k+l)=x(k)+x(l)-d(k,l),       d(k,l) in Z^N,
    z(k+l)=z(k)+z(l)-T d(k,l).                             (15)

Dropping the correction d changes both the actual state and its norm objective. A Fourier transform on the quotient TV/TZ^N sees the same cyclic character label; it does not convert the metric in (14) to a known short-carry law.

If the verified carry-ball certificate gives a budget d with every minimum satisfying ||z||^2<=d, the existing signed-unit enumeration has cost (2N+1)^{O(d)}poly(bits). Its exact tests and inverse can be made coherent within that paid budget. At d=O(log N) this is already a complete classical quasipolynomial solver, independent of numerical q. No initial minimum probability is needed because the whole certified bank is processed. The full-product and five-track examples meet stronger budgets; this positive coverage is arithmetic, not an inference from a low-state transfer diagram.

On an arbitrary compiler output no bound on d has been proved. The uniform operator-norm test in the source itself implies d at least the normalized original minimum, so it cannot certify a logarithmic d on all linear-minimum inputs. This is a limit of that certificate, not of all direction-dependent carry operations.

## 6. An exact failure of the first quadratic Fourier phase

There is a specific useful arithmetic check before attempting a quadratic-phase selector. The geometric taps satisfy

    sum_(j,i) u_(j,i)^2
      =sum_j a_j^2 sum_(i<n)t^(2i)=0 mod q.                (16)

Indeed t^2-1 is a unit modulo q, since t has order 2n at every prime dividing q, and the geometric numerator t^(2n)-1 vanishes. Thus every centered word satisfies

    C(k)=0 mod q.                                         (17)

The natural level-q phase exp(2pi i C(k)/q), including any integral multiple of that phase, is identically one on all labels. Fourier sampling after that phase yields no cost-dependent signal. It is not a first-shell projector. Finer phases retain carry information and are efficiently evaluable as in Section 2, but are no longer the trivial global quadratic character (17).

For reference the complete ordinary Fourier transform of one centered square is also explicit. With normalized Fourier coefficients,

    hat h_q(0)=(q^2-1)/12,
    hat h_q(l)=(-1)^l cos(pi l/q)/(2 sin^2(pi l/q)),
                          1<=l<q.                         (18)

To prove it, set H=(q-1)/2. The cyclic second difference of h_q is 2-q delta_H-q delta_(-H). Its nonzero Fourier coefficient is -2(-1)^l cos(pi l/q); divide by -4 sin^2(pi l/q). No denominator vanishes for 0<l<q. Every nonzero coefficient in (18) is nonzero because q is odd.

For E in (1), multiply these coefficients by q^(-2), permute their indices by each inverse unit tap and add. The result is t-invariant, as expected. Its Fourier representation is not automatically supported on few indices. Truncating one square to frequencies |l|<=L has uniform error O(1/L) after the q^(-2) normalization, using sin(pi l/q)>=2l/q for l<=q/2. The sum has error O(N/L). This is a valid approximation certificate, but a cutoff adequate for the compiler's tiny exact grade gap may be numerical-large. Direct modular cost evaluation avoids that approximation cost; it still leaves the minimization problem.

## 7. Circulant and hidden-group viewpoints

The source's cyclic Cayley adjacency is

    A=(1/(2N)) sum_(j,i)(Shift_(a_j t^i)+Shift_(-a_j t^i)).

Its Fourier eigenvalue at k is the explicitly evaluable cosine average. The source proves that its best nonzero mode decodes an original first after sufficiently accurate cyclic compilation. Applying the cyclic Fourier transform diagonalizes this operator with polynomial bit cost; arbitrary cyclic QFT approximation with polynomial cost in log q and log(1/error) is the standard finite-circuit theorem of Cleve and Watrous, Theorem 5. This does not identify which diagonal entry is best.

The semidirect group description makes the same point exactly. Let G=(Z/q) semidirect <t>, with <t> of order 2n. Each nonzero character of Z/q has trivial stabilizer under <t>, by Section 1. Its orbit induces a degree-2n representation. The sum of all marked steps in G is central because conjugation by t permutes the steps and the normal additive group is commutative. On each induced representation the adjacency is therefore one scalar, the same cosine average attached to that orbit. The nonzero irreducible labels are precisely the L orbit labels already used in (9).

Thus the small orbit dimension makes each block cheap but leaves L distinct scalar blocks. In the regular group representation their Plancherel weights are (2n)^2/|G|=2n/q per nonzero block. Passing to the nonzero additive sector gives the equal weights 1/L of (9). Learning this already written semidirect structure or its root symmetry does not distinguish a particular minimum block. No hidden-subgroup inference supplying that distinction is proved here.

The ordinary cyclic Fourier transform is not confined to a single multiplicative orbit. Its actual compressed matrix can be written without confusing these two decompositions. Put m=2n, omega=exp(2pi i/q), and use the plus-sign convention F_q|k>=q^(-1/2)sum_l omega^(kl)|l>. For any m-th root chi define

    |a,chi>=m^(-1/2)sum_(j<m)chi^(-j)|t^j a>,
    P_t|a,chi>=chi|a,chi>.

Then F_q P_t=P_t^(-1)F_q. It maps the mark-character sector chi to chi^(-1), and its matrix on nonzero orbit representatives is

    <b,chi^(-1)|F_q|a,chi>
       =q^(-1/2) G_chi(ab),
    G_chi(z)=sum_(j<m)chi^(-j)omega^(z t^j).                (18a)

Indeed the double sum over two orbit coordinates has exponent t^(j+h) and coefficient chi^(-j-h); each value of j+h occurs exactly m times. For chi=1 the zero vector contributes one additional basis state, with entries F_00=q^(-1/2) and F_0a=F_a0=sqrt(m/q). For chi!=1 there is no zero-state component, so (18a) is a unitary L-by-L matrix between the two character sectors. Furthermore F_q^2=P_(-1)=P_t^n, giving F_(chi^-1)F_chi=chi^n I on these blocks.

Every Gauss-period entry is computed to prescribed accuracy using m terms, while the whole transform is applied by the ambient QFT and the reversible orbit-coordinate map, without writing L^2 entries. The universal entry bound is

    |q^(-1/2)G_chi(z)|<=m/sqrt(q).                        (18b)

If the input in a nonzero sector is supported on h orbit basis states, its probability after one Fourier transform on any d designated output orbits is at most d h m^2/q, by Cauchy--Schwarz. In particular a single known orbit has exponentially small one-step overlap with the unique first orbit on the family (10), when q grows exponentially relative to n. The zero input has probability m/q on each nonzero trivial-character orbit. These are concrete overlap estimates for the stated starts, not an assumption that every possible start is sparse.

The bound does not iterate after a Fourier call creates dense support. Cost phases commute with the mark and F_q exchanges inverse character sectors. Thus alternating cost phases and Fourier transforms remains in their sector pair while genuinely mixing the L orbit labels. For a sector input with amplitudes v_a, one step has the exact amplitude

    v'_b=q^(-1/2)sum_a G_chi(ab) exp(i theta E(a))v_a.      (18c)

The phase and Fourier circuits are fully priced. No available argument here gives a minimum-bearing lower bound for (18c) or for a repeated product. This is a narrower unresolved question than the already solved evaluation of an individual cost or Fourier entry. The predecessor's equal low walk moments and exact orbit multiplicities likewise do not supply that lower bound.

A concrete dense initial state for testing the remaining route is also source-only. From (9), put the position register into the chi-character state and invert the orbit-coordinate map. This prepares L^(-1/2)sum_a|a,chi> in polynomial bit time. For chi!=1, a cost phase followed by F_q stays entirely in the nonzero sector, without rejecting the zero label. Its actual probability of returning a winning orbit is

    P_(chi,theta)=sum_(b winning)
       |(qL)^(-1/2)sum_a G_chi(ab)exp(i theta E(a))|^2.     (18d)

All normalization factors in this expression are known. This is a legitimate coherent source-derived trial, and all measured labels can be priced and decoded classically. What is not proved is an affordable choice or bank of chi,theta for which (18d) is inverse-quasipolynomial on every compiled input. The sparse-start estimate (18b) is not claimed to control this dense state.

### 7.1. What an exact cost-phase average computes

There is a source-derived phase average whose circuit and normalization can be analyzed completely. Fix chi!=1 and write A_ba=G_chi(ab)/sqrt(q) for its unitary Fourier block. Choose a power of two B>C_max. Prepare a uniform clock l in {0,...,B-1}, apply the phase exp(2pi i l C(a)/B) to the dense state L^(-1/2)sum_a|a,chi>, and retain the clock as an environment or measure it with its outcome ignored. The clock has O(log B) qubits; all controlled phases use the already priced exact cost arithmetic. Orthogonality of the B-th roots of unity gives the reduced orbit density matrix

    rho_(a,a')=L^(-1) [C(a)=C(a')].                        (18e)

Here no unequal integer costs alias, since both lie between zero and C_max. After the Fourier block, the exact winning probability is therefore

    P_average=L^(-1)sum_(b winning)sum_e
                  |sum_(a:C(a)=e) A_ba|^2.               (18f)

Thus cost averaging leaves coherent sums within each actual energy class. Formula (18f) is not an algorithm for evaluating those sums without the circuit or an additional arithmetic argument. It weights every class, not just the smallest one.

Let d_win be the number of winning orbits and let d_max=max_e #{a:C(a)=e}. Applying Cauchy--Schwarz inside each class and then the unit row norm of A gives the scoped estimate

    P_average<=min(1,d_win d_max/L).                       (18g)

This estimate can be informative when the largest energy multiplicity is small. No such all-input multiplicity bound, nor a useful all-input lower bound for (18f), is asserted. In particular (18g) does not bound the coherent circuit in which the clock is subsequently used for further interference instead of being discarded.

For comparison, full orbit measurement gives a simpler and different operation. Starting with the fully dephased uniform orbit state I/L, a Fourier step has transition probabilities |A_ba|^2. They are doubly stochastic because A is unitary. Cost phases have no effect on that diagonal input; alternating the inverse-character Fourier blocks and fully dephasing after each step consequently leaves I/L exactly invariant. The winning probability remains d_win/L. This statement starts from a uniform classical orbit distribution. It is not a statement about the first Fourier transform of the pure dense state, or about repeated Fourier/cost circuits that preserve inter-orbit coherence.

## 8. A concrete mixing trial and its exact unresolved quantity

An operation that mixes different orbit labels is not covered by the invariant-mass argument. Here is a fully specified candidate. Work on Omega, let |u> be its uniform state, and let D_E be the diagonal matrix with entries E(k). Both the diagonal phase oracle and reflection about |u> have polynomial-bit circuits. Consider

    H_s=s D_E-(1-s)|u><u|,       0<s<1.                    (19)

After quotienting by the t symmetry, this is a diagonal matrix on L labels plus a rank-one coupling to their uniform vector. It genuinely mixes orbits. A standard bounded-norm block encoding can be formed from the cost oracle and uniform reflection; its normalization is O(N+1). This does not give a fast-forwarded formula for the sum in (19): its two terms do not commute.

The ground eigenvalue lambda_s is below s mu_E, where mu_E=min E. The rank-one eigenvector equation gives the exact secular identity

    1=(1-s)/(q-1) sum_(k in Omega) 1/(s E(k)-lambda_s).    (20)

Its normalized coordinate probabilities are proportional to (s E(k)-lambda_s)^(-2). Thus the mass on the actual minimum labels is exactly

    P_min(s)=
      [g/(s mu_E-lambda_s)^2]
      / sum_(k in Omega) (s E(k)-lambda_s)^(-2).            (21)

The ground state is unique for 0<s<1. These statements follow directly by solving each coordinate of (H_s-lambda_s)v=0; the secular left sum increases from zero to infinity as lambda_s rises from minus infinity to s mu_E, proving the unique root below the diagonal spectrum.

For this particular interpolation one can prove an actual small-gap instance, rather than merely leave the gap unspecified. Let P project onto the g minimum labels and p=g/(q-1)<1/2. At s=0 the ground state is |u> and has P-mass p; as s tends to one its P-mass tends to one. The unique ground state psi_s is continuous for 0<s<1, so some s_* has ||P psi||^2=1/2. At that point psi'=P psi-(1-P)psi is a normalized vector perpendicular to psi. The diagonal energy has no cross terms between these two subspaces. Writing c=1-s_* and using the real positive ground vector, its Rayleigh difference is

    <psi',H psi'>-lambda_s
      =4c <u,P psi><u,(1-P)psi>
      <=2c sqrt(p(1-p))<=2sqrt(p).                        (22)

The estimate uses <u,P psi><=sqrt(p)/sqrt(2) and the corresponding complement bound. The min--max principle makes (22) an upper bound on the actual spectral gap. Thus this rank-one path does not have a uniform quasipolynomial lower gap: on (10), p=2n/v^n. This does not rule out a different path, an arithmetic preparation of its ground state, or the known classical full-product solver.

Equations (20)--(22) identify what an attempted use of this construction must additionally price. The source-derived per-label cost oracle computes neither secular sum over q-1 labels for free. A proof based only on a uniform gap bound for (19) cannot meet the target; a different ground-state or arithmetic mechanism would need its own cost and overlap guarantee. The alternating Gauss-period operators (18c) are not ruled out by this rank-one-path calculation.

## 9. Outcome and sources

Unconditional operations proved here are exact coherent objective evaluation, polynomial-bit fast-forwarding and diagonalization of the signed periodic phase transfer, explicit centered-square Fourier coefficients, and the triviality of the coarse level-q quadratic phase. The actual carry certificates in the existing sources continue to give complete classical solvers on their recognized classes. None of these operations establishes a polynomial-in-log(q), quasipolynomial-in-n minimum selector on every cyclic compiler output.

The missing quantity is specific rather than an appeal to coefficient/root uncertainty: for positive transfer it is the normalizer (13); for alternating Fourier/cost phases it is a useful overlap or spectral guarantee for the actual Gauss-period matrix (18c). The rank-one path (19) has the explicit small-gap obstruction (22), even on a class already solved by the carry certificate. The orbit blocks, root labels, all arithmetic and all false label checks are already priced.

Static sources fully read: SAME_RANK_CYCLIC_CUBE.md (4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130); ONE_SIGNED_SHIFT_IN_A_TRIVALENT_SECTION_FOR_EVERY_FIXED_RANK.md (5b81051ff123545ebfbae0fe5f1900acfedac17cd4deb75c7ba87288ab6f59aa); FAST_COORDINATES_IN_PERIODIC_CARRY_EQUATIONS.md (947a4660a826949170b406e950d30b04a2bf043afabcdd07403c0f2aeec28440); HIDDEN_CYCLIC_CUBES_FROM_THE_DUAL_GRAM_AND_A_SMALL_EIGENVALUE.md (c1acf1775965e6ec4fe09468e84f4c9df5df82171751b5bd8f0d094dfb951e54); CYCLIC_CAYLEY_SPECTRAL_GAP.md (bdbd866dc459e5027d5416e1c172b9e0c248e992ec8bd4562e6186277453f9a4); and CYCLIC_RESIDUE_MINIMA_FROM_TWO_SITE_RELATIONS_AND_MIXED_RADICES.md (289bfb5ce6b86646cc6eb6d43a004095735f875934d806630467307436912fcb). All are under research-audits/dyadic-single-row in the shared source repository. No code or numerical replay in those sources was executed.

The optional arbitrary-modulus QFT interface is [Cleve and Watrous, Fast parallel circuits for the quantum Fourier transform, Theorem 5](https://cs.uwaterloo.ca/~watrous/Papers/ParallelCircuitsQFT.pdf). Sections 2--6 require only the binary QFT on 2n and reversible modular arithmetic. This note proves the stated circuit operations; it does not assert a new all-input SVP theorem.

The [same-rank cyclic compiler](../dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), [single-shift section](../dyadic-single-row/ONE_SIGNED_SHIFT_IN_A_TRIVALENT_SECTION_FOR_EVERY_FIXED_RANK.md), and [Cayley spectral predecessor](../dyadic-single-row/CYCLIC_CAYLEY_SPECTRAL_GAP.md) are repository sources. The other three named snapshots above are frozen source-track notes identified by their hashes; no public checkpoint for those versions is asserted here. The elementary family in Section 3 is proved directly and does not require an unpublished carry theorem.

Provenance: the fully reviewed private v3 has SHA256 `57eb48a35d1797e635677480e5cebe56b48f20961ad6958df96437af2e8a2d6c`. This copy changes only publication metadata and source links. Full root and independent analytical reviews covered the original note and both subsequent additions.
