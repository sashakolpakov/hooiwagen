# Fixed-width Gaussian correction and elementary positive polar preparation

Constructive follow-up, 10 December 2026. Root proposed correcting the explicit sequential Gaussian proposal and supplied the binomial-polynomial polar construction. The results auditor independently identified the normalization issue; the proof auditor supplies the finite-support correction, uniform tail comparison and the complete clean circuit below. The Socratic peer independently checked the block-encoding and known-angle amplification algebra. This note is separate from the frozen theta and cooling notes. No mathematical programs, experiments, tests, builds or publication edits are used.

## 1. Statement and fixed-width hypothesis

Let B have a written rank-r basis b_i in a rational positive metric, with r>=1, and let h be a written rational affine shift in its real span. Let w^2>0 be rational. Write s_i=w/||b_i^*|| for the Gram--Schmidt widths. Fix a^2>=1 and

    eta=1/(100r),  2.01 exp(-pi a^2)<=eta,
    s_i>=a for every i.                                      (1)

The choice of a in(1) depends on r, not on the requested accuracy. A convenient sufficient choice is a^2=ceil(log_2(1000r)). The theorem below requires the stated fixed width; it does not promise narrow lattice Gaussian preparation from an arbitrary basis.

For any 0<epsilon<=1/4, a finite clean unitary prepares, to vector-norm error epsilon, the positive normalized Gaussian on h+B with squared amplitudes proportional to exp(-pi q(x)/w^2). Its construction and circuit size are polynomial in the complete written input length beta, numerical a^2, and log(1/epsilon), with an absolute exponent on beta. The result is uniform for coherently controlled written inputs of those bounded sizes. In particular there is no accuracy floor proportional to exp(-pi a^2) at a fixed width satisfying(1).

The proof has two parts. An explicit finite sequential proposal admits a constant-success correction using only one-dimensional sums. An elementary positive polar circuit removes the success flag with polynomial-logarithmic precision cost and a common positive phase.

## 2. The exact proposal and its computable denominator

Expand x=h+sum_i k_i b_i orthogonally as sum_i(k_i+c_i)b_i^*, where c_i is a rational function of the later coordinates and the affine shift. As in the published finite Gaussian theorem, choose integers ell_i>=0 so that

    s'_i=s_i/2^ell_i lies in [a,2a).

Process i=r,...,1. Choose u_i uniformly in {0,...,2^ell_i-1}, put c'_i=(c_i+u_i)/2^ell_i, prepare the one-dimensional Gaussian in y_i proportional to exp(-pi(y_i+c'_i)^2/(s'_i)^2), and set k_i=2^ell_i y_i+u_i. The packing is bijective. With full infinite one-dimensional conditionals the resulting probability is

    Q_inf(x)=exp(-pi q(x)/w^2)/D_inf(x),
    D_inf(x)=prod_i [2^ell_i Z_inf,i(c'_i)],
    Z_inf,i(c)=sum_(y in Z) exp(-pi(y+c)^2/(s'_i)^2).          (2)

The centers depend on the already chosen suffix and residues; D_inf is not constant. The shifted one-dimensional mass estimate gives

    s'_i(1-eta)<=Z_inf,i(c)<=s'_i(1+eta).

Put K=(prod_i s_i)(1+eta)^r and

    q0=((1-eta)/(1+eta))^r>0.97.

Then q0 K<=D_inf(x)<=K for every x. Since Q_inf is a normalized sequential probability, its acceptance rule D_inf(x)/K has mean

    Z/K>=q0,  Z=sum_(x in h+B) exp(-pi q(x)/w^2).             (3)

No value of Z is needed to implement this argument.

Now retain, at each conditional step, only a translated interval of O(a sqrt(log(r/epsilon))) integers whose omitted conditional probability is at most

    tau=epsilon^2/(10^6 r).

The published one-dimensional tail estimate supplies such an interval uniformly in the real center; its integer part is merely translated. Let S be the resulting finite triangular support, and replace each Z_inf,i by the EXPLICIT FINITE SUM Z_fin,i over that conditional interval. The normalized finite proposal is exactly

    Q_fin(x)=exp(-pi q(x)/w^2)/D_fin(x),  x in S,
    D_fin(x)=prod_i [2^ell_i Z_fin,i(c'_i)].                  (4)

In particular

    q0(1-tau)^r K<=D_fin(x)<=K.                              (5)

It is important to use D_fin in(4). Correcting a locally truncated and renormalized proposal by D_inf would leave unwanted ratios Z_inf,i/Z_fin,i.

Prepare a flag with success probability D_fin(x)/K, controlled by the sampled x, then uncompute the denominator arithmetic. On success its unnormalized amplitude is exactly exp(-pi q(x)/(2w^2))/sqrt(K). Thus the normalized successful vector is the positive Gaussian restricted to S. Equations(4)--(5) show that the success probability is bounded below by an absolute constant, uniformly in all input controls.

The finite support has a uniform Gaussian tail bound. In the infinite sequential proposal, the chance of ever leaving a retained conditional interval is at most r tau. The full Gaussian probability divided by Q_inf is D_inf(x)/Z<=1/q0. Therefore

    Pr_G[x not in S]<=r tau/q0.                              (6)

The normalized restriction to S is within sqrt(2r tau/q0) of the full positive Gaussian. This is O(epsilon) with the chosen constants. A common physical or coordinate register bound may include all the finite branch supports; no truncated Poisson identity is used.

## 3. Finite arithmetic and rational envelopes

Every Z_fin,i in(4) is a one-dimensional sum with polynomially many terms. After translating the integer part of c'_i, each retained exponent has magnitude O(log(r/epsilon)); its positive exponential can be computed to any prescribed relative precision with polynomial bit work. Very large widths are represented by the ell_i low bits, not by enumerating their 2^ell_i residues. The complete suffix and center arithmetic has polynomial bit length, exactly as in the finite Gaussian theorem.

The real envelope K need not be implemented as an exact irrational. Acquire rational upper bounds v_i with s_i<=v_i<=(1+1/(100r))s_i, and use the rational envelope

    K_hat=(prod_i v_i)(1+eta)^r.

It is between K and 1.02K. Thus the success lower bound remains greater than 1/2. All products have polynomial bit length; their magnitudes are not enumerated. For numerical implementation, compute the finite weights and sums to a sufficiently small uniform relative error, and enlarge the rational upper envelope by the certified relative error. The acceptance probability then remains in [0,1]. These calculations and positive controlled rotations approximate the exact finite proposal/correction circuit to any desired inverse-exponential accuracy with polynomial precision cost.

This gives a controlled finite unitary U with a known success projector Pi_g. In its exact reference, on each input label j and clean work,

    U|j,0>=|j>[sqrt(p_j)|g_j>|good>
                    +sqrt(1-p_j)|b_j>|bad>],
    p_j>=p0=1/2,                                           (7)

where g_j is the positive finite Gaussian just constructed. The projector onto the input subspace is Pi_0=sum_j |j,0><j,0|. All labels are preserved. The next section supplies a clean preparation of g_j without measuring the good flag or retaining rejection history.

## 4. An elementary positive polar circuit

The following lemma applies to ANY controlled unitary satisfying(7), with a fixed p0>0; no Gaussian property is needed. Set

    A=Pi_g U Pi_0,
    R=Pi_0 U^*(I-Pi_g)U Pi_0.

On the input vector |j,0>, R acts by 1-p_j. Both A and R have scale-one block encodings made from U, U^*, and projectors. Explicitly, a projector Pi is the top-left block of H controlled-(2Pi-I) H on one fresh flag qubit. Products use FRESH flags, so projecting all these flags to zero gives the actual product of projectors and unitaries. This does not treat I-A^*A as a free operation or discard unwanted blocks.

Let

    a_k=binom(2k,k)/4^k,
    Q_K(R)=sum_(k=0)^K a_k R^k,
    S_K=sum_(k=0)^K a_k<=K+1.                              (8)

The binomial series for (1-z)^(-1/2), obtained by its Taylor recurrence, has these positive coefficients for |z|<1. Hence

    sqrt(p) Q_K(1-p)=1-delta_p,
    0<=delta_p<=(1-p0)^(K+1)/sqrt(p0)                      (9)

for p>=p0: bound the omitted coefficients by one and sum the geometric tail.

Prepare a finite index register with amplitudes sqrt(a_k/S_K), apply a controlled block encoding of R^k, and invert that index preparation. Projecting the index and all power flags to zero gives Q_K(R)/S_K. The controlled powers can use K slots, applying the next R encoding only when the selected k reaches that slot; unused flags remain zero. Follow this by the block encoding of A. The resulting unitary V has a known joint success flag, and on |j,0> its successful component is

    [(1-delta_(p_j))/S_K] |j,g_j>,                         (10)

with every success-work register zero and a POSITIVE scalar. One invocation of V or V^* uses O(K) calls to U or U^*, together with polynomially many other gates. The rational coefficients in(8) and their finite positive index preparation have polynomial bit cost. All other branches remain heralded garbage until the following amplification.

Choose the EXACT integer J=ceil(S_K), put theta0=pi/(4J+2), gamma=sin(theta0), and attenuate the success branch by the known ancilla amplitude gamma S_K<1. Call the resulting unitary V'. Its success amplitude for label j is gamma(1-delta_(p_j)). The success projector includes this new flag and every earlier flag. Extend Pi_0 by the zero state of every newly added work register. Apply J ordinary Grover steps

    [ V'(2Pi_0-I)V'^* (I-2Pi_success) ]^J

to V'|j,0>. In the two-dimensional good/bad plane, if the initial success amplitude is sin(theta_j), each step adds 2theta_j to the angle; the output is

    sin((2J+1)theta_j)|j,g_j>
           +cos((2J+1)theta_j)|j,b'_j>.

Here theta_j=arcsin(gamma(1-delta_(p_j))). At delta=0 the angle is exactly pi/2, with positive good phase. Since gamma<=1/2 and (2J+1)gamma<=pi/2,

    |(2J+1)(theta_j-theta0)|<=2 delta_(p_j).               (11)

The output is therefore within 2 delta_(p_j) of the SAME positive g_j, including clean success work. Labels are orthogonal preserved controls, so this is an operator-norm statement on the whole input subspace and remains valid under external entanglement. There is no unknown label-dependent global phase.

Choose K=O(log(1/epsilon)) in(9). Since J=O(K), the construction makes O(K^2) calls to U or U^*. Finite gate, weight and arithmetic approximations are assigned error epsilon/poly(K); telescoping over these O(K^2) calls keeps their total error O(epsilon). Every required classical precision is polynomial in log(1/epsilon). This proves the clean polar lemma with polynomial-logarithmic precision cost, using only projectors, positive finite linear combinations and ordinary known-angle Grover rotations. No QSVT theorem, phase-estimation accuracy cost or unproved arbitrary-phase amplitude-amplification contract is imported.

Combining this lemma with Sections2--3 and assigning the remaining error to(6) proves the theorem in Section1.

## 5. Fixed-width one-direction cooling without shifted theta comparisons

In the square-line setting, write original words uniquely as

    x=(k/s)e+y,  y in B+kz,

with the actual original lattice and center t=t_e e+t_B. Fix ANY positive written narrow width tau_line^2. Assume only the fixed adequate perpendicular width w satisfying(1) for an acquired B basis. The target amplitudes are proportional to

    exp[-pi/2 ((k/s-t_e)^2/tau_line^2+q(y-t_B)/w^2)].        (12)

Prepare the positive normalized one-dimensional line Gaussian in k. This has polynomial bit/precision cost for every positive written width: for a small width, translate to the nearest integer and use the finite one-dimensional tail and positive sums; for a broad binary-large width, apply the rank-one instance of Sections1--4 with low-bit splitting. Half-integer ties are retained. Its finite reference has a normalization constant independent of y, which is not evaluated by the subsequent correction.

Controlled on k, prepare the RAW finite sequential B-coordinate proposal of Section2 at shift kz-t_B, rather than the separately normalized corrected B-coset Gaussian. Its denominator is the explicit D_fin(k,y). Accept D_fin(k,y)/K_hat. The successful amplitude is exactly the product in(12), up to a single global constant and the finite support restriction. Success is uniformly at least 1/2, so the SAME polar lemma makes this a clean controlled preparation.

For the tail comparison, use the infinite line Gaussian times the infinite sequential perpendicular proposal. The ratio of the target anisotropic probability to that proposal is again bounded by 1/q0, because only D_inf(k,y) varies. A line-tail bound plus r conditional perpendicular bounds therefore gives O(epsilon) omitted vector norm with polynomial-logarithmic cutoffs. Approximation of the already normalized one-dimensional preparer is allocated within the same uniform circuit budget.

Consequently the intrinsic normalization error in the frozen direct-cooling theorem can also be removed at a FIXED adequate perpendicular width. No multidimensional theta_k is computed. Fixed k gives the corresponding clean affine-slice state. The exact original coordinate bijection assembles x and erases the coordinate registers. This statement does not establish an affordable sequence of new perpendicular lattices, a bounded accumulating residue group, an occupied-minimum mass bound, or unrestricted SVP.

## 6. Sources and scope

Published [GAUSSIAN_CLASS_STATE.md](../../manuscript/advent-2026-working/GAUSSIAN_CLASS_STATE.md), SHA256 f8b536304273aac77aa72a2893e0b81249a316bbd402d4eafc29c208b9d53d31, Sections1--3 were freshly read in full for this work. They supply the one-dimensional shifted mass and tail estimates, binary-width splitting, finite conditional arithmetic, positive phase convention and coordinate-height bounds. Their original intrinsic-error comparison is replaced here by the explicit finite denominator correction and the newly proved polar lemma, not silently strengthened by citation.

The fixed-width cooling corollary uses the exact original-word chart from [one direction gaussian cooling and origin free affine slices](ONE_DIRECTION_GAUSSIAN_COOLING_AND_ORIGIN_FREE_AFFINE_SLICES.md), historical private review SHA256 9c0033936b0f62d610e518d9c3e06a26fe9648002de2d8db6be56ffd8834c787, freshly FULL-read and independently receipted. The theta-vector note and all earlier frozen sources are unchanged. The present proof uses only the displayed finite circuits and elementary estimates; future improvements in physical short-word extraction are separate questions.
