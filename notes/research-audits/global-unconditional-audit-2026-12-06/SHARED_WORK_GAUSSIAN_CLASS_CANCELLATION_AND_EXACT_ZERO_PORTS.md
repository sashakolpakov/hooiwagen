# Exact shared-work cancellation in a four-class Gaussian factory

Analytical circuit audit, 10 December 2026. Root asked whether correlated preparation errors or exact shared-work cancellation can recover relative cold-port information beyond the published absolute-norm contract. The result below tests one concrete modification of the integral-nesting factory. Its conditioning and cancellation are affordable and fully coherent; on a stated class they output the zero Fourier label exactly. Different conditional circuits, other operations on the retained work, and direct arithmetic remain outside this conclusion.

## 1. Actual finite-grid preparation and the quotient observable

Let K subset T be an integral ordinary lattice nesting in the same positive rational physical form b, with T/K isomorphic to F_2^2. Write

    A=K#/T#,   A^*=T/K,   |A|=4,

using b-duals. Smith form computes these groups, their labels and the perfect pairing. Fix the classical advice and all written inputs of primary Construction B.1, used as in Theorem26.1(b) on K. Let U_0 denote its IDEAL FINITE-GRID unitary, including every residual register, coherently retained decoder outcome and other workspace. The finite Fourier transform and coset arithmetic are exact in this ideal circuit. The initial finite Gaussian preparation may be arbitrary for the support statement. Every non-none decoder output must be verified to lie in its input coset and satisfy b(o,o)<=1, including on algorithmic failure branches.

The fine-grid multiplier M is even. Therefore the output dual residue modulo M K# has a well-defined class c in A, and every a in T/K gives the exact character chi_a(y)=exp(2pi i b(a,y)). Covariance rescaling does not change this translation label: as in the prior support audit, the cutoff uses the ORIGINAL decoder form b, not the Gaussian covariance form. Append the exact class computation to U_0 and call the resulting unitary U. Put |psi>=U|0>, retaining all of its registers, and let Pi_c project onto its computed class c.

Assume

    dist_b(a,K)>2 for every nonzero a in T/K.                  (1)

The radius-one support theorem gives <psi|chi_a|psi>=0 for all three nontrivial quotient characters. Its elementary reason is worth retaining. Before the Fourier transform, conditioning on the first residual register leaves either a singleton coset support, or cosets admitting representatives of b-norm at most1. In the second case two such cosets cannot differ by a vector of distance greater than2 from K. The inverse decoder preserves both residual and coset controls. Thus no reduced-density coherence survives at any of the three long displacements, regardless of correlated decoder failures or ancillary overlaps. The exact finite Fourier transform converts these zeros into the stated character expectations.

Fourier inversion on the group of four elements now gives

    p_c=||Pi_c psi||^2=1/4 for every c in A.                  (2)

This statement concerns the ACTUAL ideal finite-grid circuit, not its desired infinite Gaussian approximation. The conditional word/work states can still depend on c and on the input; uniform probabilities do not assert that those states contain no other information.

## 2. Matched conditional circuits and equality conditioning cost only constants

Define |psi_c>=2 Pi_c|psi>. These are normalized states of all the original registers, including work. Let S_c=I-2Pi_c and R_psi=2|psi><psi|-I=U(2|0><0|-I)U^*. Then

    U_c=R_psi S_c U,       U_c|0>=|psi_c>.                   (3)

To verify the phase as well as the norm, decompose psi=(1/2)psi_c+(sqrt(3)/2)psi_bad. Its inner product with S_c psi is1/2. Therefore R_psi S_c psi=psi-S_c psi=2Pi_c psi. This is one ordinary Grover iteration with an exactly known success probability, not a variable-time retry or an unknown normalization. It uses two U calls and one U^* call. The four class tests are exact finite group comparisons; control by c preserves the same positive phase in every branch. All advice remains fixed classical input.

Prepare two copies of psi. Equality of their class labels has probability sum_c p_c^2=1/4. One application of the same reflection argument to U tensor U and the equality projector produces its normalized accepted state coherently, with no measurement or postselection loss. Copy one common label into a fresh register, then apply U_c^* to each complete word/work state. The resulting state is exactly

    (1/2) sum_(c in A) |c> tensor |0 work>.                   (4)

Indeed the accepted branch amplitudes are p_c/sqrt(sum p_c^2)=1/2. The matched inverses erase ALL conditional registers, including the original computed labels. The small Fourier transform of A sends(4) to the single zero label. Consequently every nonzero-port amplitude and every two-nonzero-port projection probability are exactly zero.

The complete construction uses only a constant number of U and U^* calls (at most twelve under the direct implementation above), plus polynomial-size reflections, group arithmetic and the four-point Fourier transform. The same primary width/advice hypotheses that supply U therefore price this factory in quasipolynomial dimension time with a fixed written-height exponent. This is a fully unitary, invertible circuit once its classical advice is fixed. Its failure to give nonzero ports is not caused by an unpaid inverse, by a tiny equality probability, or by independently estimated state errors.

## 3. A strict-winning instance, and what the exact zero means

The already reviewed example takes T=Z[i]^2 with q(x,y)=a|x|^2+(a+1)|y|^2, integer a>=9, and K=(1-i)T. The three nonzero K-cosets have squared minima a, a+1 and2a+1, so(1) holds. Even choosing the primitive integral decoder form b/2 on K leaves those squared distances above4. With u=(1,0), v=(0,1), the homogeneous lattice H=K+Z[i](u-v) has minimum2a, while u+H has minimum a. The two named ports therefore satisfy the strict-winning comparator promise.

For inverse temperature t>=80 their true cold masses satisfy Theta_u/Theta_v>=exp(t)/10, by the explicit scalar theta bounds reproduced below from the reviewed integral-nesting manuscript. Both masses are positive. One may choose a written rational width s^2 satisfying the primary width condition and pi s^2>=80; no exact irrational covariance input is assumed. The matched factory nevertheless outputs zero on BOTH ports in its ideal finite-grid model, for every such width. Refining the initial Gaussian amplitudes or making the verified decoder more complete does not alter(1)-(4).

The short scalar estimate is reproduced from Section 5 of the unpublished integral-nesting manuscript cited below. For alpha>=1 let A_0(alpha) and A_1(alpha) be the masses on the Gaussian integers whose two coefficients have even and odd sum. Then A_0>=1, A_1>=4 exp(-alpha), A_0<=5 and A_1<=8 exp(-alpha). To check the upper bounds, write w=exp(-alpha)<=1/2; the one-dimensional theta sum is at most 1+2w/(1-w^3), since j^2>=1+3(j-1) for j>=1. Square it and use A_1<=theta^2-1. The displayed constants follow immediately.

The two port masses are A_1(ta)A_0(t(a+1)) and A_0(ta)A_1(t(a+1)). Their ratio is therefore at least exp(t)/10, which proves the bound just used.

This is a limitation of the stated matched-work construction. The example itself is easy by its diagonal arithmetic, and direct one-dimensional theta products can recover the comparison. The theorem is not a generic oracle lower bound, a computational hardness result, or a claim that coherence cannot jointly form and read useful data. In this construction the conditional work is deliberately erased; another operation could attempt to use it.

## 4. Gate approximations and different conditional inverses

The support-zero proof requires its actual structural hypotheses. Norm closeness to an ideal Gaussian alone does NOT imply(2). In particular a Fourier transform implemented with finite gate precision need not have exact zero characters. Approximate the ideal circuit, its inverses and its finite reflections with a total hybrid operator error at most eta. Because the factory uses only constantly many copies and reflections, the final state is O(eta) from the zero-label state. Its total probability on nonzero labels is O(eta^2). Such leakage is a separately priced implementation error; neither its existence nor exact reversal of the implemented preparation certifies the required cold-port ordering. A proposed use of it needs an explicit relative or correlated-error analysis. This statement does not forbid a circuit from deliberately computing useful arithmetic into those registers.

There is also a precise distinction from using DIFFERENT conditional preparers, such as the original-T calls in the integral-nesting companion. Let V_c|0>=phi_c be any normalized word/work states in the same padded registers, with their circuit phases fixed. Starting from the accepted two-copy state and applying controlled V_c^* instead of U_c^*, the component with both work registers zero has class amplitudes proportional to

    p_c alpha_c^2,       alpha_c=<phi_c,psi_c>.                (5)

Its projection probability is sum_c p_c^2 |alpha_c|^4 / sum_c p_c^2. The square in(5) is a COMPLEX square, not an absolute square. For the matched choice alpha_c=1, giving(4). For different circuits the support theorem alone does not determine these overlaps or their phases; it therefore does not prove that the independent-T factory has exact zero ports. A successful alternative must establish the needed relative identities or order for the Fourier transform of the vector(p_c alpha_c^2), or use another observable of the unprojected work, with all operations and precision charged. Replacing this issue by a generic uncertainty or root-selection penalty would be incorrect.

## 5. Sources and frozen scope

The complete unpublished manuscript *Integral nesting, cold theta-amplitude states and four-port scope* (reviewed SHA256 9481bbe980a50299347173431c1d527e5635207dfa3c5a4a68eb5fd399601ae3) supplies historical factory context; its short scalar estimate is reproduced in Section 3. The unpublished *Radius-one Gaussian erasure and long-torsion character support* (reviewed SHA256 662e526e397aae20005d17d06d1d551932540cc77eeb544dd766766205921823) supplies prior credit for the exact support argument reproduced in Section 1. Neither manuscript is presented as a public repository dependency.

[Primary Construction B.1 and the complete Proposition B.2 proof](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) were freshly read at pp.253--255; the reviewed text extraction has SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The previously verified always-safe Corollary27.2/Construction28.3 contracts and scalar-covariance interpretation are retained. The Grover identities used here are proved directly in Section2. No new primary sampler, general relative-error theorem, or universal minimum supplier is claimed.

Reviewed private precursor of this note: SHA256 `16ce689598f6b189fad8e1063d7801c7cc42d7f1bb363d32cca01881bdd37ecf`. Precursor hashes identify the frozen analytical versions; linked repository copies may have the declared portable-citation and provenance changes and the explicitly reproduced scalar estimate in Section 3.
