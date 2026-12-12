# A growing-minimum family: full-sphere failure and calibrated cap capture

Analytical audit, 2026-12-09. Root requested actual capture evidence for the conditioned mixed bank, beyond a supplied minimum or a tower solver. Results auditor derived the exact two-column failure and a powered proper-cap certificate; proof auditor independently checked the local coefficient argument and the direct cap bound. Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (7), Sections 1–6: all PASS. No mathematical execution is used.

## 1. An explicit input family and its complete minimum shell

Let n>=8 be dyadic, K_n=Q(zeta_(2n)), R_n=O_Kn, and use the supplied ordinary coefficient chart. Put F_2=1 and F_t=(4+zeta_(2t))F_(t/2) for t=4,8,...,n, with the usual field inclusions. The input module is R_n, with invariant integral energy q_n(x)=q_(0,n)(F_n x), where q_(0,t)=Tr_(K_t/Q)(x bar(x))/t at each degree t. Set L=log_2(n/2), alpha=F_n bar(F_n), and

    mu=17^L,       m0=9^L,       alpha_sigma>=m0.          (1)

These are input-derived quantities, not supplied hidden winners. Indeed write x=x_0+zeta_(2t)x_1 over the half-field. A pure block has energy17 q_(t/2)(x_j). Two nonzero blocks have energy at least9(q_(t/2)(x_0)+q_(t/2)(x_1))>=18 mu_(t/2), strictly above17 mu_(t/2). Induction from the Gaussian ring proves that the complete minimum shell consists of the2n roots of unity, each at energy mu. The embedding lower bound in(1) follows from |4+zeta|>=3 at every layer.

For g_n=(det G_n)^(1/n), multiplication gives g_t=(4^t+1)^(2/t)g_(t/2). Therefore

    mu/g_n=(17/16)^L product_(t=4,8,...,n)
                           (1+4^(-t))^(-2/t)
           =Theta(n^[log_2(17/16)]).                      (2)

The product is bounded above and below by positive absolute constants. All coefficients and the written Gram have polynomial bit height, since there are log_2(n/2) factors of fixed coefficient sum5. This family is already recorded in the concurrent manuscript `research-audits/dyadic-single-row/LAGUERRE_VALUE_COSETS_AT_LARGER_RADII.md`, under its larger-constant discussion; the elementary family proof needed here is reproduced above. Its audited source SHA256 is745b65b043348bff8f7910a0da6566652ec88a24e71cda5eace40a90ef6cb26f. That unpublished, unbundled manuscript is attribution, not an omitted theorem dependency. No hidden marked-chart recognition is asserted here.

## 2. A paid residue branch with exact two-column arithmetic

Put tau=sigma_(-3) and W(x)=x^3 tau(x). Every root of unity has W=1. Choose j with M=3^j>mu and M<=3mu. CRT gives a reduced progression p=5 modulo2n and p=1 modulo M. Its positive least representative is1+kM with k>=1, so every positive prime in it exceeds mu. The effective least-prime theorem used in [IDEAL_INTERVAL_DESCENT](IDEAL_INTERVAL_DESCENT.md) supplies such a prime by a polynomial numerical scan: the modulus2nM is polynomial in n. Thus all p residue classes are a paid polynomial-size portfolio. Consider its nonempty branch A={x in R_n:q_n(x)=mu modulo p}, which contains1.

The residue degree at p is f=n/2, with two conjugate primes P,bar(P). The multiplier alpha is a unit at p. To check the latter, p=5 modulo8 implies that the2-part of ord_p(4) is at most2, because4 is a square and v_2(p-1)=2. An equality4^t=-1 modulo p for dyadic t>=4 would force order exactly2t, a contradiction. None of the factors4^t+1 in the norm of F_n is divisible by p.

At P identify the two unramified degree-f factors by conjugation. Original coordinates are (a,u) in O^2, the energy is a unit trace pairing (2/n)Tr(alpha_P a u), and the tag component is a^3 tau(a). Every nonzero residue a permits u at energy residue mu. The two automorphisms sigma_p and tau generate the same cyclic decomposition group; write tau=sigma_p^h with odd1<=h<f. The kernel of a->a^(3+p^h) on the residue units has size at most min(p^h+3,3p^(f-h)+1)<=4p^(f/2). Hence the allowed a's supply at least(p^f-1)/(4p^(f/2))>2 distinct tag residues for n>=8 and p>=5. Fix two unit lifts with distinct tags. Their2-by-2 value matrix on{1,W} has unit determinant. Continuity from actual A-words, dense in the local congruence source, then proves separate integrality of both coefficients at P; the conjugate prime is identical.

At EVERY rational prime l!=p, the subset1+pR_n of A is dense in R_n tensor Z_l. Evaluation at local0 and1 forces separate integrality there too, since W(0)=0 and W(1)=1. The reverse inclusion is immediate. Consequently the COMPLETE conditional coefficient module is

    {a+bW:a,b in K_n, a+bW integral on A}=R_n+R_n W.      (3)

This is a full global equality, not merely a local p calculation or a chosen sublattice. All small-degree exclusions are explicit: this argument and the remainder of the note are stated only for dyadic n>=8.

## 3. The full-sphere two-column test cannot pass

Use normalized angular measure on q_n=mu and its compatible K-Hermitian mean Gram. Any relation that vanishes at the actual minimum1 has a+b=0. By(3), its coefficient ray is b(W-1), b in R_n. Global complex-phase invariance of q_n gives E W_sigma=0, because tau fixes i and W has holomorphic phase degree4. Thus its squared local mean is |sigma(b)|^2(1+E|W_sigma|^2). Every nonzero integral coefficient ideal in this ray has squared normalized determinant scale strictly above1: its ideal norm contributes at least1, and every factor1+E|W_sigma|^2 exceeds1.

If a first filtration term passed the whole-sphere strict point-factor test, integral evaluation would force that entire term into this ray. Its rank is then one and its scale is above1, a contradiction. Thus the complete selected bank{1,W} does not pass, despite its known readable minimum equation W=1.

There is also a sharp continuous obstruction for this ray: the REAL coefficient vector x=(1+i)/sqrt(2) has q_n(x)=mu and W(x)=-1. It is a real scalar combination of1 and i, not an assertion of an original lattice word. Every nonzero b(W-1) evaluates there to the nonzero algebraic integer-2b. Therefore no strict continuous field-value or field-norm bound can certify this ray on the whole sphere. This statement excludes neither larger W degree nor genuinely mixed Q/W spans, nor a proper angular cap.

## 4. An acquired proper cap with a constant direct margin

Use the PUBLIC input word1 to define the integral real linear reading ell(x)=<1,x>_q. Set the original outer cap C0=mu, c=2mu, let E be the least power of two with E>=128mu^2, and put epsilon=1/E and Q=q_n+epsilon(c+ell)^2. Original Q-values are dyadic. On q_n<=mu, Cauchy gives |ell|<=mu, so0<Q-q_n<=9mu^2/E<=9/128<1/8. No earlier injective-encoder theorem is invoked; the final reader will use W, not inversion of Q.

After the residue-grade certificate fixes q_n=mu, set

    r0=m0/(512n),       C=mu+epsilon(mu+r0/2)^2.           (4)

On this sphere c+ell>=mu>0 and q_n(x+1)=2(mu+ell(x)). Therefore the cutoff Q<=C is EXACTLY q_n(x+1)<=r0. It is a genuine positive-area spherical cap centered at-1 after whitening. Its normalized angular height h=1-cos(alpha_cap) is r0/(2mu), and

    h=(9/17)^L/(1024n)>h0=1/(512n^2).                   (5)

Indeed9/17>1/2 and2^L=n/2. For delta=x+1 in this cap, q_n(delta)>=2m0|sigma(delta)|^2/n, so every embedding has |sigma(delta)|<=1/32. Expanding the four factors in W(-1+delta) gives

    |sigma(W(x)-1)|<=(33/32)^4-1<1/4                    (6)

at every REAL cap point and every embedding. Since W-1 is integral on all R_n, this is an actual strict field-zero certificate with constant margin on the stated domain. All cap heights and inverse thicknesses are polynomial in n. In particular this is not an inverse-gap search hidden in original written height.

## 5. A polynomial-degree, native-rank-one passing test

To pass the explicit cap mean/point-factor test as well, supply the single numerator F_k(Y)=(Y-1)^k with k=4n^2. Its physical degree is T=4k and its native K-rank is one. It is not an identity on the real cap. Its complete conditional coefficient ideal contains R_n, because F_k(W) is integral everywhere. Equation(6) bounds every local cap mean square by16^(-k).

The independently reviewed [SPHERICAL_CAP_POINTWISE_FACTOR](SPHERICAL_CAP_POINTWISE_FACTOR.md) proof supplies the rational evaluation factor A=8(n-1)(4096T^2/h0)^(n-1). Here

    A=8(n-1)(2^29 n^6)^(n-1)<2^(8n^2),
    A*16^(-k)<2^(-8n^2)<1.                              (7)

For n>=8, use log_2 n<=n/2,29<=4n and log_2(8n)<=n to verify the first inequality. The constant scalar metric16^(-k) is an EXPLICIT rational compatible positive upper Gram for this one numerator, justified by(6); no cap moment computation is needed to acquire it. Integral coefficient enlargement can only reduce its rank-one determinant scale. Thus the first-term strict test with factor A passes. An acquired cap mean upper Gram bounded by twice the true mean also passes by the same displayed margin. The direct certificate and this determinant test are separate from merely observing the minimum shell.

The ONE-quadratic residue acquisition computes the complete coefficient module for this written output with polynomial numerical p,k and downward-closure cost; the generic q,ell,x,tau(x) realization has O((k+1)^4) columns, although this pure-W specialization needs fewer. Native rank remains one. Expanded binomial coefficients, the rational upper metric, all input ideals and their normal forms have polynomial original-height cost. All p branches and unsuccessful grade tests are charged; no occupied-shell oracle is used.

The returned equation (W-1)^k=0 is equivalent to W=1. Existing exact quartic inversion lists the2n roots of unity. Filtering original membership, q=mu and Q<=C retains-1. In fact r0<mu and the already proved family minimum show that q(x+1)<=r0 has no other original shell word. Thus the example does not disguise a new discovery of its known minimum.

## 6. Exact scope and provenance

This gives a supplied-chart, input-derived family with growing mu/g, an acquired paid residue portfolio, and an explicitly PASSING readable member of the new cap-conditioned bank. The score was deliberately centered at the obvious input word1 that the family theorem proves minimal. It is not a method for finding an unknown winning center on arbitrary inputs, not a theorem for every draw of the coarse/fine encoder, and not evidence that genuine mixed cross terms are uniformly adequate. The positive example uses the pure-W subspan and powering plus the proper angular cap; the failure in Section3 uses the full sphere and only degree one in W.

Operative existing inputs are [QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES](QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES.md) for actual conditional arithmetic, [ROTATION_INVARIANT_QUARTIC_TAG](../../ROTATION_INVARIANT_QUARTIC_TAG.md) for exact W-fibre readout, and the effective prime-search bound cited and reproduced in [IDEAL_INTERVAL_DESCENT](IDEAL_INTERVAL_DESCENT.md). The published [spherical-cap factor](SPHERICAL_CAP_POINTWISE_FACTOR.md) reproduces its proof from [Erdelyi's Theorem2.11](https://people.tamu.edu/~terdelyi/papers-online/BPICA.pdf#page=7). Neither unknown-source capture nor a global exact-SVP result follows from the calibrated example.

Review record: Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (7), Sections 1–6: all PASS. No mathematical execution is used.
