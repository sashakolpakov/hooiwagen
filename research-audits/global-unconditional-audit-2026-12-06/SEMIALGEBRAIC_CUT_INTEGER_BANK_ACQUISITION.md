# Exact integer-bank acquisition on supplied semialgebraic reading cuts

Research audit, 2026-12-09. Root requested removal of the proper-cut coefficient-box gap in the published direct-sharp and affine-orbit reading interfaces. Proof auditor supplies the simultaneous evaluation sampling and convex sign-branch composition below. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used.

## 1. Written input and the exact operation

Supply an actual arithmetic source and v>=1 written polynomials g_1,...,g_v whose values on that source are PROVED algebraic integers in one specified number field K. An empty bank is a direct no-nonzero-image case. The declared ordinary bank is Lambda=sum_j Z g_j, or the image of any supplied ordinary integral coefficient rows after substituting those rows as the g_j. Charge the entire written list, its original integral lifts and its integrality interface. Independence over Q, R or K is not assumed. This theorem acquires neither a complete coefficient module nor an occupied-source image.

Supply finitely many real reading channels nu. Each has a Boolean polynomial domain D_nu(u) in at most s>=1 real variables and polynomial real/imaginary evaluation rows A_nu,j(u), B_nu,j(u), for 1<=j<=v; a zero-variable channel may be padded with a dummy variable. All coefficients in this ENCODED interface are rational. Algebraic input is permitted by including its primitive-element equation and isolating interval among the domain guards and variables, exactly as in the published common-field interfaces. One must charge a common written field or another explicitly supplied bounded-variable rational encoding; unrelated algebraic coefficient fields do not acquire a free compositum. Different embeddings and chart labels are finitely many channels, not separate simultaneous quantifier blocks.

The channels must represent the claimed reading images EXACTLY. For every actual source word to which the eventual zero certificate is applied, every embedding of its g-values must occur in its corresponding channel. Redundant chart preimages are harmless. The domains may be disconnected, open, closed, lower-dimensional, finite, or unbounded; no interior, volume, coercivity, compactness or occupied point is promised. Let M>=v+2 bound the channel count, total predicate/evaluation-polynomial count and Boolean description size; let Delta>=2 bound numerical polynomial degrees, and beta the ORIGINAL coefficient bit height together with all written arithmetic and encoding data. Dense expansions in the s variables are charged.

For a in R^v define

    U(a)=sup_(nu,u in D_nu)
          [(sum_j a_j A_nu,j(u))^2+(sum_j a_j B_nu,j(u))^2].       (1)

The operation returns an integer vector a whose restriction is NONZERO on at least one channel and U(a)<1, or proves that no such vector exists in the supplied ordinary bank. Empty channels and an everywhere-zero bank image are detected and returned separately as geometric/no-nonzero-image outcomes. They do not certify that the unbounded arithmetic source is empty. A successful vector is lifted using its original integer combination. At every covered source word its field value is zero: otherwise all conjugates have modulus below one while its nonzero algebraic-integer norm has absolute value at least one.

## 2. Why a rational coercive Gram is not the general solution

Even rational semialgebraic cuts can have irrational real identity directions. On the cut y^2=2, y>0, the bank {1,y} has no nonzero rational identity, but the real identity direction (-sqrt(2),1) makes the coefficient set |a+b sqrt(2)|<1 unbounded. It contains arbitrarily large integer vectors as well. Thus quotienting the genuine rational identities alone need not leave a positive definite evaluation Gram or a containing box. Lower-dimensional cuts cannot silently inherit the positive-radius sphere/cap coercivity theorem.

The construction below keeps the original integer variables and excludes identities by acquired linear sign tests. It does not replace the ordinary lattice by an irrational quotient, a saturation, or a dense real coefficient space.

## 3. Joint acquisition of finitely many separating evaluations

Let E be the union, over all actual channel points, of the real vectors

    (A_nu,1(u),...,A_nu,v(u)) and
    (B_nu,1(u),...,B_nu,v(u)) in R^v.                         (2)

Its real span has dimension r<=v. A maximal independent family e_1,...,e_r chosen FROM E separates exactly the bank restrictions: a polynomial combination vanishes on every channel if and only if e_i.a=0 for every i. These are evaluation functionals, not source words and not candidate minima.

Here is a priced exact acquisition, without adaptive algebraic extensions. For q=v,v-1,...,1, enumerate the channel and real/imaginary labels of q rows and a q-column minor. The number of choices is at most (2M)^v 2^v per q. In q independent tuples of at most s variables impose their actual domain predicates and require that this minor is nonzero. This is one rational semialgebraic sampling problem in at most qs variables, with degree at most q Delta. Its nonzero-minor predicate is a Boolean disjunction of strict signs. Expanding the determinant and the input polynomials costs (M Delta)^{poly(v+s)} and multiplies original bit height by only a dimension/degree factor.

Test these problems in descending q and take an actual point from the first feasible one. If none is feasible, all evaluation rows are zero; domain emptiness can independently be tested by the same sampling interface. If q=r succeeds, no possible evaluation row lies outside their span, since otherwise r+1 independent rows would exist and a preceding minor test would have succeeded. Therefore this family is COMPLETE for detecting identities, including identities on a proper algebraic component selected by inequalities.

Use Corollary 2.3 of the primary cited in Section5 on the WHOLE q-tuple. It returns a single real algebraic primitive eta, its irreducible polynomial and identifying data, and rational polynomial expressions for ALL sampled coordinates in eta. The degree and bit size have bounds

    deg(eta) <= (v Delta)^{O(vs)},
    sample bit size <= (beta+1)(v Delta)^{O(vs)},              (3)

up to harmless M and written-expansion factors in the running time. Each e_i is obtained by substitution and reduction in this ONE field. Root isolation, rational denominator clearing and exact sign checks have polynomial cost in the acquired degree and height. No compositum of separately sampled fields is formed. All failed rank tests and all chart/minor choices are charged. The same primary permits arbitrary Boolean predicates and returns actual algebraic points, not merely limiting boundary points of the domains.

## 4. Convex sign branches and a strict uniform bound

If r=0 there is no nonzero restriction. Otherwise define, for i=1,...,r,

    C_i={a in R^v: e_i.a>0 and
          there EXISTS rho with 0<rho<1 such that
          for EVERY channel point,
          (sum a_j A_nu,j)^2+(sum a_j B_nu,j)^2 <= rho}.       (4)

This is exactly {e_i.a>0,U(a)<1}. In particular the rho quantifier, rather than pointwise strict inequalities alone, enforces the UNIFORM strict bound even on a nonclosed or unbounded domain. It requires no supplied numerical margin. Each C_i is convex: a pointwise squared modulus is a convex quadratic in a, and a convex combination of two witnesses rho_1,rho_2 supplies a witness below one for the combined coefficient vector. The sample condition is a linear halfspace.

The finite union of these branches, together with its negative, covers every integer vector giving a nonzero restriction and U(a)<1. Indeed one e_i.a is nonzero; if necessary replace a by -a, which remains in the same ordinary bank and preserves U. A zero polynomial on every channel belongs to none of the branches, regardless of whether its real coefficient direction is rational. No separate identity-kernel acquisition is needed.

Write e_i.a as a rational polynomial in the one primitive eta. Its unique-root guard consists of its minimal polynomial and rational isolating interval. Formula(4) is expressible with free variables a, one existential real variable rho, and ONE universal block (eta,u) of size at most s+1. Under the eta guard impose e_i.a>0; for every channel guard impose its squared-modulus inequality. The finite channel conjunction uses the SAME u variables, padding unused variables if necessary. The conditions 0<rho<1 apply independently of the guards. An irrelevant eta value or an empty channel creates no false witness. Complete predicates are cleared by positive rational denominators, preserving both thresholds and signs.

The algebraic sample's degree enters numerical formula degree through(3); it is not an exponent on beta. The branch formula has two real quantifier blocks of sizes 1 and at most s+1. The original coefficient variables are the only integer variables. Equality U=1 is correctly rejected, and arbitrarily small positive strict slack is accepted if an integer witness exists.

## 5. Primary contract, fixed original heights and failures

The operative primary is Khachiyan--Porkolab, Integer Optimization on Convex Semialgebraic Sets, DCG23 (2000),207--224, https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf . The original formula(1) permits Boolean predicates and quantifier blocks. Corollary2.3, printed page212, gives the single-primitive algebraic sampling and explicit degree/height bounds used in(3). Theorem1.1, page208, bounds a small optimal integer witness WITHOUT a boundedness hypothesis. The immediately preceding fixed-zero-objective observation reduces integer feasibility to that theorem. Theorem1.2 supplies the corresponding convex integer algorithm. These passages, Proposition2.2, and the discussion of unbounded sets were directly reopened and read.

Apply this interface to every C_i with one additional objective coordinate fixed to zero. It returns an integer witness or proves infeasibility, although C_i may be unbounded or have irrational recession directions. A conservative complete cost and output-bit bound is

    (M Delta)^{poly(v+s)} (beta+1)^C,                       (5)

with an absolute ORIGINAL-height exponent C. Indeed the simultaneous sampling degree/height multiplier is (v Delta)^{O(vs)}; the primary integer-search bound is l^{O(1)}(m d)^{O(k^4) product O(n_j)}, here k<=v+1 and block sizes 1,s+1. Substituting(3) preserves(5). Boolean formula evaluations, original bank lifts, failed rank branches, empty domains, infeasible sign branches and exact output verification are included. Theorem1.1 provides a small feasible witness when any exists; it does NOT assert that all feasible coefficient vectors lie in a bounded box.

For v,s polylogarithmic and log(M Delta) polylogarithmic in n, the dimension/degree factor is quasipolynomial; the exponent of original beta stays fixed. At fixed v,s and polynomial numerical M,Delta it is polynomial. Earlier arithmetic used to supply the integral rows keeps its separately stated cost/error contract. The geometric acquisition and integer search here are deterministic classical operations. There is no numerical inverse cut thickness, coefficient margin, or unknown strict slack.

## 6. Composition with existing oriented and signed references

The operative published antecedents are [DIRECT_SHARP_INTEGER_BANK_RELATION_ACQUISITION](DIRECT_SHARP_INTEGER_BANK_RELATION_ACQUISITION.md) and [AFFINE_ORBIT_BALL_READING_PROJECTION](AFFINE_ORBIT_BALL_READING_PROJECTION.md). They already price common-field Boolean coefficient bodies and exact low-reading charts. The new step is removal of their coefficient-box requirement on a supplied proper cut by using acquired separating evaluations and the UNBOUNDED primary theorem. No new general convex-integer algorithm is claimed.

For the oriented-ball charts, append the written cut predicate in the SAME readings to each exact chart guard. Their s=d+2 variables are theta,lambda,r; the r=0 point is a separate channel. The chart multiplier may be unbounded. Their exact output union suffices for(1)--(4), and the additional cut need not contain an interior ball or have the original sphere identity ideal. Charge all chart predicates, substitutions, common-field encoding and numerical degrees in M,Delta. A cut requiring further physical readings must first have those readings included in a valid exact chart interface; there is no free elimination in n source coordinates.

Where the published recession gate passes, including the [signed-base encoder](SIGNED_BASE_ENCODER_ORBIT_RECESSION.md)'s stated Fourier-plus-code setting, ball and exact-sphere READING images agree. Any supplied condition depending only on those preserved readings retains that set equality. Thus the present theorem prices its proper-cut integer-bank search. Substitute a fixed energy grade before asserting a reading-only comparison; a varying-Q condition or an extra unpreserved score does not inherit the gate. The signed encoder's source, membership and rational-value readout hypotheses remain unchanged.

All arithmetic integrality remains WHOLE-SOURCE integrality of the supplied rows; actual source conditioning or image formation must be supplied under its own proved contract. A successful relation has the exact strict uniform bound and original integral lift. A finite original-word reader must still be independently valid for that relation, reference and encoder. Failure proves only nonexistence in this bank on this specified geometric cut. The theorem provides no occupied cut, minimum-bearing cover, uniformly passing bank, geometric-mean replacement, hidden low-rank full field module, or unrestricted SVP algorithm.

Author FULL final repository-copy readback through(5), Sections1--6: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
