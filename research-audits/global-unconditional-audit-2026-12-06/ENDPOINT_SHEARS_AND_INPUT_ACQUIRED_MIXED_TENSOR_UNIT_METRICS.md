# Endpoint shears and input-acquired mixed tensor unit metrics

Alexander Kolpakov — Advent 2026

This note constructs a nonannihilating change of the pure tag polynomial on the SAME actual congruence value lattice. The original Gram alone determines the reference tensor form and an arbitrarily large integer shear. Every original minimum is retained, including genuine mixed tensor words. This is a precisely recognized isometric family, not arbitrary hidden GL_N(Z) recognition or unrestricted metric supply.

## 1. The recognized original-input family

Let N=8^t with t>=2. Index coordinates by {1,...,8}^t in the usual lexicographic product order, and let

    a=(1,...,1),  b=(8,...,8),  D=24^t,
    T_tau=I+tau e_a e_b^T,   tau in D Z,
    G=T_tau^(-T) G_0 T_tau^(-1),
    G_0=C_1 tensor ... tensor C_t.                     (1)

Each C_i is a positive even integral rank-eight Gram with determinant between one and eight. All data on the right are to be acquired from the bare original positive integral Gram G; neither tau, the factors nor a minimum is supplied. Since (e_a e_b^T)^2=0, T_tau has integer inverse T_(-tau) and determinant one. Consequently G is integral and has the same determinant and minimum as G_0.

The prior elementary rank-eight theorem gives mu(G_0)=2^t, every G_0-first is a pure product of factor roots of norm two, and

    mu(G)/(det G)^(1/N)>=N^(5/24).                     (2)

Here and below 'pure' refers to the written product-coordinate tensor structure. Nonzero tau produces genuine mixed firsts whenever all (C_i)_(8,8)=2, as proved in Section5. The algorithm accepts the general family (1); that extra diagonal condition is an optional explicit mixed-word certificate.

## 2. Recognition without a supplied shear or winner

Put m=N/8>=8 and partition G into 8 by 8 blocks of size m. In (1), only the global row and column b differ from G_0, since

    G=G_0-tau(E_ba G_0+G_0 E_ab)
             +tau^2 (G_0)_aa E_bb.                    (3)

In particular the top-left m by m block is unchanged. Take its positive content g and set B=G_11/g. For every block (i,j), its internal (1,1) entry also avoids the global index b, including block(8,8), because m>=8. Thus form the candidate

    c_ij=G_[(i-1)m+1,(j-1)m+1]/B_11.                  (4)

Require all c_ij integers and C_1=(c_ij) positive even integral of determinant at most eight. Apply the exact written-order factor test from the preceding theorem to B, and reject on failure. It uses primitive block content and exact scalar-block equalities recursively, with only positive/even/determinant tests at rank eight. This recovers candidates C_2,...,C_t and G_0=C_1 tensor B. Finally set

    tau=((G_0)_ab-G_ab)/(G_0)_aa                       (5)

and require tau integer, tau divisible by D, and the complete equality (3). Reject any failure. On a true input (1), every factor and every remaining tensor block has content one, so the first block content is exactly (C_1)_11; hence B and (4) recover the intended factors. Formula (5) recovers tau. Conversely successful final verification proves exactly (1).

This is an input-only recognition algorithm with no numerical tau scan. Its arithmetic is polynomial in N and the original written bit length beta. The recovered blocks and rational quotients have polynomial binary height; arbitrary binary size of tau is charged through that height. The restriction t>=2 is necessary for this particular untouched-entry argument; no claim about the t=1 extraction formula is made. If tau is nonzero, G itself cannot satisfy the same written-order tensor form: its untouched first block and block first entries would reconstruct G_0, whereas (5) gives G_ab!=(G_0)_ab. No general hidden-chart recognition is inferred.

## 3. A dictionary automorphism that preserves the actual source

Use the selected cubic feature map from the rank-eight source,

    Psi_(A,B,C)(X)=X_A X_B X_C,
    A<=B<=C coordinatewise,     P=120^t.               (6)

The dictionary consists of all multichains of length three in the coordinate product order. The coordinate a is below every coordinate, and b is above every coordinate. Substituting X_a+tau X_b for X_a in any dictionary monomial replaces some copies of a by b; after reordering, the resulting triple is still a multichain. Therefore exact polynomial expansion gives

    Psi(T_tau X)=U_tau Psi(X),
    U_tau integral, U_tau^(-1)=U_(-tau).              (7)

The inverse identity follows by composing the substitutions. Each cubic contributes at most four terms, with coefficients binomial(3,j)tau^j or the corresponding lower exponent, so U_tau is acquired with polynomial work in P and log(2+|tau|). It is a unipotent integer automorphism; no full ambient cubic dictionary expansion is required.

Let S be the full ambient congruence source acquired from G_0: it is the union of a_0+D Z^N over all pure seeds a_0=tensor_i z_i with q_(C_i)(z_i)=2 modulo12. Let Gamma=span_Z Psi(S), with the actual unsaturated image basis obtained by the prior exact degree-three Newton/HNF construction. Because tau is divisible by D, T_tau is the identity modulo D, and so

    T_tau S=S,
    U_tau Gamma=Gamma.                               (8)

Both inclusions use the inverse with -tau. The equality concerns the ACTUAL value lattice, not the tensor overmodule. In particular no new source residues or guessed minimum directions are needed.

## 4. Acquired oblique integral metric and complete retention

For each factor acquire the cubic kernel H_i from the preceding source, with pairing b_i(z,w)^3/6-q_i(z)q_i(w)b_i(z,w)/24, and put H_0=tensor_i H_i in the raw selected coordinates. The prior proof gives SPD and bilinear integrality on Gamma. Define

    H_tau=U_tau^(-T) H_0 U_tau^(-1),
    p_tau(X)=Psi(X)^T H_tau Psi(X)=p_0(T_tau^(-1)X).
                                                            (9)

This is an acquired rational SPD form integral on Gamma by (8). Explicitly, for an acquired actual basis V of Gamma, W_tau=V^(-1)U_tau V belongs to GL_P(Z). The actual matrix of (9) is W_tau^(-T)(V^T H_0 V)W_tau^(-1), an integer positive Gram. The difference from V^T H_0 V is therefore an acquired integer symmetric correction on the actual value lattice.

Every original G-first X has Y=T_tau^(-1)X a G_0-first. The prior purity theorem puts Y in S and gives p_0(Y)=1. Equation(8) puts X in the SAME S, and (9) gives p_tau(X)=1. This retains ALL original firsts without choosing a winner, a factor root or a minimum-bearing residue class. Conversely the exact genuine-unit locus theorem for p_0 gives

    {X in S:p_tau(X)=1}
      =T_tau{tensor_i z_i:q_(C_i)(z_i)=2 for all i},   (10)

which is exactly the original first shell. This use of the earlier envelope theorem is a proved polynomial-locus statement; it does not replace Gamma by its formal tensor envelope.

One complete readout is ordinary integral unit listing in (Gamma,H_tau), followed by the original signed cube tests, all selected-feature identities and q_G(X)=2^t. These filters reject false units and retain every first. There is also a polynomial classical route: acquire the factor envelopes Lambda_i=span phi_i(q_i=2 mod12)+24Z^120, list their fixed-rank units, keep only genuine root tags by the cube reader, form their products Y, and output T_tau Y. This is exactly the preceding factor algorithm followed by the acquired integer shear. It gives all firsts with at most2P outputs. The lattice U_tau(tensor_i Lambda_i) is an integral overmodule of Gamma for H_tau and supplies the same sound alternative; equality with Gamma is not asserted.

## 5. Explicit mixed units and the changed pure polynomial

Assume tau!=0 and all (C_i)_(8,8)=2. Then e_b is a G_0-first and

    X_*=T_tau e_b=e_b+tau e_a                          (11)

is an original G-first and belongs to S. It is NOT a pure tensor: the flattening separating the first site from the other t-1 sites has a 2 by2 minor equal to tau, up to sign, supported on the all-one and all-eight indices. Its rank is two. Thus (9) is a genuine integral positive metric on the unchanged actual Gamma with a mixed original unit tag.

This mixed vector is a consequence and a simple certificate, not an input to acquisition; the algorithm protects every first, including those it has not yet read. The optional diagonal tests and (11) merely demonstrate that the accepted class goes beyond pure words in the original tensor coordinates.

The earlier envelope theorem says p_0 has only pure genuine units on S. Since X_* is mixed and nonzero, p_0(X_*) is an integer at least two, while p_tau(X_*)=1. Hence H_tau-H_0 has nonzero quadratic value on Psi(X_*), so it does not annihilate that tag and does not lie in the same-p Veronese identity kernel. This is intentionally a CHANGE of the pure polynomial, not a purported escape from the same-polynomial purity theorem. It is exactly the source-preserving, nonannihilating oblique correction sought here.

## 6. Heights, scope and provenance

The value source, actual Newton/HNF acquisition and P-dimensional matrices have the already proved exp(O(log^2(2N))) poly(beta) cost, with a fixed original-height exponent. Expanding U_tau and U_(-tau) uses powers only up to three, so all additional coefficient heights are polynomial in beta and log N, even when |tau| is numerically enormous. Exact basis transport, positive-Gram verification and all original coordinate-cube tests have the same fixed bit-cost scope. The optional ordinary quantum unit call has P^O(log P) dependence and logarithmic failure amplification; its outputs are checked exactly. The factor-envelope classical route is polynomial in N,beta, with its stated fixed-dimension constants. No useful-address amplitude, unknown shell span, numerical tau enumeration or uncharged condition number enters.

The original form remains a known-to-the-algorithm, input-recognized isometric image of the structured reference. This supplies a concrete mixed-minimum family and an actual-lattice metric correction, including arbitrary binary shears and growing normalized minimum. It does not solve unrestricted SVP or arbitrary hidden tensor recognition. No larger shear group, extra low-rank family or perturbation promise is used.

The [rank-eight construction](RANK_EIGHT_SMALL_DETERMINANT_TENSOR_METRICS_WITHOUT_ROOT_SEARCH.md) and [integral tensor envelope](INTEGRAL_CUBIC_TENSOR_ENVELOPES_AND_COMPLETE_GENUINE_UNIT_PURITY.md) contain the full factor-purity, kernel, whole-source, actual-image and unit-reader proofs used above. This note adds the endpoint-chain substitution, untouched-entry recognition and original-input composition. The acquired shear changes the pure polynomial while preserving the actual source lattice.
