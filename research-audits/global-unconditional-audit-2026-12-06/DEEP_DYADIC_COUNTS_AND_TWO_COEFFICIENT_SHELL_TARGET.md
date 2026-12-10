# Deep dyadic counts and a precise finite-shell arithmetic target

Analytical use-audit, 10 December 2026. The new deep-dyadic formulas are genuine forward count evaluations in their stated ranges. This note imports those formulas and checks an attempted low-shell recovery by forced similarities, gives an explicitly occupied affine coset in the eventual zero range, and specifies two same-grade coefficients that would certify a concrete finite-shell division. It neither reproves the modular primary theorem nor asserts a lower bound against other arithmetic or quantum algorithms. No mathematical execution or publication change is used.

## 1. The imported range and exact cancellation under similarities

Let L be positive integral unimodular, of ordinary dimension D=rn divisible by8, with dyadic n>=2 and mark J of minimal polynomial X^n+1. Write i=J^(n/2), so q((1+i)x)=2q(x). Put K0=ceil(log_2(D/8+1)). The imported zero-address formula applies to a J-stable M with 2^a L subset M subset L at grade g=2^s m, m odd, to precision 2^h once

    s >= 1+2a+h K0.                                      (1)

Its normalized answer is an explicit Eisenstein divisor sum depending on D,n,m,h, not on the ideal class or the physical orientation of M. The normalization is the actual free root-action order 2n. Nonzero addresses have a separate eventual-zero theorem; that is not an emptiness theorem.

Take M_j=(1+i)^j L, j>=0. Multiplication by (1+i)^j is a bijection from L to M_j and multiplies every squared grade by 2^j, preserving root-orbit counts. The least integer a with 2^a L subset M_j is ceil(j/2). Indeed (1+i)^2=2i gives containment; the indices 2^(aD) and 2^(jD/2) force the reverse inequality. Consequently applying (1) and dividing the resulting word or grade by this forced similarity requires

    v_2(g/2^j)=s-j >= 1+h K0+(j modulo2).                (2)

Raising the grade by a large j therefore does not make an unknown lower-grade coefficient enter the formula's range. For an odd target grade, it never does so. This is an exact compatibility calculation, not a statement about choosing a different metric, sublattice or equation.

The same holds up to one parity bit starting from an existing J-stable M_0. Let a_0 be its least dyadic containment exponent and a_1 that of (1+i)M_0. Then a_0<=a_1<=a_0+1. For j=2u+epsilon, the least exponent is u+a_epsilon, so the pulled-back condition is s-j>=1+2a_epsilon-epsilon+h K0. Relative to the original M_0 threshold, the change is at most one, irrespective of u. No repeated deepening accumulates a low-grade gain.

All physical bases and output words retain their written heights. In particular forming a basis of (1+i)^j L has coefficients with O(j) additional magnitude bits, and writing a word at a huge grade carries its actual coordinate cost. A succinct forward specification of a power of two is not a succinct output word.

## 2. A physically occupied address with an eventual zero answer

There is a direct free-source control with no numerical fixtures. Let L=R=Z[zeta_(2n)], n>=16, with q0 the coefficient norm, and set

    x0=1+zeta+zeta^2+zeta^4,       C=x0+2R.              (3)

Here q0(x0)=4 and v_pi(x0)=1. For example the defining polynomial has a simple zero at X=1 modulo2, so its pi-valuation is exactly one. For every s>=2, Lagrange's four-square theorem gives integers u_0,...,u_3 with sum u_j^2=2^(s-2)-1. The disjoint power-basis supports then give

    x=x0+2 sum_(j=0)^3 u_j zeta^(5+j) in C,
    q0(x)=4+4 sum_j u_j^2=2^s.                            (4)

Thus this same nonzero address is occupied at EVERY displayed dyadic grade. This is an existence control; no unpriced algorithm for finding the four-square representation is used in a recovery claim. Since 2R=pi^n R and v_pi(x0)=1, its address orbit has size n and its stabilizer has order two. The physically positive normalized count is therefore an integer after division by2.

For this source the arbitrary-address theorem has a=1, N=16 and w=n/2. It asserts that the count in (4), normalized by its stabilizer, is zero modulo2^h whenever s>=h(1+128n). This is fully compatible with occupancy: the positive integer is divisible by2^h. Hence even arbitrarily high allowed output precision in that eventual range cannot by itself turn a zero answer into an empty-coset certificate. Other operations on the actual input are not excluded.

Within their stated ranges, queries to the stabilized formulas can be replaced exactly by their explicit parameter arithmetic. For m=1 this is deterministic polynomial bit work; general m retains the supplied-factorization or quantum-factoring cost. This replacement says only that these particular answers do not supply additional class-dependent low-shell data. It does not remove the information in the written Gram, ideal, or unstabilized coefficients, and is not an algorithmic impossibility statement.

## 3. Two same-grade coefficients would certify the desired division

Now let I bar(I)=R be canonical unary, n>=16, t=n/4 and B=n/8. Put M_-=pi^(t-1)I and M_+=pi^t I. Both are root-stable. Define the exact nonnegative integer

    E_I(B)=(# {x in M_-:q0(x)=B}
             -# {x in M_+:q0(x)=B})/(2n).               (5)

This counts the root orbits in the next nonzero valuation layer. The known prescribed-shell theorem gives occupancy of the parent shell, but does not compute (5). If E_I(B)=0, every actual parent-shell word belongs to M_+. Hence the explicitly acquired coefficient ideal pi^(-t)I^(-1) is R-valued on that finite shell. This is an index-two enlargement of the whole-source linear coefficient ideal pi^(-(t-1))I^(-1). It is a specific valid coefficient submodule, not necessarily the complete shell dual or a useful vanishing equation. If E_I(B)>0 it certifies the existence of an excluded-layer word, but does not produce one without an additional self-reduction or readout.

There is a POLYNOMIAL precision budget for deciding this exact containment. Canonical integrality gives mu(I)>=1. Disjoint balls of radius1/2 around lattice points in q0<=B lie in the ball of radius sqrt(B)+1/2. Thus their number is at most (1+2sqrt(B))^n. The explicit integer

    H=1+n ceil(log_2(1+2 ceil(sqrt(B))))                  (6)

has 0<=E_I(B)<2^H and is O(n log n) at B=n/8. Consequently TWO normalized zero-address coefficients at the SAME original grade B, each modulo2^H, determine E_I(B) exactly by subtraction and its unique nonnegative representative. If an evaluator instead returns ordinary theta coefficients, request H+log_2(2n) bits and perform the exact division by2n before reduction. The additional normalization precision is essential and remains polynomial. The ideals M_-,M_+ and their coefficient inverses are written by polynomial-bit ideal/Gram operations; no shell witnesses or packet-boundary list are required for this conditional certification.

This identifies a narrowly testable arithmetic operation: acquire those two low coefficients to the precision (6). It is NOT furnished by the deep stabilized formula. For both sublattices the least ordinary dyadic containment exponent is a=1. Here v_2(B)=log_2 n-3 and K0=log_2 n-2. Already at h=1, condition (1) requires log_2 n+1, four powers of two above the target. Scaling and dividing cannot repair this mismatch by (2). At precision H the gap is larger. By the separately reviewed central-coefficient calculation, the first bit of (5) is exactly C_mid. Its general input-dependent acquisition remains open in the present work.

## 4. What the forward count formula does and does not replace

The exact-grade packet composition acquires the entire ordinary polynomial value module using actual rows, integer HNF joins and measured boundary/leaf prices. A count modulo2^h is not a substitute for those rows: zero can mean a nonempty multiple, and a scalar count does not identify polynomial values. Formula (5) is a useful exception in scope, because a particular linear containment is equivalent to one nonnegative cardinality difference. If the two same-grade coefficients were acquired, the containment could be certified without the full module; the current stabilized evaluations do not acquire them. Nonlinear value-module reconstruction or a witness after a positive difference has its own additional contracts.

Even a successful test in (5) concerns the parent shell at its prescribed grade. A shortest original I-word need not belong to that shell or subideal. The known near-minimum interpretation on a supplied high-minimum family is not exact minimum retention. Any recovery procedure must retain the original target when it changes grade, source or metric. No root-sampling or uncertainty penalty is invoked here.

Source pin: [BINARY_PRECISION_AT_ARBITRARY_DYADIC_ADDRESSES.md](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/BINARY_PRECISION_AT_ARBITRARY_DYADIC_ADDRESSES.md) was copied before review, then hashed and freshly FULL-read, SHA256 `488c7d243ad09800e8dace2010e3b55279b877e64b52fe739d3b48833d239374`. Its modularity, U2 and Buzzard-Kilford primary contracts are under the separate root/proof reviews; the present note imports its two forward guarantees and independently proves their consequences (2)-(6). The precise central dependency is [CENTRAL_DYADIC_DISCRIMINANT_GAUSS_SUMS_AND_MIDDLE_COEFFICIENT_DEPENDENCY.md](CENTRAL_DYADIC_DISCRIMINANT_GAUSS_SUMS_AND_MIDDLE_COEFFICIENT_DEPENDENCY.md), SHA256 `202e475817efbc46ab313899cc5f89cfe3302cd8594ab178d4c64a91245bd6f7`, retained FULL-reviewed. The exact finite-shell module interface is [EXACT_DYADIC_SHELL_POLYNOMIAL_VALUE_MODULES_ON_PRICED_PACKET_TREES.md](EXACT_DYADIC_SHELL_POLYNOMIAL_VALUE_MODULES_ON_PRICED_PACKET_TREES.md), SHA256 `2689329073f264316bb88e860c969238a5fcba894a36153b145ad1aeb8bd4a79`, all-four complete-content PASS. The [free-shell index gain and original-minimum guard](PRESCRIBED_DYADIC_SHELL_AND_FREE_SOURCE_VALUE_MODULE_GAIN.md) are retained from SHA256 `3d6ead16c1edfcf237e332e25aa7d550d92e6182ed2a29aaa8c1b5f6d8db6c97`. No numerical example or executable fixture is used as evidence.

Reviewed private precursor: SHA256 `5c0837c0e463efefeb1af68aa78990f489e4891833a95faa2e40b525af84f5be`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
