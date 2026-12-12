# Strict quotient cuts when a signed fit fails on an occupied cube

Let \(f(\epsilon)=f_0+\sum_{i=1}^s\epsilon_iw_i\), with independent signs and disjoint nonzero physical switch blocks. The fixed outside part \(f_0\) is also disjoint. Assume the cube has the original first-shell grade \(\mu\). On its actual paid chart the raw mismatch is
\[
                   \Delta(\epsilon)=c+\sum_i b_i\epsilon_i ,
\]
with integral \(b_i\), and a raw equality between two corners implies the same original prime syndrome. The named exact carry is \(\Delta=0\). These conditions hold on the scale-one occupied native cube in the replay.

## Why a low stacked support cut can give only the raw row

Every integer value of \(\Delta\), foreign or genuine, has at most two corners. If two nonantipodal sign strings give the same raw value, their nonzero half-difference is native. It uses a proper subset of the disjoint switch blocks, so its squared length is less than \(\mu\). If the fixed outside part has positive energy, even opposite sign strings cannot share a raw value. In particular the neutral and genuine band \(\Delta\in\{-1,0,1\}\) has at most six corners.

Any nonzero function given by a Boolean polynomial of degree at most \(D\) has support of size at least \(2^{s-D}\) over a characteristic-zero field. One induction uses the difference of the two slices in a coordinate on which the function depends. That difference is nonzero of degree at most \(D-1\), and each point in its support contributes at least one point to the original support. A coordinate on which the function is independent simply doubles its support.

Write the fitted vector as \(v=f+\Delta g\), allowing the constant part \(1\) in \(f\). A kernel row of the stacked penalized foreign moment matrix gives a polynomial
\[
                  P(\epsilon)=\sum_{j=0}^d\Delta^j a_j^{\mathsf T}v .
\]
It vanishes on every corner with \(|\Delta|\ge2\), by positivity of the penalized outer products. On expanding the fit it has the form \(P=a_0^{\mathsf T}f+\Delta G\). Let \(k\) bound the degree of \(G\). If \(2^{s-k-1}>6\), the support bound forces \(P\) to vanish on the entire cube. More generally use any certified bound on the actual number of neutral/genuine corners instead of six.

There is a second useful rigidity step. The raising part \(U_b\) of multiplication by \(\sum b_i\epsilon_i\) on order-\(j\) Walsh monomials is diagonally equivalent to the unweighted raising operator \(U_1\). On the \(j\)-subsets put \(D_j(S,S)=\prod_{i\in S}b_i\). Then
\[
                      U_bD_j=D_{j+1}U_1.
\]
The diagonal matrices are invertible when all \(b_i\ne0\). For the unweighted operator, \([U_1^*,U_1]=(s-2j)I\) on order \(j\), so \(U_1\) is injective there if \(j<s/2\). Hence when \(k<s/2\), any nonconstant \(G\) of degree \(k\) makes \(\Delta G\) have degree \(k+1\). It cannot equal the affine polynomial \(-a_0^{\mathsf T}f\). Thus the first-block row \(a_0^{\mathsf T}f\), restricted to the physical cube, is only a constant multiple of the already known affine raw row. Identities vanishing everywhere in the physical cube are irrelevant to this comparison.

This applies to enriched polynomial fits by accounting for the degree of \(G\), and to any larger chart containing the cube because a penalized kernel row must still vanish on its corners. It does not preclude cuts elsewhere in the larger chart. For the unmodified affine mark \((f,1)\), the raw row itself is included for stack degree at least one, since its expression is \(\Delta\) and the next stack block contains \(\Delta\cdot1\). No comparability of the \(b_i\) is needed. In a genuine first-shell disjoint cube with at least two switches, a zero raw increment would itself make the corresponding nonzero block native and shorter, so it cannot occur when the raw row reduces to the native check up to a unit.

## Compute strict cuts from separate quotient support

Use Boolean coordinates \(x_i=(1+\epsilon_i)/2\) and write the literal exact row as \(a^{\mathsf T}x=t\). For each input-tested modulus \(q\), independently compute the exact moment Gram on the relaxed cube \(a^{\mathsf T}x=t\bmod q\). With the squarefree degree-\(d\) feature vector \(\phi_d(x)\), this is
\[
                    M_{q,d}=\sum_{a^{\mathsf T}x=t\bmod q}
                                      \phi_d(x)\phi_d(x)^{\mathsf T}.
\]
A \(q\)-state additive transfer retaining the degree-\(2d\) marked sums prices every entry. Products of Boolean monomials are given by union of their site sets. The work is polynomial in the written input, numerical \(q\), and the marked dictionary for each independent modulus. There is no dependence on the product of the tested moduli. Additional sound physical range restrictions can be incorporated if their individual transfer is paid.

Each kernel polynomial of \(M_{q,d}\) vanishes pointwise on its relaxed fibre and hence on every exact raw hit. Add these kernel rows over the rationals, optionally together with the literal raw equation and its degree-permitted Boolean multiples. A new affine equation in this measured span is a strict chart cut whenever it is independent of the already known raw row and physical equalities. A zero population at any modulus excludes the whole chart. Transfer counts alone are insufficient to infer an affine equation.

There is a stronger exact quadratic step. Suppose the measured degree-two annihilator span contains the Boolean reduction of
\[
                  (1,x)^{\mathsf T}Q(1,x),\qquad Q\succeq0 .
\]
Then \(Q(1,x)=0\) for every exact hit. These are actual affine rows, even if no new degree-one row appeared by linear elimination alone. A simple input-only search checks the squares of all sparse integer candidate rows using exact rational span membership. In particular the two-site differences and complements cost only a quadratic-size bank, and a small support-\(k\) bounded-coefficient bank costs \(s^{O(k)}\) times the coefficient menu. A separately found rational PSD certificate can be checked by rational congruence. Neither method guesses a native sign or relies on a positive signed parent measurement.

This is a preservation result, with usefulness measured by the acquired rank. When the remaining affine dimension is small, solve for all pivot bits in terms of the remaining free bits and price only those. One can also map the equations back to the original coefficient lattice and saturate them by HNF. Disjoint switches give the exact readout \(\epsilon_i=\langle w_i,f-f_0\rangle/q(w_i)\). Always verify the original raw carry and physical prime on the recovered words.

## Exact controls

[Replay](../code/experiments/sign_cube_quotient_rank.py) verifies the actual \(n=8,p=113,\omega=35\) scale-one chart at grade five and sites \((1,3,5,6,7)\). The raw physical sign coefficients are \((35,48,40,44,-42)\), with exact carry 113. Before original-grade enumeration, the unfitted affine degree-two stack and fitted affine degree-one stack both have negative semidefinite signed roots and precisely one projected zero-block row, lying in the original raw row. These matrices are evaluated on the cube by explicit Boolean monomial moments.

The separately acquired degree-one affine support ranks at \(q=2,3,4,5\) are \(6,5,5,3\). Including the original raw relation, the cumulative affine constraint ranks are \(1,2,3,5\). The measured moduli use 815 marked updates. Only one deterministic free bit remains, and intrinsic raw verification returns \((0,1,0,-1,0,1,1,-1)\). A final independent half join verifies the degree, the 32 original minima, and that the returned word belongs to them. No original-prime table or computed native Gram enters the cut.

The second control shows that individually full affine supports do not settle the quotient rank. Use six bits with \(a=(61,46,46,46,51,51)\) and \(t=61\). Modulo three, the first four bits have sum one or four. Modulo five, all six bits have sum one or six. Each condition alone has full affine hull. On their respective fibres the exact quadratic identities include
\[
 S_4-1-3x_1x_2=0,\qquad S_6-1-5x_1x_2=0,\qquad x_5x_6-x_1x_2=0 ,
\]
where \(S_4\) and \(S_6\) are the indicated sums. Subtracting the first from the second and using the third gives \(x_5+x_6-2x_5x_6=0\), which is \((x_5-x_6)^2=0\) on the Boolean cube. Thus \(x_5=x_6\) is a strict affine consequence independent of the raw row. The recovery is verified by pricing the separate degree-two Grams and testing the two-site squares. This is a synthetic integer-score control and makes no claim that such joint rank appears for every native cube.
