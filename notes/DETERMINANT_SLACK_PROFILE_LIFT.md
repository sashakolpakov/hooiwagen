# Decode an integral profile from an embeddingwise upper Gram

Let \(R=\mathbb Z[X]/(X^n+1)\) with dyadic \(n\), \(K=R\otimes\mathbb Q\), \(F=K^+\) and \(m=n/2\). Let \(P=(p,X-\omega)\) for an odd split prime, and let \(J=P\bar P\). A nonzero native word \(f\) has a totally positive real profile \(h=f\bar f\in J\), with \(N_F h=|N_K f|\ge p\). The same lower bound on absolute norm holds for any nonzero real \(b\in J\), since \(|N_K b|\ge N_K J=p^2\).

An exact-grade vector Gram may give a rational totally positive \(W\in F\) which dominates the sum of genuine profiles at every embedding. If that grade has \(c\) signed rotation orbits then \(N_F W\ge c^mp\) by Hölder. Thus \(N_F W<p\) rules out the grade, and \(N_F W<2^mp\) permits at most one orbit. Acquiring such an upper Gram on a general input remains open.

## Determinant deficit replaces half-unit coefficient slack

Write \(x=m^{-1}\log(N_F W/p)\) and work on \(J\) with invariant rational metric
\[
        q_W(z)=\tfrac1n \operatorname{Tr}_K(z\bar z/W^2).
\]
Its covolume is \(p^2/(N_F W)^2\). The rotation \(X\) acts isometrically and irreducibly over \(\mathbb Q\). An initial proper term of the canonical filtration would be invariant under \(X\), so the lattice is semistable and \(\operatorname{nd}_{\min}(J,q_W)=e^{-x}\). The input is a full rank-one \(R\)-module. Run the decoder in \(J\), then retain real outputs.

When \(W\) dominates \(h\), put \(u_i=\log(W_i/h_i)\ge0\) in the real embeddings and \(e_i=1-e^{-u_i}\). Since \(\sum_i u_i\le mx\), the inequality \(e_i^2\le u_i/2\) bounds the distance from \(W\) by \(\min(mx,\sqrt{mx/2})/\sqrt m\). To see the inequality, use \(e^{-u}\ge (1-u/2)/(1+u/2)\) for \(0\le u\le2\), and use \(e_i^2\le1\) for \(u\ge2\).

Recentering to \(C=(3/4)W\) prices a constant-size list across the full determinant-certified one-orbit range. Indeed
\[
         e^2-e/2\le (4/25)u,\qquad e=1-e^{-u},\quad u\ge0 .
\]
The derivative of the right side minus the left is \(4/25-3v/2+2v^2\) with \(v=e^{-u}\). Its only interior local minimum has \(v=(1.5-\sqrt{.97})/4\in(.128,.129)\) and \(u>2.04\), since \(\exp(2)<7.4\) and \(\exp(.04)\le25/24\). The difference there exceeds \(.3264-(.872^2-.872/2)>0\). It is zero at \(u=0\) and grows at infinity. Therefore
\[
   q_W(h-C) \le 1/16+(4/25)x \le 1/16+(4/25)\log2 < 25/144
\]
for \(N_F W\le2^mp\). At this determinant bound \(\operatorname{nd}_{\min}\ge1/2\). Theorem B(a) at fixed \(\gamma=6/5\) lists all admissible profiles in quasipolynomial quantum time, polynomial in the written rational bit size. The fixed algorithmic constants may be large. Verify exact positivity, trace, norm and membership on each output. The constant list and dimension dependence are given by the released [Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414).

When \(x<\log((1+\sqrt5)/2)\), at most one profile below \(W\) has absolute real norm at least \(p\). For distinct feasible \(h,h'\), their relative coordinate differences are at most \(1-e^{-(u_i+u'_i)}\). Concavity of \(\log(1-e^{-t})\) bounds the normalized absolute norm of the difference by
\[
       |N_F(h-h')|/N_F W\le(1-e^{-2x})^m.
\]
Membership in \(J\) gives lower bound \(e^{-mx}\), a contradiction in that strict range. The list procedure allows multiple feasible profiles at larger \(x\).

If \(c>1\) is known, use \(x_c=m^{-1}\log(N_F W/(c^mp))\), replace \(h\) by the sum, and keep the same deficit proofs. The lattice normalized determinant is now \(e^{-x_c}/c\). For example, if \((6/5)\min(mx_c,\sqrt{mx_c/2})/\sqrt m <e^{-x_c}/c\), decoding around \(W\) recovers that sum in a constant-size list. An exact sum does not distinguish its separate orbits.

## Simultaneous trace and norm

Intersect all available certified upper Grams coordinatewise, assigning caps \(U_i\). For fixed trace \(S\) and norm lower bound \(D_0\), the constraints
\[
             0<h_i\le U_i,\qquad \sum h_i=S,\qquad \prod h_i\ge D_0
\]
define a convex set. At fixed \(h_i=b\), the remaining product is maximized by water filling \(h_j=\min(U_j,\tau)\), with \(\sum_{j\ne i}\min(U_j,\tau)=S-b\). First maximize the product with no coordinate fixed. This certifies infeasibility or supplies a point from which both ends of each projected interval can be bisected. Compare the piecewise polynomial products in the ordered real field of the caps.

Choose totally positive \(D\in F\) and \(C\in F\) such that each feasible coordinate lies in \([C_i-D_i/2,C_i+D_i/2]\). Such rational-power-coordinate outer enclosures follow by inverse real Fourier interpolation with a positive buffer. They have price polynomial in dimension, the written caps, and the chosen refinement precision. Now work on \(J\) with metric \(q_D\). Each real profile has distance at most \(1/2\) from \(C\), so
\[
                       N_F D < p(2/\gamma)^m
\]
gives the same fixed-\(\gamma\) list decoder. Check this determinant condition exactly from the written \(D\). Near-threshold refinement must be paid. This criterion can benefit from several narrow embedding intervals even when the trace slack or \(N_F W\) is large.

For a strict separation, take a profile \(h\) with \(N_F h=p\) and unique largest embedding \(h_1\). Inflate the cap at place 1 arbitrarily and at other places by at most \(\varepsilon\). For any feasible \(v\) with the same trace, put \(\Delta=v-h\) and \(d_i=1/h_i-1/h_1>0\) at \(i>1\). Concavity of the logarithm and the trace condition imply
\[
            0\le\sum_i\log(v_i/h_i)\le\sum_{i>1}d_i\Delta_i.
\]
Since \(\Delta_i\le\varepsilon\) for \(i>1\), each of these is at least \(-\varepsilon\sum_{j>1}d_j/d_i\). The trace bounds \(\Delta_1\) by the sum of the other errors. Thus every box width is \(O_h(\varepsilon)\), with constants independent of the large cap. Rational envelopes with these properties follow by buffered Fourier interpolation.


## Recover a physical generator

Factor the ideal \((h)\) of each candidate. A possible \(I=fR\) satisfies \(I\bar I=(h)\) and \(I\subseteq P\). A conjugation-fixed prime's valuation is forced to half its valuation in \(h\), so odd multiplicity there excludes the profile. At a distinct conjugate pair of multiplicity \(a\), assign valuations \(j,a-j\), keeping only those meeting the native orientation. There are independent finite bounds on these allocations. Quantum integer factorization and finite-field decomposition price each ideal. The total price is quasipolynomial if the number of legal allocations is quasipolynomial. Norm \(N_F h=p\) leaves one allocation, and large conjugation-fixed factors leave the count unchanged.

On each allocated \(I\) use the weighted metric \(q(z)=\operatorname{Tr}_K(z\bar z/h)/n\). Its Gram is integral since \(I\bar I=(h)\), and its covolume is one. If \(h\) is realized by a generator \(f\), the rotations of \(f\) are an orthonormal basis. Conversely any norm-one vector has \(z\bar z/h=1\): this is a totally positive integer of mean one and positive integral norm, so AM–GM forces all its embeddings to be one. Ideal norms then show \(zR=I\). The released decomposition checks for an orthogonal sum of unit lines and returns the axes in quasipolynomial quantum time. [Theorem 31.1 and lattice hypotheses](INDECOMPOSABLE_REDUCTION.md) Verify original membership and original grade. Alternatively use the existing aperiodic-profile recovery when the desired orbit fits a rotated or Galois-transformed arc of width \(n/2+\operatorname{polylog}n\). The determinant ratio alone gives no proved quasipolynomial bound on the number of phase allocations.

## Exact controls

- In [determinant_slack_profile.py](../code/experiments/determinant_slack_profile.py) the degree-16 input is \(p=11763130845074473217\), \(\omega=11760921391497905837\), grade 243. The literal upper envelope was generated as \(W=(7/5)h+2+(3/4)(X+X^{-1})\). The mean slack is 99.2, and nearest-integer coefficient rounding fails off the constant coefficient. Certified \(x=0.34237811235771\), radius \(0.41374999236115\) for the uncentered bound, and normalized determinant \(0.71007966404717\) pass with \(\gamma=6/5\). Exact Gram-LLL nearest plane in the real index-\(p\) lattice acquires \(h\) from the literal \(W\). Weighted exact LLL of the original ideal yields Gram \(I\) and \(-11+X^5-11X^8\). The minimum embedding of \(h\) excludes every quotient of coefficient norm squared at least two, giving exactly 32 original minima at grade 243.
- In [phase_allocation_slack_control.py](../code/experiments/phase_allocation_slack_control.py) the degree-32 input is \(p=79228162514264337593544297601\), \(\omega=10036722331269305444635444603\), grade 190. The mean slack is 19.72 and \(x=0.567797624274782\), outside the uncentered \(\gamma=6/5\) bound. Recentering at \((3/4)W\) gives certified radius \(0.39159624600341\) at normalized determinant \(0.56677231073408\), and actual nearest-plane distance \(0.15966979832616\). The recovered profile has norm \(1922p\). Its dyadic valuation is forced and the two conjugate quadratic factors at 31 give two allocations. The \(X^2+8X+30\) allocation gives weighted Gram \(I\) and a verified native word of original energy 190. Exact LDL enumeration finds no norm-one vector on the other allocation after 18,193 nodes.

- In [trace_norm_box_profile.py](../code/experiments/trace_norm_box_profile.py), the degree-16 envelope is inflated by \(2^{40}\) at one place and by approximately \(2^{-12}\) elsewhere. Its determinant ratio \(N_F W/p\) is \(4.02\cdot10^9\), far above \(2^8\), and the trace slack is about \(1.37\cdot10^{11}\). Exact rational water filling from the input caps gives a maximum feasible width \(0.015207\) and \(N_F D/p=5.41\cdot10^{-40}\). Gram-LLL nearest plane in the inverse-width metric again recovers the integral profile from the envelope alone.

These controlled envelopes were deliberately augmented from existing feasible profiles. The decoder sees only the literal envelope and original parameters. The controls use exact nearest plane where it succeeds and Arb comparisons for certified inequalities. They do not simulate the general quantum algorithms or demonstrate a general method to acquire upper Grams of the required precision.


## Profile acquired from the actual overflow

On \(n=8,p=337,\omega=191\) at grade six and cap 45, form all 101 degree-one physical Schur covariances from the actual first overflow. Their summed spectral envelope has determinant ratio \(N_FW/p\) above 16. Order charts by their input-computed degree-one covariance traces, breaking ties by their written state and target. Increase the raw degree on the next chart, retaining every other chart at its current precision. Each replacement decreases the common upper covariance in positive semidefinite order. Check the real norm of the rotated sum after each replacement. This policy involves no physical word or candidate profile.

Four higher-degree fits give \(N_FW/p=13.562571449<16\), even though the mean trace slack above grade six is \(2.739412903\). The experiment pays 380 degree-one and 228 degree-two child moment updates, including higher-order prefix preparation and distinct suffix calls. The determinant band supplies the general decoding certificate. In this finite run relative-metric nearest plane around \((3/4)W\) acquires \(h=(6,-2,0,1)\) in real coefficient coordinates. Its norm is \(2p\), so the native prime and one dyadic factor fix the allocation. The resulting weighted Gram is exactly the identity and gives \((2,-1,0,0,-1,0,0,0)\) at original energy six. The original lower grades and the full orbit are audited separately after acquisition. This replay uses the actual computed envelope. The controlled inflated envelopes above test a different range of the sufficient conditions. [Overflow and lift replay](../code/experiments/overflow_profile_refinement.py)
