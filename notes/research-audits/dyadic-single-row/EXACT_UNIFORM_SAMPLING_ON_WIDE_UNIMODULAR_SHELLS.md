# Exact uniform sampling on wide unimodular shells

Let \(L\) be a positive integral unimodular lattice of rank \(D\ge16\), with an actual integral basis \(b_1,\ldots,b_D\) of lengths at most \(B_0\). Write \(q(x)=\langle x,x\rangle\). For an odd lattice every positive integer \(G\) is an allowed grade; for an even lattice take \(G\) even. There is a computable \(T\le(2DB_0)^{O(1)}\) such that at every allowed
\[
       G\ \ge\ 64DT+4096D^2\rho^2,\qquad
       \rho^2=\tfrac14\sum_{i=1}^D\|b_i^*\|^2,                         \tag{1}
\]
there is an exact uniform sampler on \(\{x\in L:q(x)=G\}\). Here \(b_i^*\) are the orthogonal Gram–Schmidt vectors. Classical expected and bounded-error heralded quantum costs are polynomial in \(D,B_0,G,\beta\), with \(\beta\) the original input bit length. The quantum output conditioned on its success flag is the exact uniform pure state for this fixed written lattice and grade. All arithmetic decisions in the sampler use integers and rational numbers. The runtime depends on the *numerical* grade. With \(B_0=D^{O(1)}\), every polynomial numerical grade above the threshold admits polynomial sampling after the specified basis is available.

## Every sufficiently deep projected fiber is occupied

Take \(U=\langle b_1,\ldots,b_{11}\rangle_{\mathbb Z}\), with Gram determinant \(\Delta\le B_0^{22}\). At every odd prime dividing \(\Delta\), use unimodularity of \(L\) to choose three vectors with nonsingular ternary Gram modulo that prime. They span a unimodular local summand representing every \(p\)-adic integer, since a nonsingular ternary form over the finite field contains a hyperbolic plane and each target has a smooth lift. At two choose at most seven small local columns as follows. In an odd lattice split a unit line. On its orthogonal complement (or on the whole even lattice) take unimodular one- or two-dimensional blocks up to the first time their total rank reaches five. This uses at most six columns besides the odd line. Record their coordinates modulo eight. Any lifts of these residues give a unimodular local summand, and the unit line can be split off in the odd case. Its rank-at-least-five complementary summand contains a primitive isotropic local vector \(e\) and a vector \(v\) with \(\langle e,v\rangle=1\). The values \(q(v+te)\) represent every 2-adic integer of the parity of \(q(v)\). The separate unit line changes parity when the lattice is odd. Thus the chosen summand represents every allowed local grade. [Construction of the seven dyadic columns](CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md)

Pad the local lists to seven columns and take CRT in the original basis modulo \(8\operatorname{rad}_{\rm odd}(\Delta)\). Let \(W\) be the rational span of these seven lifts together with \(U\), put \(h=\dim W\) and \(S=L\cap W\). There are \(11\le h\le18\) and a local unimodular universal summand \(C_p\subset S_p\) at every prime \(p\). At the remaining odd primes use \(U_p\) itself. The CRT columns have lengths at most \(8DB_0\Delta\). Taking \(h\) independent columns and saturating proves that the Gram determinant \(d\) of \(S\) is a positive integer at most \((2DB_0)^{O(1)}\) by Hadamard. The saturated-prefix basis similarly gives a true basis of \(S\) with a fixed-power bound on lengths \(B_S\). HNF and the rational equations for \(W\) are computed with polynomial written bits.

For any coset \(y+S\) with \(y\in L\), write \(y=y_W+y_\perp\) by orthogonal projection. Then \(dy_W\in S\) by the Gram adjugate. For every allowed \(G\), at each prime \(p\), the coset \(dy_W+dS_p\) represents the integral target \(d^2(G-q(y_\perp))\) locally. Indeed \(C_p\) splits orthogonally from \(L_p\). The projection \(y_C\) of \(y\) to that block belongs to \(C_p\). Replacing \(y_C\) by an arbitrary element of the block allows every required \(G-q(y-y_C)\). At two in the even case \(y-y_C\) is an integral local word of even norm, so this increment is even. Thus some \(z\in S_p\) makes \(q(y+z)=G\). Orthogonal projection and multiplication by \(d\) give the claimed local equation in \(S_p\).

Apply the actual-word construction in rank \(h\), with lattice \(S\), modulus \(d\), and coset \(dy_W+dS\). Whenever \(q(y_\perp)\le G-T\) it returns a vector \(v\) of squared norm \(d^2(G-q(y_\perp))\). The word \(y_\perp+v/d\) belongs to the original \(y+S\) and has grade \(G\). One may use \(T=\max(1,\lceil(2hB_Sd)^C/d^2\rceil)\) for the effective uniform exponent of that construction, rounding \(B_S\) up. The proof also gives computable numerical constants directly by its four fixed-dimensional small-zero searches. This threshold is common to all the fibers and grades. The sampling algorithm below uses their guaranteed occupancy and requires no evaluation of any fiber multiplicity. [Eleven short directions and the uniform threshold](CONSTRUCTING_LARGE_GRADES_FROM_ELEVEN_SHORT_DIRECTIONS.md)

## An integer proposal with equal mass for every shell point

Put \(\beta_i=\|b_i^*\|^2\), and write \(b_j=b_j^*+\sum_{i<j}\mu_{ji}b_i^*\). All \(\beta_i,\mu_{ji}\) are rational functions of the integral Gram matrix and can be computed exactly. For \(x=\sum_i z_i b_i\), set
\[
 p_i=\left\lfloor z_i+\sum_{j>i}\mu_{ji}z_j+\tfrac12\right\rfloor.
\]
This is a bijection from \(L\) to \(\mathbb Z^D\): given all \(p_i\), solve for the integers \(z_i\) from last to first by the same rounding of the known suffix. The physical distance between \(x\) and \(\sum_i p_i b_i^*\) is at most \(\rho\). Both mappings use the displayed convention at exact half-integers.

Use the integer cap
\[
 K=G+2\lceil\sqrt{G\rho^2}\rceil+\lceil\rho^2\rceil
\]
and the finite proposal set \(\mathcal A=\{p\in\mathbb Z^D:\sum_i\lfloor\beta_i p_i^2\rfloor\le K\}\). Every word of the shell has exactly one address in this set. Conversely the grid point of each such address has length at most \(\sqrt{K+D}\). The rational ceilings require integer square roots and an equality test.

The orthogonal grid \(\sum_i\mathbb Z b_i^*\) has covolume one, and its centered boxes have radius \(\rho\). Hence \(|\mathcal A|\le\operatorname{vol} B_D(\sqrt{K+D}+\rho)\). The original lattice also has a fundamental cell of volume one contained in its ball of radius \(\rho\), given by the translated Nearest Plane cells with edges \(b_i^*\). Equivalently, rounding in descending Gram–Schmidt coordinates tiles the space by those cells with centers in \(L\). Thus
\[
  |L\cap B_D(\sqrt{G-T})|\ge
      \operatorname{vol} B_D(\sqrt{G-T}-\rho).
\]
Every word counted on the left lies in a fiber with \(q(y_\perp)\le G-T\). An \(h\)-dimensional fiber contains at most \((1+2\sqrt G)^h\) words from that ball: integral nonzero differences have length at least one, so disjoint radius-one-half balls in its intrinsic plane fit inside a ball of radius \(\sqrt G+1/2\) centered at the projection of the origin. Each of the resulting distinct fibers supplies its own word at grade \(G\). Consequently the success probability from a uniform proposal is at least
\[
 \frac{1}{(1+2\sqrt G)^h}
 \left(\frac{\sqrt{G-T}-\rho}{\sqrt{K+D}+\rho}\right)^D
 \ \ge\ \frac{1}{2(1+2\sqrt G)^h}.                                   \tag{2}
\]
For the last inequality, unimodularity gives \(\prod_i\beta_i=1\) and hence \(\rho^2\ge D/4\). With \(R=\sqrt G\), condition (1) gives \(\rho/R\le1/(64D)\), \(T/G\le1/(64D)\), and \(D/G\le1/(1024D^2)\). The numerator is at least \(R(1-1/(32D))\). Since \(K\le(R+\rho)^2+3\) and \(D\ge16\), the denominator is at most \(R(1+1/(16D))\). Bernoulli's and exponential bounds give a volume ratio exceeding \(1/2\).

## Exact sampling and coherent cleanup

For each \(i\), write \(\beta_i=a/b\) with positive integers \(a,b\). For \(c\ge0\), exactly
\[
       1+2\left\lfloor\sqrt{\left\lfloor
                    ((c+1)b-1)/a\right\rfloor}\right\rfloor
\]
integer values \(p_i\) have \(\lfloor\beta_i p_i^2\rfloor\le c\). The difference of consecutive cumulative counts gives the number of choices at each exact integer cost, including zero. At most two intervals of integers describe each such cost. A suffix dynamic program through \(K\) uses these counts to give the exact size \(Z=|\mathcal A|\), and to rank and unrank the proposals bijectively in \([0,Z)\). A direct implementation uses \(O(D(K+1)^2)\) integer operations for table construction. Unranking chooses a cost and a coordinate by interval lengths and the suffix counts. Tiny \(\beta_i\) do not require enumerating the integers in those intervals. Since \(\beta_i\le B_0^2\) and \(\prod\beta_i=1\), they are at least \(B_0^{-2(D-1)}\). Thus the stored counts, indices and reconstructed original-basis coordinates have polynomial bit length in \(D,\beta,\log(2+G)\). Original coordinates can also be bounded using the inverse Gram matrix and \(\|x\|\le\sqrt{K+D}+\rho\).

Classically take \(\lceil\log_2 Z\rceil\) fair bits (zero bits when \(Z=1\)), reject indices at least \(Z\), unrank each valid index, and accept exactly when the original Gram gives grade \(G\). Every shell word has precisely the same probability in one attempt. Equation (2) and the binary range give success at least \(p_0=[4(1+2\sqrt G)^h]^{-1}\). Repeating until success is exact and has expected cost at most \(1/p_0\) attempts.

For one fixed written input, apply Hadamards on the same known integer register, reversibly compute the two tests and flag success. On the valid part, unranking, triangular coordinate inversion, and their explicit inverses allow one to erase the input index, grid coordinates and scratch while preserving the output word. Invalid indices are kept in an orthogonal failure register as needed for reversibility. Thus a successful flag leaves precisely the equal-amplitude shell state with no word-dependent auxiliary information. The flag is an ordinary measurement of a bit with the proved probability lower bound.

For failure probability at most \(\epsilon\), use \(\lceil p_0^{-1}\log(1/\epsilon)\rceil\) independent whole-state attempts. This number may be rounded up using \(h\le18\) and an integer upper bound on \(\sqrt G\). One can measure each flag and retain one successful word register, or compute all flags and reversibly route the first successful register to the output. Conditional on at least one success the routed register factors as the same pure shell state for every flag pattern. All-failure has its own flag; the construction does not assume access to an exponentially rare postselection. It treats the lattice and grade as fixed classical data. In a superposition of *different* inputs, conditioning on success can reweight the inputs by their different shell probabilities. A common bound \(p_0\) prices repetitions on those inputs and alone does not supply an exactly amplitude-preserving controlled normalized-shell oracle.

The result gives actual uniform original words at the grades in (1), with exact integer decisions and an explicit sampling cost. Conditions (1) and (2) leave the first-grade sampling problem open.
