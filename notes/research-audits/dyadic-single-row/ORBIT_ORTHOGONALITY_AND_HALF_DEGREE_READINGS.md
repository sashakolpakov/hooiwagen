# Orbit orthogonality and half-degree signed readings

Alexander Kolpakov

Let \(L\) have ordinary dimension \(D=rn\), positive rational Gram, and isometric scalar mark \(J\) with minimal polynomial \(X^n+1\), for dyadic \(n\). Write \(\mu=\lambda_1(L)^2\). A broad dual Gaussian rarely cuts out a bounded-rank subfield section containing a shortest word. One can nevertheless compute a half-degree reading with polynomially bounded coefficients that distinguishes every word through an input incumbent. Prescribed reading values can be inverted and verified.

## Rank versus simultaneous incidence

For a standard proper dyadic subfield of degree \(m\mid n\), put \(T=J^{n/m}\), \(E=\mathbb Q[T]\). For \(0\ne y\in L^\#\) read
\[
 A_y(x)=(\langle x,T^j y\rangle)_{0\le j<m}\in\mathbb Z^m,\qquad
 K_y=L\cap(Ey)^\perp .
\]
The orbit spans \(m\) rational dimensions. \(K_y\) is saturated and has rank \(D/m-1\) over the subfield order. Since \(D/m\) is even, \(v_2(D-m)=v_2(m)\). The degree of **any** dyadic field acting on this exact rational kernel must divide \(D-m\), and hence is at most \(m\), even if an unrelated alternative mark is allowed. Keeping the output ring rank bounded after this cut requires \(m=\Omega(D)\).

Suppose \(y\bmod ML^\#\) has pointwise density at most \(C\) times uniform, for integer \(M\ge2\). For any fixed \(0\ne x\in L\), \(\Pr[A_y(x)=0]\le C M^{-m}\). Indeed the isometry gives \(y\perp Ex\), including vanishing on the saturation \(L\cap Ex\). This rank-\(m\) subgroup extends to an integral basis of \(L\). Annihilating it modulo \(M\) has exactly probability \(M^{-m}\) under uniform dual residues, even if the unsaturated orbit loses rank mod \(M\). Packing disjoint balls of radius \(\sqrt\mu/2\) bounds the chance of retaining **any** nonzero word through squared norm \(U\) by
\[
                      C M^{-m}(1+2\sqrt{U/\mu})^D.                    \tag{1}
\]
All statements hold conditional on the full original Gram. Choosing after the draw among a named menu of cuts costs at most the sum of their bounds.

For the centered discrete Gaussian of width \(s\) on \(L^\#\), Poisson summation on \(ML^\#\)-cosets gives \(C\le1+\sum_{x\ne0,\ x\in L}\exp[-\pi(s/M)^2\|x\|^2]\); the denominator's normalized Poisson sum is at least one. Thus \(s\sqrt\mu/M\ge2\sqrt D\) gives \(C\le2\), by summing \((2j+3)^D e^{-4\pi Dj^2}\) over integer annuli \(j\ge1\). On the coefficient cube \(R\), the \(n/m\) rotated first-shell subfield lines are disjoint coordinate blocks. For the exact dual Gaussian the probability of annihilating at least one is exactly \(1-(1-\rho_s(\mathbb Z)^{-m})^{n/m}\), where \(\rho_s(\mathbb Z)=\sum_a e^{-\pi a^2/s^2}\). This includes \(y=0\), which gives no dimension drop.

## Conditioning on the acquired high shell

On an even unimodular input put \(Q=\|\cdot\|^2/2\), take a sufficiently large polynomial prime power \(d=\ell^e\), and use \(s^2=4\pi d^2/D\). Conditional on \(Q(y)=d^2,\ y\notin\ell L\), the dual Gaussian is uniform on that shell. Its acceptance probability is \(\Theta(\sqrt D/d^2)\). At \(M=D\) the width criterion holds for \(d\ge D^2\), since \(\mu\ge2\). Dividing (1) by the acceptance probability gives, for \(m\ge\delta D\) and fixed \(\delta>0\),
\[
 \Pr_{\rm shell}[\text{some shortest word survives}]
      \le O(d^2/\sqrt D)\,2D^{-m}3^D
      =\exp[-\Omega_\delta(D\log D)] .
\]
The same transfer works for any input-dependent conditioning event of inverse-polynomial mass; an additional bounded density tilt multiplies the bound. If the raw sampling law has total variation error \(\varepsilon\) less than half the acceptance probability, the conditional bound has an additional \(O(\varepsilon d^2/\sqrt D)\). An implementation claiming the exponential upper bound needs correspondingly small error. With the polynomial Gram–Schmidt control of the shell sampler, \(\log(1/\varepsilon)=O(D\log D)\) costs polynomial precision and can be accommodated by taking the polynomial width sufficiently large. [Source shell sampler](SOURCE_SHELL_ROOT_NEIGHBOR.md)

For one or two ordinary constraints the prescribed-shell theorem instead gives inverse-polynomial hits, including \(w,iw\) for the Gaussian mark. Its genus local-density argument uses nonsingular lifting at 2 and the factor \(\ell^{2-r'}\) when subtracting \(\ell\)-multiples in perpendicular rank \(r'\). A deterministic construction which guesses a few bounded readings and then solves a rational quadratic equation can deliberately select special normals; it need not obey the modular density hypothesis. [Prescribed-shell orthogonality](PRESCRIBED_SHELL_ORTHOGONALITY.md)

## An input-only half-degree encoding

Now take \(m=n/2\) at fixed \(r\). The first primal vector from Theorem B(b) has squared cost \(B\le\Phi_D^2\mu\), with \(\Phi_D=(\sqrt D+7)^2/(2\pi)\le c_D=64D\). Put \(U=9c_D^2B\) and choose \(M\ge[2(1+6c_D^2)]^{2r}\) within a factor two of this threshold. For a uniform residue, (1) bounds the probability of a nonzero kernel word through \(U\) by \(2^{-D}\). On all other draws the kernel has no such word. In particular every one of its rank-\(j\) sublattices has normalized determinant (covolume to the power \(1/j\)) exceeding \(\sqrt{U/j}\), by the Hermite bound \(\gamma_j\le j\).

For exact uniform sampling, apply B(b) to \(L^\#\). The longest independent vector has length at most \(\Phi_D D/\sqrt\mu\), by transference. Saturate this ordered frame's flag and compute generators for the successive cyclic quotients by integer normal form. Each new Gram–Schmidt length is no greater than the corresponding initial vector length. Size reduction gives an actual integral dual basis with maximum length at most \(\sqrt D\) times the previous maximum. Choose coefficients independently uniformly in \([0,M)\) in this basis. The resulting \(y\) has polynomially bounded \(\sqrt B\|y\|\) at fixed \(r\). Discard zero. On \(K_y\), ask B(b) for its first vector \(v\); accept if \(\|v\|>3c_D\sqrt B\). Every draw without a kernel word through \(U\) passes. Any passing draw satisfies \(\operatorname{nd}_{\min}(K_y)\ge\|v\|/\Phi_{D-m}>3\sqrt B\). The threshold uses only the guaranteed output bound and an exact rational squared-length test. The expected number of trials is constant.

For any named integer tuple \(a\), solve \(A_y(x)=a\) in \(L\) by normal form. In a feasible coset, project a particular solution orthogonally to the kernel. Use B(a) with \(\gamma=3\) there at the negative of its kernel component, and subtract the squared cost of the fixed perpendicular component from \(B\). Check membership and original cost for every output. A passing kernel has normalized determinant greater than \(3\sqrt B\) and hence minimum length greater than \(3\sqrt B\); each fiber has at most one word through \(B\). The kernel has degree \(n/2\) and ring rank \(2r-1\); the expected quantum cost is \(n^{O_r(\log n)}\operatorname{poly}(\text{written bits})\) per trial or prescribed tuple. Normal forms, rational projections and repricing have polynomial bit cost. [Theorems B(a) and B(b)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean) · [Earlier dual-frame readings and transference](COMPLEMENTARY_SIGNED_READINGS.md)

There is also a deterministic receiver choice after the dual frame, with **classical** inversion for each proposed label. Select \(r\) vectors \(u_i\) from that frame independent over the original field \(K\), testing exact orbit rank. The \(2r\) vectors \(v_l\) given by \(u_i,Ju_i\) are independent over \(E\); their \(J^{2j}\)-orbits together form a rational basis. For \(\|x\|^2\le B\) each integral digit \(\langle x,J^{2j}v_l\rangle\) has magnitude at most \(A=\lceil c_D^2 D\rceil\). Put \(b=2A+1\) and \(y=\sum_{l=0}^{2r-1}b^lv_l\). Each of the \(n/2\) readings of \(y\) is the balanced base-\(b\) packing of the corresponding \(2r\) signed digits. Decode each coordinate by centered remainders and exact division, check the final carry, invert the rational basis matrix, and verify original membership and energy. Each coordinate has magnitude at most \((b^{2r}-1)/2\), numerically polynomial at fixed \(r\). Using a digit bound for \(U\) in place of \(B\) also forces the large kernel minimum directly. After the initial frame acquisition both the folding and each individual inverse have polynomial bit cost.

Both constructions retain an unknown shortest word in a uniquely decodable **affine** fiber. Their zero fibers omit all affordable nonzero words. Even with polynomial entries, the label has \(n/2\) coordinates; enumerating its box costs \(n^{O_r(n)}\). Choosing an occupied nonzero label of least completion cost remains open.

## Plain minimization on the image ideal can miss every winning label

Identify a reading tuple with \(\sum_{j<m}A_y(x)_jY^j\), \(Y=X^2\). The signed shift rule makes the image a single computable ideal of \(O_E\). At \(n=16,r=1\) on the standard coefficient cube, take primal incumbent \(1\) and the legal B(b) dual frame consisting of all 16 power-basis rotations of \(u=3X+X^2\). These are independent, have squared length 10, and meet the bound \(\Phi_{16}\) since all normalized determinants of the cube are 1. For the balanced receiver above, \(b=8192\cdot16^3+1\) satisfies \(b\equiv1\bmod4,\ b\equiv0\bmod3\). Write
\[
                  y=(1+bX)u=a+Xc,\qquad a=(1+3b)Y,\quad c=3+bY .
\]
For input \(x=x_0+Xx_1\), the label is \(x_0\bar a+x_1\bar c\); its image ideal is \(\mathfrak a=(\bar a,\bar c)\). Every true shortest label is a lower-field signed root times \(\bar a\) or \(\bar c\). Both are imprimitive as ordinary vectors in \(\mathfrak a\). At the dyadic prime \(\pi=1-Y\), \(v_\pi(c)=1\) because \(c=(3+b)+b(Y-1)\), whereas \(4\mid 1+3b\). Thus \(\bar a/2\in\mathfrak a\) there and also at every odd place, where 2 is a unit. Likewise \(\bar c/3\in\mathfrak a\), since \(\bar a\) is a unit above 3. Consequently no positive quadratic form on this lower-degree ideal can make any true shortest label shortest. Selecting a different rotation from the same frame merely exchanges or rotates the labels. This example concerns the given legitimate receiver; the written cube itself has immediate shortest vectors.

## What a broad Gaussian receiver typically does on the cube

Let \(n=2m\) with \(m\ge2\) dyadic. On the same coefficient cube, sample \(y=a+Xc\) from the centered coefficient Gaussian of width \(s\ge m^6\). The two \(O_E\) components are independent. With probability \(1-O(m^{-3})-(C m^4/s)^m\), **none** of the source's shortest labels minimizes **any** positive \(E\)-invariant quadratic form on the image ideal, even if the form is selected after reading the entire sample. Constants are absolute and the claim is asymptotic in \(m\).

Remove conjugation from the notation and put \(\mathfrak d=(a,c)\). Absolute ideal norm is \(N\mathfrak d=[O_E:\mathfrak d]\). For a nonzero arm \(a\), define its integral cofactor \(\mathfrak A=(a)\mathfrak d^{-1}\). For any positive embedding weight \(\beta\), AM–GM gives \(q_\beta(a)\ge\operatorname{GM}(\beta)|N_{E/\mathbb Q}a|^{2/m}\). The normalized squared determinant of \(\mathfrak d\) is \(\operatorname{GM}(\beta)(N\mathfrak d)^{2/m}\) since the coefficient cube has covolume one. Hermite's bound therefore makes \(N\mathfrak A\le m^{m/2}\) necessary for \(a\) or any signed rotation to be shortest in that metric. Conjugation permutes embedding weights, so this covers the actual image \(\overline{\mathfrak d}\).

At any complex embedding \(\sigma\), condition on every coefficient of \(a\) except the ones at \(1\) and \(Y^{m/2}=i\). Those two independent scalar Gaussians have individual atoms at most \(1/s\), and their images are perpendicular unit steps. Thus
\[
 \Pr[|\sigma a|\le s/m^2]\le (2s/m^2+1)^2/s^2.
\]
By a union bound, with probability at least \(1-O(m^{-3})\) every embedding has modulus strictly above \(s/m^2\), so \(|N_{E/\mathbb Q}a|^{1/m}>s/m^2\). Fix such an \(a\). If the necessary cofactor condition holds, then \(c\) belongs to one of the ideals \(\mathfrak d=(a)\mathfrak A^{-1}\subseteq O_E\) with \(N\mathfrak A\le m^{m/2}\). At most \(m^m\zeta_E(2)\le m^m\zeta(2)^m\) ideals \(\mathfrak A\) qualify, by the Euler product and Rankin's bound. Every resulting \(\mathfrak d\) has \((N\mathfrak d)^{1/m}>s/m^{5/2}\). Each nonzero \(z\in\mathfrak d\) satisfies \(q_0(z)\ge |N z|^{2/m}\ge(N\mathfrak d)^{2/m}\).

For a rank-\(m\) lattice of minimum length \(\delta\), integrating its packing bound \((1+2R/\delta)^m\) against \(2\pi R e^{-\pi R^2/s^2}/s^2\) bounds its Gaussian mass by \((1+C s\sqrt m/\delta)^m\). The denominator \(\rho_s(O_E)=\rho_s(\mathbb Z)^m\ge s^m\). Independence of \(c\) now gives \(\Pr[c\in\mathfrak d\mid a]\le(Cm^3/s)^m\) for each candidate. A union bound and exchange of the two arms prove the claim. The result concerns this Gaussian receiver on this cube and homogeneous optimization over its image. It allows exact completion tests, other receiver distributions, and selectors using the original Gram in different ways.

## Forcing a known coefficient while keeping the whole inverse

At fixed \(r\) there is an input-generated menu of at most \(D^{O_r(\log D)}\) half-degree receivers for which every capped source word remains invertible as above. Every primitive word through \(B\), in particular every shortest word, has zeroth reading exactly 1 in some receiver.

Take the short actual ordinary dual basis constructed above. All its readings on the \(B\)-ball are integers of size at most \(H=D^{O(1)}\), by transference and \(B\le c_D^2\mu\). For a primitive word their gcd is 1. Starting at any nonzero reading, each proper gcd drop halves the preceding positive gcd. Thus some \(1+\lfloor\log_2 H\rfloor\) readings suffice. Enumerate index sets up to this size and their possible signed readings. Whenever the guessed gcd is 1, find Bézout coefficients. If the first nonzero reading is \(a\), reduce the other coefficients modulo \(|a|\) and solve exactly for the coefficient of \(a\); all coefficients have magnitude at most \(1+H(1+\log_2H)\). Form the corresponding dual vector \(y_0\). On the correct guesses \(\langle w,y_0\rangle=1\).

For the original \(2r\) short \(E\)-lanes \(v_l\), guess their zeroth readings \(d_l\) on \(w\). As before these have a polynomial numerical range. Pack the \(2r+1\) lanes \(y_0,v_l-d_l y_0\), giving \(y_0\) the lowest place and taking an odd radix greater than twice the upper bound on all its digits and corrected digits for **every** word through \(B\). This radix and all output entries are polynomially bounded at fixed \(r\). On the correct branch all corrected zeroth digits vanish. On every branch, for every proposed label, unpack all digits; adding the known \(d_l\) multiples of the \(y_0\) digits restores the previous \(2r\) readings and their classical exact inverse. The work bound includes false guesses. The single known coordinate makes the winning label ordinary primitive; ideal generation and exposure by an invariant metric are separate conditions.

## A growing prescribed window from a broad Gaussian

For an unknown **shortest** \(w\), the subgroup generated by \(w,Tw,\ldots,T^{m/2}w\) is primitive in \(L\) for every standard dyadic subfield of degree \(m\ge2\). Indeed let \(B_E=\{a\in E:aw\in L\}^{-1}\) be the integral content on the saturated \(E\)-line. At an odd rational prime \(p\), fewer than half of its places in \(E\) divide \(B_E\), by the shortest-content theorem on this line with the induced metric. At every remaining place \(f(T)w\in pL\) forces \(f\) to vanish in the residue field. The distinct active irreducible factors have aggregate degree strictly greater than \(m/2\), since \(p\) is unramified with equal residue degrees. At 2, \(v_{1-T}(B_E)<m/2\), since division by \(1+i\) would otherwise yield a strictly shorter word. Modulo 2 the nilpotence length acting on \(w\) is therefore \(m-v_{1-T}(B_E)>m/2\). At every prime no nonzero polynomial of degree at most \(m/2\) annihilates \(w\) modulo \(pL\). This proves primitivity, also for every shorter consecutive window and every shift. [Shortest-content support theorem](COLLECTIVE_CONTENT_OF_MINIMA.md)

Let \(U\) be generated by \(j\le m/2+1\) consecutive rotations, \(W=U\otimes\mathbb R\), and \(K=L^\#\cap W^\perp\). Saturation gives \(\operatorname{proj}_W L^\#=U^\#\) and \(K^\#=\operatorname{proj}_{W^\perp}L\), taking duals in the respective spans. Write determinants here as covolumes. Hadamard gives \(\det U\le\mu^{j/2}\). For \(x\in L\setminus W\), the lattice generated by \(U,x\) has minimum at least \(\sqrt\mu\), so Hermite's bound gives
\[
 \|\operatorname{proj}_{W^\perp}x\|
 =\det(U+\mathbb Zx)/\det U
 \ \ge\ \sqrt\mu\,(j+1)^{-(j+1)/2}.
\]
The unique \(u\in U^\#\) pairing as a prescribed coordinate vector with the ordered rotations has norm at most \(j^{j/2}/\sqrt\mu\), by the dual-basis cofactor formula, Hadamard on the other \(j-1\) rows, and \(\det U\ge(\mu/j)^{j/2}\).

For a centered dual Gaussian of width \(s\) with \(s\sqrt\mu\ge 3\sqrt D(j+1)^{(j+1)/2}\), each coset of \(K\) in its span has Gaussian mass at least \(\tfrac12 s^{D-j}/\det K\), by Poisson summation and the annular bound above on \(K^\#\). The full dual mass is at most \(2s^D/\det L^\#\). Orthogonal splitting of the fiber over \(u\), and \(\det L^\#=\det K/\det U\), now give the useful **nonzero** atom
\[
 \Pr[\operatorname{proj}_W y_0=u]\ \ge\
             \frac{e^{-\pi\|u\|^2/s^2}}{4s^j\det U}
             \ \ge\ \frac{c}{(s\sqrt\mu)^j}.
\]
This atom does not require its target window or its lift to be computed from \(w\).

Take \(m=n/2\) and \(j=2t-1=O(\log D/\log\log(3D))\) within the primitive range. One public choice is \(s^2=10^8 c_D^2 D^8(j+1)^{j+1}/B\). Then \(s\sqrt\mu=D^{O(1)}\). The short actual dual basis gives a Gaussian sampler at the displayed width with total variation \(D^{-Cj}\) for sufficiently large fixed \(C\): its maximum Gram–Schmidt length is at most \(c_DD/\sqrt\mu\), and the one-dimensional Gaussian normalizing factors in successive nearest-plane sampling are uniformly within \(1+O(e^{-\pi(s/\max{\rm GS})^2})\) of their continuous values by Poisson summation. Finite one-dimensional precision and tails cost polynomially many bits at this tolerance. Discard samples with \(\|y_0\|>2s\sqrt D\); their ideal Gaussian probability is \(e^{-\Omega(D)}\) by width doubling and Poisson summation. The loss is smaller than the atom for sufficiently large \(D\). An input-computable \(D^{O(j)}\log(1/\delta)\) draws suffice for fixed-\(w\) success probability \(1-\delta\). An extra factor \(O(D)\) suffices to cover every shortest word simultaneously by the \(3^D\) bound; the samples do not need tests involving \(w\).

Use the atom at lag zero among lags \(-(t-1),\ldots,t-1\): the readings \(\langle w,T^i y_0\rangle\) are 1 at zero and 0 at all other lags in the window. Guess \(d_{lk}=\langle w,T^k v_l\rangle\) of the \(2r\) short \(E\)-lanes for \(0\le k<t\). Subtract \(\sum_{k<t}d_{lk}T^{-k}y_0\) from each \(v_l\), so its first \(t\) readings on \(w\) are all zero on a correct branch. Pack \(y_0\) and these corrected lanes as before. Shifting the fully unpacked \(y_0\) digit vector restores all original lane readings for any candidate. The numerical digit bounds remain polynomial at fixed \(r\); guessing all \(2rt\) readings costs \(D^{O_r(t)}\). Thus some receiver gives the actual shortest word the prescribed prefix \((1,0,\ldots,0)\) of length \(t\), with high probability and total expected quantum quasipolynomial time. For fixed \(r\), the input still leaves \(n/2-t\) signed coordinates to select on that branch.

The earlier dyadic packing embeds the reading lanes into disjoint coefficient positions of an enlarged field of degree \(n2^{\lceil\log_2 r\rceil}\). Its unused lanes have prescribed zeros for every input word. Complementary padding sets auxiliary digits to attain a prescribed singleton once the two original arms agree. Here the nonzero prescribed coefficient is a homogeneous \(E\)-linear reading of the original minimizer in the field of degree \(n/2\). Simply listing bounded prefixes would also cost \(D^{O_r(t)}\), but translating a guessed prefix to the prescribed vector would introduce an affine offset. The receiver constructed above has zero offset and decodes every word through the cap. [Dyadic packing](UNKNOWN_FOLDED_WORD_RELATIONS.md#packing-all-the-tracks) · [Prescribed singleton padding](../../COMPLEMENTARY_PADDING_SINGLETONS.md)

## Extension to arbitrary sparse index sets

The [deterministic all-cap catalogue](../global-unconditional-audit-2026-12-06/DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)
now gives a complete local receiver family after short-frame acquisition.
For every nonzero capped word, its sparse orbit-reading matrix has full
row rank. Enumerating bounded entries of a nonzero minor and applying its
adjugate produces the required scaled delta. The same correction, packing
and exact division give an inverse on every hypothesis. Its shared-variable
network writes all charts at quasipolynomial cost, retaining the original
membership and energy factors. Global contraction and readout remain
unproved. The following Gaussian construction has different geometric bounds.

The [sparse-window acquisition continuation](../global-unconditional-audit-2026-12-06/SPARSE_ORBIT_WINDOW_ACQUISITION.md)
extends this Gaussian and packing argument to any prescribed set S of
t orbit indices containing zero. It uses the difference set S-S, of size
j, and the saturation index of its rotations of a shortest word. That
index is at most j^(j/2). Multiplying the coordinate-dual functional by
the index makes the required delta pattern attainable even when the
sparse orbit subgroup is not primitive.

A common input-built Gaussian pool covers all shortest words and all
size-t patterns with high probability. Enumerating the bounded multiplier
and the original short-lane readings gives a homogeneous receiver with
known window delta e_0. Exact division by delta restores the original
reading lanes on every full-label decoding hypothesis. The full cost,
including the initial quantum frame acquisition, is quasipolynomial for
polylogarithmic module rank and t, with fixed-polynomial dependence on
original written bits. The multiplier can genuinely be two in a rank-one
quartic ideal example.

Each pattern can require a different receiver and hypothesis. Their
equations can be combined in original coordinates, but selecting or
contracting compatible choices with uniform quasipolynomial cost remains
unproved. The construction still leaves m-t full-label coordinates to
select; it does not establish global exact-SVP readout.
