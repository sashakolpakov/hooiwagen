# Cap linearization and original readout of the Fourier cutter

**Alexander Kolpakov — Advent 2026**

Analytical companion · 11 December 2026

Use the [forward Fourier theorem](FOURIER_CARRY_SAMPLING_AND_A_PROPER_NATIVE_PREFIX.md), whose original proof was frozen at SHA256 a27743d3985dfb1f419e7ffe93d89fe038a647cce10a72b5d4f647c49cf8c57c. The stronger height condition below is not inferred from its determinant gates.

Let v_i be the COMPLETE ordinary basis of V obtained from the original basis by the compiler inverse. Let H=max_i sum_j |J_ji| for its integral mark matrix. Protect P={sum_i z_i v_i: |z_i|<=X_i}, where X_i>=1 are known integers and Z=sum_iX_i. For original Gram G and incumbent U, the bound |z_i|^2<=U(G^-1)_ii supplies such a box with polynomial binary height. Use the precise original cap of a grade-gap reduction. No root-orbit sublattice replaces the full basis.

Set gamma=1/[16(1+Z+H)], tau_0=gamma/2 and K_0=(m+1)nN. Require the separately checked inequality

    E_0=max_i ||v_i||_1 <= tau_0/(64K_0).                 (1)

The near-scalar compiler can enforce (1) with polynomial additional binary height. Its inverse shrinks the basis while H and the original coordinate box stay fixed. This can require more height than the cutter's sufficient q^(1/N)>poly(N) lower bound. The existing compiler progression is not claimed automatically to imply (1), nor to furnish an output below that threshold. The actual rational basis is tested.

For the sampled common-b differences A_s, define exact Q-linear maps by

    T_s(v_i)=Y_s(v_i)/q
       =q^-1 sum_(j<n)[A_s t^-j l(v_i)]_q zeta^-j.        (2)

Additivity of residue labels proves T_s(w)=Y_s(w)/q modulo R for every w in V. The conditional Fejer bound, applied to the N basis words, their n rotations and all m+1 samples, has total exceptional probability at most4K_0 E_0/tau_0<=1/16. These basis words are centered because (1) makes their l1 norms less than1/2. Outside the exception every power coefficient of every T_s(v_i) has absolute value at most2tau_0=gamma. This is a deterministic matrix check. Rejecting a failing check costs bounded time and has probability at most1/16; it does not test an unknown first.

For every accepted trial, congruence and exact root covariance show T_s(Jv_i)-zeta T_s(v_i) belongs to R. Each power coefficient has absolute value at most gamma(H+1)<1 and is integral, so it vanishes. Thus T_s J=zeta T_s exactly: irreducibility of X^n+1 makes T_s K-linear.

For w in P each coefficient of T_s(w) has absolute value at most gamma Z<1/2. It is congruent modulo R to the centered vector Y_s(w)/q. Uniqueness of centered representatives gives

    Y(w)=qT(w) for EVERY w in P.                         (3)

The inequalities are strict and q is odd. Globally, even outside P, the congruence proves qT(w) in M since its difference from Y(w) lies in qR^m. Hence qT(V) subset M. Neither argument uses an independent physical-dual-lift mixture.

Given the actual prefix S, compute W=T^-1(span_K S) by field linear algebra, intersect with the original lattice by HNF, and keep its ORIGINAL Gram. A protected first with a captured nonzero tag belongs to W by (3). A proper W is a genuine original rank reduction, with measured dimension and no label enumeration. The forward probability does not guarantee that W is proper. Subtracting the at-most1/16 coefficient-check failure from the forward nonzero-capture event still leaves an absolute positive probability before separately budgeted circuit errors.

For unary r=1 the successful nonzero case has an exact interpretation. A nonzero K-linear map T from a one-dimensional K-space has a line as its image. The target prefix has native rank at most one and contains a nonzero point of that line. Consequently

    span_K S=image T,       W=K V.                       (4)

Saturation and qT(V) subset M then imply qT(V) subset S. Every row annihilating S annihilates T on the entire original source; on the protected cap its centered-reading equation is just this identity. It is not the Gaussian original line of a semilinear-ratio reader.

Conclusion (4) requires the checked stronger condition (1). It does not address a lower-height execution where the map remains nonlinear on the protected original ball. The pulled-back metric H_T(x,y)=<qT(x),qT(y)> and the exact finite-index relation between qT(V) and S remain computable source-derived data. A future metric or ideal-descent reader must price their actual geometry and membership. No uniformly successful reader from those data is asserted here.

All original basis, cap, mark, rational matrix, source inverse-image and HNF computations have polynomial bit cost. Increasing the compiler parameter is driven by written binary bounds, not by enumerating the coordinate box. False coefficient checks and full-rank source inverse images are paid. Equations from unrelated branches are not conjoined. The derivation and review used no mathematical programs, numerical experiments, tests or builds.
