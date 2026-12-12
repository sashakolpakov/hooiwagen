# Selecting an affine coset by Reed–Solomon decoding

Alexander Kolpakov

Let n≥4 be dyadic, R=Z[X]/(Xⁿ+1), and let p be a written prime with a supplied element a of order 2n modulo p. Use the ordinary squared coefficient norm. The input is a marked unary lattice in written coefficient coordinates with pR⊂L⊂R, a translate τ+L⊂R, and a rational coefficient target t. This algorithm can identify the globally closest coset of pR without enumerating the index [L:pR]. All feasibility, residue and score tests use the input data. A failed certificate leaves the minimum unresolved. The finite-field code used here identifies a residue coset; the earlier characteristic-zero construction reconstructs a physical field word from readings. [Physical Reed–Solomon readings](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md) · [Hidden chart and finite-index optimization](HIDDEN_LOW_TREEWIDTH_MARKED_GRAM_MATRICES.md)

## The finite-field chart

Check the inclusions and signed-shift invariance, then compute C=L/pR by row reduction over F_p. At the n roots a^(2j+1), the Fourier transform is diagonal for the signed shift, with distinct eigenvalues. Thus C is unrestricted on some subset of the spectral sites and zero on the others. Obtain and verify this support by evaluating the written basis of C. Test whether the k allowed indices form an arithmetic block j₀+q·s modulo n, 0≤s<k, with gcd(q,n)=1. Trying all starts and unit steps costs polynomial bit time. Handle k=0 and k=n by coordinate rounding on τ+pR and R directly.

For 1≤k<n, inverse Fourier transformation writes the coefficient residues of C as

    c_i = u_i F(v_i),       u_i=n⁻¹a^(−(2j₀+1)i),   v_i=a^(−2qi),
    deg F<k,                0≤i<n.

The v_i are distinct and u_i nonzero. This generalized Reed–Solomon code has minimum Hamming distance d=n−k+1 and dimension k. Its translate has the same pairwise distance.

Round t to a nearest ordinary integer vector coordinatewise and reduce modulo p to obtain r. At exact halves choose a specified endpoint. Decode the readings (r_i−τ_i)/u_i at v_i at radius f=floor((d−1)/2). Solve the linear equations Q(v_i)=E(v_i)(r_i−τ_i)/u_i with E monic of degree f and deg Q<k+f. If there are at most f errors the true error locator padded to degree f provides a solution. For any solution, Q−EF has degree <k+f and vanishes on at least n−f≥k+f sites, so yields the same candidate F after exact division. Verify division, degree, full affine syndrome and Hamming distance. Optionally erase j≤d−1 least-reliable coordinates and run the same calculation on the others, now at radius floor((d−j−1)/2). The verification below always uses the full candidate. These linear systems and all coefficient lifts cost poly(n,log p,β) bit operations, including failed trials. Here β includes the written target and basis. [Welch–Berlekamp decoding](https://web.stanford.edu/class/cs250/lectureNotes/Lecture5-compressed.pdf)

## Exact Euclidean stopping criterion

For a decoded residue vector c find the nearest ordinary representative of each c_i modulo p to t_i. Let S be the sum of their squared distances. Count ties by multiplying the numbers of attaining representatives, each one or two. Independently put

    b_i=dist(t_i,Z)²,   Δ_i=1−2dist(t_i,Z),
    γ_i=Δ_i if c_i=r_i, and γ_i=0 otherwise.

All quantities are rational and nonnegative. Any competing affine residue word c′ differs from c at d or more sites. At a changed site with c_i=r_i the alternative physical cost is at least b_i+Δ_i, including either convention at a half. Every site costs at least b_i. Thus every other coset costs at least

    V = Σ_i b_i + sum of the d smallest γ_i.

If S<V, c is the unique globally winning residue. Its independently rounded representatives give every closest physical word, the exact count, and enumeration with O(n) choices per output path. If S=V the value and one witness are certified, while other cosets can tie. If S>V this trial is inconclusive. Candidate codes or residues obtained by other methods can use the identical stopping test.

For equality, a small-budget exact tie check uses b*, the largest j≤n for which the sum of the j smallest Δ_i is at most S−Σb_i. Every competitor through S disagrees with r on at most b* sites. If b*≤d−1 and b*=O(log n), try all putative mismatch sets up to b*, interpolate F on any k unerased positions, verify all other unerased positions, deduplicate and reprice. The work is n^O(1+b*)poly(β,log p), regardless of the numerical p. One can skip this step when only one closest word is requested.

For the ordinary unpunctured homogeneous query the answer at t=0 is zero when the translate contains it. If an input excludes the physical origin, handle it explicitly in the coset containing it. If ordinary nearest lifts already include nonzero words retain them and remove zero from the count. If zero alone is nearest in this coset, change one coordinate to its best nonzero permitted scalar and take the least one-coordinate cost increase and all its ties. Compare that adjusted S with the same lower bound on every other coset. An ordinary CVP certificate for the zero word does not certify a nonzero first minimum.

For a family with many cosets, take k=n/2 and any split prime. Start with any unknown physical integer representative z of an affine residue c and form the target t by changing h<d/2 of its coordinates by ±1. The input receives t, the chart and translate, without c or the error locations. The decoder recovers c; the closest representative is z since p>2. Its cost h is below d−h. The index is p^(n/2). On an arbitrary coordinate cut with s sites the state dimension of this MDS code is min(s,k)+min(n−s,k)−k, since either projected rank is the minimum of the number of sites and k. Every binary decomposition has a cut with n/3≤s≤2n/3 and therefore at least p^floor(n/3) states at half rate. This comparison concerns explicit state enumeration on that cut. [Consecutive Fourier checks and width](CYCLIC_MINIMUM_CUTS_AND_FLAT_PRIME_CHARTS.md)

## A fixed-pole hit and the single-prime limits

Put π=1−X. A fixed-pole translate of an ideal L with pR⊂L is specified by πz−1∈L, with target t=0. The inverse of π modulo pR is (1+X+⋯+X^(n−1))/2. Thus the required translate modulo p is known directly and contains no zero residue when L is proper.

At n=64 take p=4481, a=1937 of order 128, and impose this pole condition at a³¹=3107 and a³³=1373. The allowed spectral sites are the other 62, a cyclic block starting at j₀=17. With q=1 this is a [64,62,3] code. At zero target the received r is zero. The actual 64-by-64 Welch–Berlekamp system above at f=1 returns E(T)=T+4117 and the sole nonzero residue c₆₂=−1. Evaluation gives −v⁶²(1−v)=1 at both v=3107 and v=1373. It follows that S=1<V=2. The only physical winner is −X⁶², and it is a strict pole word because any nonzero homogeneous word has grade at least three by the MDS distance or, on residue zero, grade at least p². The index is 4481^62. This example uses the original zero target, with no received-word errors supplied.

For the bare split prime P=(p,X−a) there is only one Fourier check, so k=n−1 and d=2. At its pole the nearest integer r=0 is not an allowed residue. Ordinary unique decoding at radius zero therefore never hits the required coset. Even if a candidate is otherwise produced, its nonzero residue weight h gives V=max(2−h,0) and S≥h. The test can certify at most equality at grade one. Single-site erasures can recover this exceptional case, with all ties tested as above. For p>3ⁿ grade one is impossible: any signed power u has nonzero πu−1 of absolute norm at most 3ⁿ and thus cannot give the pole. Nonvanishing follows also from |Nπu|=2.

There is a sharper restriction after the Jacobi similarity. Use the conjugate Jacobi half H vanishing at spectral indices n/2,…,n−1, take P at index zero, and generate H=(γ) with γ·bar γ=p. The affine image of the bare pole consists of y∈H with y(a)=γ(a)/(1−a)≠0. Its difference code modulo p is the preimage for HP, with dimension n/2−1 and distance d=n/2+2. But y is a nonzero word of the larger [n,n/2] half code, so wt(y)≥n/2+1=d−1. Every subset of exactly d−1 positions supports one word of this affine translate: the half code shortened to those positions is a line, and its extra evaluation at a is nonzero by the larger distance of HP. Prescribing that evaluation fixes the scalar. Thus there are binomial(n,n/2+1) equally nearest residue words in the Hamming metric, all beyond the ordinary unique radius at the zero target. Moreover physical score is p·q(z)≥p>n, whereas V=max(d−wt(y),0)≤1 at the zero target. The similarity preserves the original Euclidean problem. These estimates identify the missing Euclidean selection step on its image. [Jacobi half ideal and its generator](../../JACOBI_HALF_SYNDROME_SVP.md)
