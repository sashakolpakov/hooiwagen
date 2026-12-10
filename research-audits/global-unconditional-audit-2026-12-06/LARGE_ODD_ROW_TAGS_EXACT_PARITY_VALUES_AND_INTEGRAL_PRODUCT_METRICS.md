# Large odd row tags: exact parity values and integral metric tests

Constructive note, 10 December 2026. The bank below has fully acquired arithmetic, an original-word reader and a charged ordinary quantum stage. Its metric conclusions concern this bank and the stated metric classes, not every large tensor bank. No mathematical program, experiment, test, build or publication edit is used.

## 1. A numerical high degree with only N-squared coordinates

Let L have an actual ordinary basis, with positive integral unimodular Gram G of rank N>=2. A source word has coordinates z in Z^N. Let h>=3 be an ODD numerical integer and put

    a_h(z)=(z_1^(h-1),...,z_N^(h-1)),
    Psi_h(z)=a_h(z) z^t in Mat_N(Z),   P=N^2.                 (1)

These are written selected coordinates of an unsymmetrized degree-h tensor. No full degree-h monomial dictionary is formed. In particular h may be of order N*P, or of general quasipolynomial numerical size, while P stays N^2.

The ACTUAL ordinary value lattice is exactly

    Lambda={X in Mat_N(Z): X_ij=X_ji mod2 for i<j}.            (2)

Indeed, h-1 is a positive even integer, so every value has X_ij=z_i z_j mod2. Conversely Psi_h(e_i)=E_ii. For i<j, subtracting the diagonal terms from the two actual values gives

    Psi_h(e_i+e_j)-E_ii-E_jj=E_ij+E_ji,
    Psi_h(e_i-e_j)-E_ii+E_jj=-E_ij+E_ji.                    (3)

Each displayed pair is a basis of the parity-equal off-diagonal coordinate lattice, of determinant two. Different pairs have disjoint off-diagonal coordinates. Therefore the P actual values

    Psi_h(e_i), and Psi_h(e_i+e_j), Psi_h(e_i-e_j) for i<j   (4)

are a Z-basis of Lambda: diagonal elimination makes their basis matrix block triangular, with exactly the pair blocks in(3). The index in Mat_N(Z) is 2^(N(N-1)/2). The same actual lattice and basis work at EVERY odd h>=3. There is no odd factorial divisor or unproved translation closure: only the coordinates 0,1,-1 are used to prove equality. In particular 2 Mat_N(Z) is contained in Lambda.

## 2. Primitive tags and a complete original line reader

If z is primitive, gcd(z_1^h,...,z_N^h)=1. Integer Bezout on these diagonal entries gives an integer functional on all Mat_N(Z) taking Psi_h(z) to one. Its restriction proves that Psi_h(z) is primitive in the ACTUAL Lambda. This is a proof of primitivity, not a supplied unknown-word Bezout oracle.

Given a nonzero rational matrix X representing an ordinary line, select any nonzero row and divide that row by its rational content to obtain a primitive integer vector z*. Test whether ALL P entries of X are proportional to Psi_h(z*), using one nonzero pivot and exact cross multiplication. If the test fails, the line contains no nonzero tag. If it succeeds, its complete original inverse image is

    {z in Z^N: Psi_h(z) in Q X}=Z z*.                       (5)

For necessity, every nonzero row of an actual Psi_h(z) is a nonzero scalar multiple of z. Thus a tag on the submitted line forces the original rational direction just read. Homogeneity proves sufficiency. Original primitivity gives the entire integer line. Evaluate the original Gram on +/-z* and any stated cap; no independent h-th-root choices, exponential sign enumeration or physical-word amplitude measurement is needed.

A positive integral metric H on Lambda has only primitive units. Hence, if an H-unit X passes this projective test, primitivity of both X and Psi_h(z*) actually gives X=+/-Psi_h(z*). In particular the reader never treats an arbitrary integer combination of values as a source value.

## 3. Actual metric acquisition and ordinary quantum price

Let U be the explicit P-by-P integer matrix of the actual values(4) in raw matrix coordinates. Every positive integral metric on Lambda has the unique form

    H=U^(-t) K U^(-1),   K a positive integral symmetric matrix. (6)

Thus transporting a WRITTEN candidate metric and verifying integrality/positivity are exact polynomial-bit operations on this actual lattice. Conversely a source-derived K supplies an acquired integral metric. Formula(6) does not solve the task of finding a K that protects an unknown first word.

The ordinary unit-listing theorem, with its proved short-advice bootstrap, applies in dimension P=N^2. If a supplied or independently acquired finite bank of such metrics makes one original first tag a unit, listing units, applying(5), and comparing the original energies recovers an original first. The quantum cost per metric is P^O(log P) times a fixed polynomial in the written metric/source bits and log of the failure allocation. Bank size and every unsuccessful metric are paid. An artificial scalar extension is unnecessary for these rational tags and ordinary metrics; if used, its additional ordinary dimension must still be charged.

Acquisition of(2)--(4) uses P written values of entries 0,+/-1. Tag evaluation and the reader have polynomial dependence on numerical h and the input/candidate bit lengths. A cap z^tGz<=B gives |z_i|^2<=B(G^-1)_ii, so power heights are O(h) times polynomial original written height. For h=O(NP), all these classical costs are polynomial in N and original bits; for h=QP(N), they are QP(N) times a fixed polynomial in original bits. Large degree does not enter the ordinary quantum rank through an unconstructed full Veronese space.

There are explicit input-derived nonproduct controls. K=I_P in(6) gives precisely the known unit basis(4). More anisotropically, order its first N columns as Psi_h(e_i), and take K=G direct-sum I_(P-N). This is an acquired positive integral metric depending on G. Its unit list consists of the original-G unit vectors in the first block and the explicitly known remaining basis directions. The latter include the tags of e_i+/-e_j. This is a fully priced metric/control, but it supplies no new coverage of a first word of arbitrary coordinates. Increasing h does not create additional unit directions for these controls.

## 4. Exact test of product metrics on the same actual lattice

Let A be any positive rational symmetric N-by-N matrix. Consider ONLY the product metric

    H_A(X,Y)=sum_(i,k) A_ik (row_i X)^t G (row_k Y).
    H_A[Psi_h(z)]=A[a_h(z)] G[z].                           (7)

If H_A is integral on Lambda, then A is integral. First, 2 Mat_N(Z) subset Lambda implies that 4 A_ik G_jl is integral for every i,k,j,l. Since G has content one, integer Bezout on its entries gives 4A integral. It remains to exclude a dyadic denominator.

Suppose e>=1 is the least integer such that C=2^e A is integral; necessarily e<=2 and some entry of C is odd. Pairing the actual E_ii with every actual Psi_h(z) and clearing 2^e gives, modulo two,

    (sum_k C_ik z_k) (sum_l G_il z_l)=0
    for every z in F_2^N and every i.                       (8)

Here z_k^(h-1)=z_k as a function on F_2. Every row of G is nonzero modulo two because G is unimodular. The product of two nonzero homogeneous linear forms over F_2 cannot be the zero function: if equal, choose a point where that form is one; if distinct, they are independent and jointly attain(1,1). Thus (8) forces every row of C to be even, contradicting minimality of e. This proves the claim.

Consequently a nonzero z has A[a_h(z)] a positive integer, and

    H_A[Psi_h(z)]>=G[z].                                    (9)

No product metric(7) integral on the actual Lambda turns a word of original grade greater than one into a unit. This is an exact integrality/retention calculation for this entire product-metric class, not a bound on arbitrary nonproduct metrics in(6).

For the literal inherited tensor metric take A_ik=G_ik^(h-1). It is positive definite: it is the Gram of the independent tensors b_i^(tensor(h-1)). Its actual bilinear content is one, since H_A(E_ii,E_jj)=G_ij^h and the gcd of these entries is one. Thus content normalization does not remove the factor in(9). This computation uses the actual value lattice, not a free coefficient overmodule or a low-tap ceiling.

## 5. Remaining constructive question and source scope

The open target on this explicit bank is an input-derived NONPRODUCT integral K in(6), or an affordable bank of them, whose unit condition covers one original first and whose construction uses the actual G. The elementary product calculation does not decide that target, and no moment-metric exclusion is asserted here.

The primitive original-line and ordinary integral-unit composition follows the already published [compressed odd-power tags](COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md) and [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md) at publication commit5afef8f2db2cf4de9427f84d7f003ce383a12fa6; the former was freshly FULL-read for this comparison, while the full quantum proof chain is retained. Equations(1)--(9), the explicit actual basis and the exact product-integrality proof above are elementary new calculations in this audit. They introduce neither a source minimum nor an unpriced coefficient/metric oracle.
