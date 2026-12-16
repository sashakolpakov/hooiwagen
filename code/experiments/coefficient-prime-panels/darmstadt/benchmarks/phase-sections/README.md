# Exact saturated sections of the official rank-512 ideals

On each official rank-512 input, four saturated rank-256 sections have **256 signed shortest vectors each**. Another 64 saturated rank-192 sections have **128 signed shortest vectors each**. Their squared minimum is **570,672,586,605** on seed zero and **575,923,014,045** on seed one. These are sections of the organizer ideals; the original full-rank minima remain open.

Let R=Z[X]/(X⁵¹²+1). The fixture supplies three signed original words x,y,z per input. At degree d=128 the section is the full intersection of the official ideal with the span of x,Xʲy over Q(X⁴), for j=0,…,3. At d=64 it is the corresponding span of x,Xʲy,Xᵏz over Q(X⁸), for j,k=0,…,7. In each section the complete shell comprises the 2d signed subfield rotations of its cheaper generator. The checker regenerates the canonical organizer HNF from its evaluation root and index and compares its complete byte hash to the pinned public input. The compact fixture contains the six original words, the certified numerical inequalities, and the expected digest of every sorted signed shell.

## Reproduce

Run with Python 3, NumPy and python-flint. The checked environment used NumPy 2.4.4 and python-flint 0.9.0.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py
```

A single input can be selected with `--seed 0` or `--seed 1`. The verifier prints the original grades, section counts, signed shell sizes and process CPU times. Starting from this fixture, verification took 8.33 and 7.21 process CPU seconds on the measured host, including verification of the complete organizer HNF, Gram certificates, saturation and signed shells. The fixture starts from supplied signed words and certificate matrices. These times exclude searching for the words and constructing the certificates.

## Why the certificate covers the whole section

For one phase, take all d subfield rotations of each generator as physical rows and let B be the cheaper generator’s squared norm. Their Gram divided by B splits into Hermitian blocks of size two or three at the d roots of Tᵈ+1. For each certified coefficient bound H, the checker verifies HG−I is positive definite. Thus every vector through B has squared coefficient length less than H, also for real coefficients. On integral coefficients of squared length m, at most m coordinates are nonzero. For m≤3, all sums of two or three signed monomials from the three donors are priced in the original integer coordinates, modulo a common rotation and cancellation. Only single signed copies of the cheaper donor attain B.

For each larger m the fixture has one of two exclusions. The first checks that every m-coordinate principal Gram has least eigenvalue greater than 1/m by subtracting the largest m−1 absolute off-diagonal entries from each physical diagonal. The second gives a positive dyadic matrix at each Fourier place. In the ordinary coefficient space these represent a positive matrix D with G+D greater than tI for a rational t. The verifier proves the inequalities by outward-rounded trigonometric intervals and the leading Hermitian minors. Conjugate places use conjugate matrices and give a real physical form. Its ordinary diagonal is constant on each donor’s rotation bank. The bank value is the mean of the corresponding place diagonals. If δ is their largest mean, the spectral norm of D restricted to the occupied coordinates is at most its trace, hence at most mδ. This yields the strict checked lower bound m(t−mδ)>1 for the physical grade divided by B.

For saturation, a minor formed from all d coordinates of each of two or three selected packets equals, up to sign, the norm of the corresponding small polynomial determinant. The gcd of those ordinary minors is a multiple of the saturation index. The fixture’s sections have index one or two. In the latter case the binary row rank drops by one. The unique nonzero null vector is fixed by rotation, so it is constant on each donor bank. The checker finds that parity pattern, verifies its integral half representative in the original ideal, and checks that its number of odd positions divided by four reaches or exceeds H. Every member of the extra half class therefore lies above B. Finally, the program constructs each complete signed orbit, checks the original equation for every vector and hashes its sorted coefficient arrays. No lattice reducer is invoked.
