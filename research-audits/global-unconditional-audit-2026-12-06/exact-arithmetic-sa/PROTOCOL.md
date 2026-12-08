# Exact-arithmetic SA control

Before outcomes, fix the Gaussian ring R=Z[X]/(X^2+1), graph slope
H=1+2X and modulus 4. Test the homogeneous threshold B=3. Independently
enumerate the physical box [-1,1]^4 and the energy-four boundary to establish
the true answer. This is a single diagnostic, not a growing-family theorem.

Use twelve Boolean variables: magnitude and sign for each of x0,x1,y0,y1,k0,k1.
Each integer value is m-2ms, so its range is {-1,0,1}. The graph equations are

    y0-x0+2*x1-4*k0=0,
    y1-2*x0-x1-4*k1=0.

Physical energy is m_x0+m_x1+m_y0+m_y1, constrained between one and three.
The physical magnitude bound one follows from the cap. The two quotient
bounds one follow from the graph equations and physical bounds. Zero sign
duplicates are allowed and do not change satisfiability.

Test SA degrees two, three and four in that order. At degree d retain every
literal-cylinder nonnegativity through degree d. Multiply each equality
by every cylinder through d-2 and each energy inequality through d-1.
All polynomial products are multilinearized using Boolean identities.
Normalize the empty moment to one.

Use numerical LP only to propose a solution or a Farkas certificate. Convert
it to rational numbers and verify every required identity and inequality
exactly. An uncertified numerical status is inconclusive. Store the sparse
rational certificate and explicit matrix statistics. This test can assess
these concrete levels, not disprove polylogarithmic certificate depth.
