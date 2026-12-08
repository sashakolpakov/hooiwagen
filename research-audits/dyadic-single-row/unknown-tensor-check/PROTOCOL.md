# One frozen control for a hidden rational tensor shape

Alexander Kolpakov

The fixture uses n=r=2, the Gaussian ideal (1+i), its ordinary coefficient metric, and the rational track Gram with rows (2,1/2) and (1/2,3). In the indicated ideal basis the native Gram is twice that track Gram tensored with the 2-by-2 identity. Starting from the 4-by-4 identity, add the listed source column multiplied by the indicated integer to the target column, in this fixed order (zero-based target, source, multiplier):

    (0,3,2), (2,0,-1), (1,2,3), (3,1,1), (0,1,-2), (2,3,2), (3,0,-1).

Only the resulting ordinary Gram and mark enter the solver. Run it once, with a 45-second wall-clock limit. Find the saturated integral commutant by Smith decomposition and use the exact adjoint Hilbert–Schmidt Gram. Apply PARI qflllgram once. Take the ordinary connected components of the reduced basis under nonorthogonality, checking integral direct sum, orthogonality and the mark action before trusting them. Decline if the mark does not permute suitable equal-length component orbits. Try all selections of one component from each orbit for the rational track algebra, verifying multiplication, identity and dimension. Split a verified algebra using its integral Hilbert–Schmidt order, and accept only a reconstructed full integral tensor chart with a positive rational track shape. Reprice all of its predicted shortest words in the original Gram. Compare the complete signed shell against the fixture in the scoring harness. No retry, second parameter set, or larger-dimensional decomposition is part of this check.
