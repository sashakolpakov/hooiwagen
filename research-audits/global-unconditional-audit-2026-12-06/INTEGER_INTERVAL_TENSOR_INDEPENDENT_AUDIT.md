# Independent review of integer-interval sparse tensor certificates

Full-text review of [INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md): **PASS**. This review used the displayed identities and source text only; no candidate arithmetic, executable import, compilation or experiment was performed.

For `t=j+u`, the two adjacent factors contribute `u(1-u)`. The remaining factors are bounded by the corresponding integer factorials, giving `(j+1)!(d-j-1)!`. Dividing by `d!` gives the stated `1/(4d)` bound, with endpoints included. The translated binomial is integer-valued at every integer, including negative integers. Its value ideal is the unit ideal when the measurement is primitive, since measurement `m+1` is attained and gives value one. Primitivity is unnecessary for the strict certificate.

The dual-norm inequality places every real cap-ball measurement in the required interval. Summing the squares gives the strict bound `M/(16d^2)<1`, and its real zero set is exactly the simultaneous measurement grid. Full row rank makes this locus finite but does not acquire its minimum-energy lift. The stated affine-fiber objective retains its linear term and correctly requires closest-vector readout for nonzero offsets.

The circuit and height costs charge numerical `m`, the supplied measurements, and output size. In the saved degree-32 setting, `K=3I+T+T^T >= I` implies physical radius three. The integer rows of `193 B_0`, `m=579`, and degree `2318` are therefore a valid symbolic specialization. Ideal membership and original-word integrality remain necessary. The transfer's numerical index cost is separate from the equation's compact representation; no unrestricted quasipolynomial conclusion follows.
