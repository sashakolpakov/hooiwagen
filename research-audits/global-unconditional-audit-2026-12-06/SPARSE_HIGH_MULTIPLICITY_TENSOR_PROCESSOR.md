# Sparse distinct factors allow high tensor degree within the budget

The sparse model can bound the number of DISTINCT factors per column and
the number of columns per relation, while allowing large numerical degree.
The processor below is complete for its declared exact-Gram tests. It
does not prove those tests succeed on every lattice input.

## Dictionary and multiplicities

Let E be dyadic cyclotomic of degree n=2m, let L have E-rank R, and supply
p nonzero input-derived E-linear forms ell_j. Charge all written module,
metric and form heights. Fix distinct-factor limit t, relation-support
limit u, and numerical degree limit K_max. At each K<=K_max use columns

    P_s(x)=Norm_rel(product_j ell_j(x)^(s_j))/g_s,
    s_j>=0, sum s_j=K, #{j:s_j>0}<=t.

Here g_s is the FULL Gaussian value-ideal generator. The column count is

    P_K <= sum_(a=1)^min(t,p,K) binomial(p,a) binomial(K-1,a-1).

Across all degrees it is at most (p+1)^t (K_max+1)^t. This counts
multiplicities rather than ordered K-factor lists. Different total degrees
are never combined under one homogeneous norm bound.

For each distinct support, acquire the local catalogs in
[weighted value normalization](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
once. Each catalog is independent of weights and has at most t^t entries.
For every multiplicity vector a minimum dot product gives the extra local
divisor. Catalog acquisition costs t^O(Rt) times polynomial field/bit
factors, including on nonfree modules. Only residue primes of size less
than t contribute beyond individual image ideals. Expanded divisors can
have O(K) times the input bit size; this output cost is charged.

## Exact local contraction without a K-factor permanent

Put S=H^(-T), in the linear-first convention. Represent a degree-K local
polynomial in Sym^K(C^R), of dimension

    M_K=binomial(K+R-1,R-1) <= (K+1)^R.

Power the t linear forms and multiply their local coefficient arrays.
Repeated squaring or graded multiplication costs (K+1)^O(R) field
operations, with polynomial t and log K factors. The global degree-Km
array is never formed.

For multiindices alpha,beta of total K, the local monomial Gram is

    <X^alpha,X^beta>_S
      = (product_j beta_j!)/K!
        * [Y^beta] product_i (sum_j S_ij Y_j)^(alpha_i).    (1)

The coefficient counts assignments to repeated column types. Multiplying
by product beta_j! gives the repeated-row/column permanent, and the
symmetric convention divides by K!. At S=I this is alpha!/K! on the
diagonal, fixing the normalization. Computing all entries and contractions
costs (K+1)^O(R) field operations. Factorials and coefficients have
O(K log K+K H) bit length for written local height H.

For local polynomials f_s,f_r, acquire their contraction c_sr in E.
The global exact Gram entry is

    Gamma_sr=Norm_rel(c_sr)/(g_s conjugate(g_r)).           (2)

Relative norms are determinants in the written field. This is an actual
positive polynomial feature Gram, whose kernel is precisely the space
of physical identities. An entrywise upper-bound matrix would not justify
the same identity quotient.

## Complete small-support coefficient acquisition

For each support of at most u degree-K columns, realify (2), quotient
its exact identity lattice by integer normal forms, and solve coefficient
SVP in dimension at most 2u. The existing support routine uses 2^O(u^2)
enumeration nodes and polynomial bit cost. It finds a strict certificate
whenever the written integer span contains one:

    kappa B^(Km)<1.

Gaussian integrality makes the lifted polynomial zero on every through-B
word. At most 2u primitive zero-lock steps capture the span of originally
strict support vectors and can add conditional equations. Fixed original
metric size reduction controls lift heights as in the
[sparse processor](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md).
Acquired equations still require validated useful readout or exclusion.

A conservative structural bound is

    (p+1)^O(tu) (K_max+1)^O(tu+R+1)
       * t^O(Rt) * 2^O(u^2) * poly(n,H).                  (3)

This charges all degree stages, catalogs, Grams, explicit normalization
output and failed supports. For polylogarithmic t,u,R,log p,log K_max,
the bound is quasipolynomial in n and polynomial in original written
height. K_max exponential in written height is not covered.

## Sketches and stronger references

The [recursive tensor JL theorem](SPARSE_RECURSIVE_TENSOR_JL.md) applies
with m embedding leaves and local dimension M_K. Increasing K does not
increase the number of embedding leaves; its local array remains affordable
in this regime. Exact validation and identity-preserving numerical handling
remain required. Full Gram acquisition is a priced fallback.

Proved local SOS improvements can strengthen individual columns or a whole
Gram if they give a valid common reference. Best individual bounds cannot
simply replace diagonal entries while leaving old off-diagonal entries
unchanged. Shared-variable identities and affine shifts need their
separate contractions. The [six-factor repair](MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md)
and [rounded graph repair](ENERGY_ROUNDED_MIXED_PAIR_GRAPH_REPAIR.md) illustrate
useful corrections and arithmetic conditioning.

This removes the low-total-degree restriction from sparse search. It does
not prove uniform useful capture for arbitrary thresholds. No experiment
or frozen artifact was changed in deriving this operation.

The subsequent [powered convex coefficient search](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
searches a strictly stronger reference on each support: it recomputes the
norm of P_c^d as a convex polynomial in c and approximates the best sharp
continuous pointwise constant in that integer span. Its extra costs are
(d+1)^O(u), local numerical degree kd, and bounded-dimensional integer
convex optimization. The [fixed exact control](powered-mixture-acquisition/README.md)
acquires a two-column relation after squaring when the entire original
coefficient lattice has no strict certificate.
