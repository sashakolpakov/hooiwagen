# Independent audit of the grid image and mixed-moment contraction

Full saved-text review of [GRID_IMAGE_AND_MOMENT_CONTRACTION.md](GRID_IMAGE_AND_MOMENT_CONTRACTION.md): **PASS**, including the final `O(t+1)` operation bound and optional paired-seed chart link. This records the completed proof review previously sent to the parent and author. The final check reread only those subsequent edits. No candidate arithmetic, numerical experiment, mathematical source import, compilation, solver, checker or historical replay was executed, and no frozen artifact was edited.

## Exact image and cap scope

For nonsingular integral D, `y=Dx` is an injective rational chart, and its original integer image is exactly `Lambda_D=D Z^N`. The energy is `y^T D^-T G D^-1 y`. The stated Smith identity `U D V=S` gives precisely the congruences `(Uy)_i=0 mod s_i`; replacing this finite-index image by its saturation would be incorrect.

The membership SOS vanishes on the independent integer box through the cap exactly at points of Lambda_D through that cap. The reverse implication uses all verified interval-width bounds. Outside the cap, the SOS can impose extra interval restrictions, so the saved text correctly makes no global equality claim there. Zero exclusion is retained; an unscaled rational Gram does not have an asserted unit energy gap.

The index estimate for D consisting of all ordered B(b) outputs follows from Hadamard and Minkowski's second theorem in length units. The dual-metric covolume ratio is the ordinary integer index, giving `log |det D|=O(N log(N+1))`. This bounds its bit length, not the numerical number of quotient elements. A replacement frame needs a separate product bound, as the note states.

## Exact bounded-order contraction

Expand `P^a` into at most L^a ordered ridge choices and the bth power of a dense quadratic into at most `N^(2b)` coordinate monomials. For a fixed term, the a-variate exponential generating function has truncation box `(Delta+1)^a`. Its coefficient at alpha, multiplied by `product alpha_j!`, is exactly the marked product of the corresponding ridge powers. Coordinate moments are needed only through degree `a Delta+2b`.

The displayed interval-power-sum recurrence follows by telescoping `(v+1)^(k+1)-v^(k+1)` and is valid also for negative integer endpoints. Empty intervals, fixed coordinates and prefix intervals are handled without scanning their numerical lengths. Naive truncated convolution already fits

    [(L+1)(Delta+1)(N+1)(t+1)]^O(t+1).

The final `t+1` correction is necessary to include endpoint/cardinality work when t=0. The same bound covers all pairs a+b<=t, including their polynomial count.

The alternative exact tensor representation also checks. A univariate polynomial in a linear form has bond at most Delta+1 by the binomial update. Direct sum gives the stated ridge-sum bond. A dense quadratic has bond at most N+2 by retaining its accumulated value and open linear cross-term contributions. Kronecker products therefore give the saved product-bond bound for the moment polynomial. This does not require small cut rank of the original metric.

## Numerical degree, height and the optional orbit chart

The univariate coefficient supplier is explicit: multiply the interval factors and then take the required integer power. Its numerical degree and output size are charged. The factorial, power, input-rational denominator and endpoint bounds give polynomial bit length in N, t, Delta and the supplied heights. Expanding combinatorially many terms multiplies operation counts; it does not raise original coefficient height to the tth power in the bit-complexity bound. No general efficient extraction from an exponentially high-degree circuit is assumed.

The final optional link to [SHORT_MODULE_GENERATOR_ACQUISITION.md](SHORT_MODULE_GENERATOR_ACQUISITION.md) is valid. Its separately proved orbit-D index bound, signed block-shift action and centered-coordinate bound supply at most 2N ridges with membership coefficients of bit height polynomial in N. That result was fully reviewed in [FULL_INPUT_PAIRED_GENERATORS_INDEPENDENT_AUDIT.md](FULL_INPUT_PAIRED_GENERATORS_INDEPENDENT_AUDIT.md). The transformed dense energy retains its own original-height cost; the moment note explicitly preserves it. The generic chart theorem does not depend on choosing this optional chart.

## Exact result and remaining operation

Once the input frame and coefficients have been acquired, this is a deterministic exact supplier of pinned mixed moments on the independent PRODUCT grid. It keeps the full membership polynomial and original energy in the integrand, but does not sum only over its zero locus, implement a threshold indicator, count original through-cap words, or select a minimum. The saved distinction between those tasks is essential and correct. Numerical quotient size, separator width and filtered readout remain separately charged; no uniform exact-SVP conclusion follows.
