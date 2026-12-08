# Frozen large-prime centered-event assessment

Use only the existing public input n=128, p=4294968833, r=3579871529. Set B=16,
the number of leading energy coefficients needed for the n/8+1 universal theta
coordinates. This is a representation assessment, not an asserted minimum.

Construct succinct rank/select descriptors for the wrap events of each centered
coordinate a_j(t), for slopes n^-1*r^j and the bijective reparameterization r^j.
Use signed centered slopes to minimize each coordinate's wrap count. Compute
event counts from endpoint floors without expanding events. Check selection at
fixed ranks 1,2,3,floor(K/2),K-2,K-1,K when valid. The maximum coordinate count
lower-bounds simultaneous fixed-floor affine intervals. The sum counts coordinate
events; it does not assert that their times are all distinct.

Use exact first-moment arithmetic to lower-bound nonzero signed scalar orbits
with baseline energy at most B-1. In these orbits the first positive normalized
coordinate-cost coefficient is inside the cap. Distinct orbits have disjoint
absolute-residue sets and hence different first exponents. This bounds explicit
distinct raw cost responses, not arbitrary scalar theta aggregation.

Validate the formulas by small-residue scans for (n,p,r)=(2,5,2), (2,13,5),
(2,17,4), (4,17,2), (4,41,3). These are arithmetic formula controls, not new SVP
cases. The large input permits no p-sized residue, orbit, event, or coefficient
vector loop. Prime validation may trial-divide through sqrt(p). Freeze sources
before the run, enforce a 30-second whole-process cap, and retain failures. No
unitary-neighbor theta DP is run on the large prime.
