# Public rational line plus exact induced-metric search

Freeze this pipeline before execution. The selector receives only n,Q,H. Reconstruct U_i as the nearest rational to H_i/Q with denominator at most floor(sqrt(Q)), set rho=H-QU, compute the saturated ideal by dual HNF, then its full Gram/action. Gate: det(G)<Q^n. Use orbit_cone_v2, lex mode, 100,000 nodes and 10 seconds including cone setup. Whole workers have a25-second external cap. Global certification requires completed unary minimization and mu^n det(G)<=Q^(2n).

Inputs, in order:
1. Known nonprincipal degree32 ideal (193,X-94), compiled without a supplied minimizer with H=1+2X modulo4. Use U=c/193, c_j=center_193(32^-1*94^-j). From its centered standard basis take smallest squared column norm B, put C=2n, choose least dyadic a>=16C(B+2), T0=(1+a^2)(B+1), and least dyadic Q>max(4T0^n,193(1+a+C)(1+a)(B+1)). Round QU coefficientwise to H0=1+2X modulo4, upward half-ties; add a at the constant coefficient. This is a new presentation of a known source, not a fresh distribution.
2. Public degree32,Q=2^100 example H=1+(Q-16)c/193 from SCALAR_GRAPH_FRAME_INDEX.md. Check known answers only after selection.
3. Previous incomplete orbit cases dense-n8-q16, dense-n16-q4, dense-n16-q8, dense-n16-q16, half-prefix-n16-q16, unchanged from global_graph_fixtures.json. Record every decline, incomplete result and timeout.

Source ideal/basis are not selector inputs. After execution compare recovered saturation with the known source on both degree32 fixtures; check physical membership, witness energy, and global certificate. On the new prefix fixture also run companion inverse-row recovery, recording its actual result without using it to change parameters or supply selector data. Preserve original frozen files.
