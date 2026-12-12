# Certify local native cuts without a full rational sketch

Let \(L\subseteq\mathbb Z^U\) be the span of the coefficient rows of a written Laurent atom bank. Suppose an actual row \(w_*\) satisfies exact affine constraints \(Aw_*=b\), and let \(Bw_*\) be its physical reading. For a singleton native score and carry the constraints can say that the target-monomial and unmarked-count columns equal one, that certified zero-native atoms vanish, and that the physical word has the fixed score and raw carry. If a chart contains several genuine words, unmarked count one is a trial hypothesis rather than an emptiness assumption.

The following two tests give exact modular information without recovering the full rational or integer coefficient lattice. A positive result names a new physical window. They charge the existing Laurent evaluation transfer and do not contain a table of the original prime residues. [Factor-free Laurent fingerprints](COMPOSITE_LAURENT_FINGERPRINTS.md)

## The smaller constraint image controls sufficient precision

Let \(\Delta\) kill the quotient \(\operatorname{sat}(AL)/AL\). For an output modulus \(m\ge2\), set \(Q=m\Delta\). Then
\[
 \{Bw\bmod m:\ w\in L,\ Aw=b\}
 =
 \{B\bar w\bmod m:\ \bar w\in L\bmod Q,\ A\bar w=b\bmod Q\}.
\]
The claim assumes that \(b\) occurs in \(AL\), as it does for the actual singleton target. To prove it, lift \(\bar w\) to \(w\in L\) and subtract \(w_*\). The error \(Aw-b\) belongs to \(AL\cap Q\mathbb Z^{\operatorname{rows}(A)}\). Integer Smith coordinates show that this intersection is contained in \(m AL\), since each nonzero invariant factor of \(AL\) divides \(\Delta\). Lift \((Aw-b)/m\) into \(L\) and subtract \(m\) times that lift. This restores \(Aw=b\) exactly and retains \(Bw\bmod m\).

Only a full rational sketch of the **constraint image** \(AL\) is needed to obtain such a \(\Delta\). Given an integral sketch \(S\subseteq L\), compute \(AS\) and check whether it spans \(AL\) rationally. Its proposed rational annihilators are written Laurent combinations, so a sufficiently large modular fingerprint with a coefficient bound certifies the rank. The exponent of \(\operatorname{sat}(AS)/AS\) then suffices, even if the full sketch \(S\) has deficient rational rank. The rank check and exponent calculation need no factorization.

There is also a bound without any sketch. Bound the entries of the transformed coefficient rows \(A c_v\) by \(H\ge1\), where \(c_v\) denotes an original coefficient row, and put \(r_0=\min(U,\operatorname{rows}(A))\). The largest Smith invariant factor of \(AL\) divides a nonzero maximal minor, so it is bounded by \(D_A=(r_0\max(1,H))^{r_0}\). If \(AL=0\), take \(D_A=1\). Take \(Q=m^{1+\lceil\log_2 D_A\rceil}\). For each prime dividing \(m\), this supplies enough extra valuation to repeat the same exact correction. Its bit length is polynomial in the constraint dimensions and entry bounds. More generally \(Q\) can be any multiple of \(m\) which supplies this extra valuation at those primes. Thus an exact modular section is available on any priced atom bank, although its projected output can have no useful low-modulus restrictions.

## Validate a proposed correction instead of acquiring the whole module

For a small physical linear mark \(\lambda\), seek \(h\) over \(\mathbb Z/Q\) with
\[
        (Q/m)\lambda^{\mathsf T}Bw
                     = h^{\mathsf T}Aw \pmod Q\quad\text{for all } w\in L.
\]
This is one Laurent identity modulo \(Q\), with coefficients coming from the mark and its correction. If the identity is verified, the desired reading is
\[
               \lambda^{\mathsf T}Bw_*
                   = (h^{\mathsf T}b)/(Q/m)\pmod m .
\]
Compute \(h^{\mathsf T}b\bmod Q\) first. It must be divisible by \(Q/m\) if an actual target row exists. A divisibility failure rules out the singleton affine hypothesis on that arm.

A small set of quotient evaluations proposes \(h\) by Smith arithmetic. Certify it using fresh quotient evaluations of the residual, with failure budget charged per test. They can be the factor-free composite samples, or an unramified evaluation for an already written prime power. The successful certificate prices only the one proposed form. It does not require the sampled rows to span \(L\bmod Q\). If validation fails, add the new evaluated rows to the proposal system. Its affine set of possible \(h\) strictly shrinks, losing at least half its size or becoming empty. For \(s\) correction coordinates, at most \(s\log_2 Q\) such strict updates are possible. All masks in a finite bank can use the same proposal and validation transfers, including those on other raw carries represented by the same multi-output graph. Allocate confidence to fresh tests in adaptive rounds.

This is complete at sufficient precision. If a mark is constant modulo \(m\) on the true affine section, the stabilized local identity implies that its scaled functional kills the kernel of \(A\) on \(L\bmod Q\). It therefore defines a functional on \(A(L\bmod Q)\). Over \(\mathbb Z/Q\) any such functional extends to the ambient constraint coordinate space. In Smith coordinates a cyclic generator \(d_i e_i\) with \(d_i\mid Q\) has order \(Q/d_i\). Its image under the functional must be divisible by \(d_i\), so one can extend it to \(e_i\). Returning to the original coordinates gives \(h\). Thus on an occupied singleton chart a fully verified lack of a correction at sufficient precision certifies that the specified mark is not fixed by the coefficient-lattice section. It need not imply that the actual physical search is hard.

One can also treat both \(\lambda\) and \(h\) as unknowns and certify the resulting relation module by testing its generators. A failed test adds a strict constraint on this one module. Project the certified solution to the \(\lambda\) coordinates modulo \(m\) to obtain all readable congruence rows at once. This works over composite \(m\), with Smith arithmetic in place of field elimination. Let \(F\) be the common affine physical section of these rows. A uniformly sampled readable row accepts every \(x\in F\). For \(x\notin F\), its evaluation difference from the true residue is uniform on a nontrivial subgroup of \(\mathbb Z/m\), so it accepts with probability at most one half. Thus the mean retained physical mass is at most \((1+\Pr_{\mathrm{amb}}[F])/2\). Measure the actual retained mass with the one-counter transfer before choosing a row. This prices one useful gate if the affine section already leaves enough ambient mass outside it. Further cuts must pay for the previously accumulated guards.

A proposed low-modulus symbol or parity gate is priced by one counter. For the singleton objective, exhaust the **first certified** gate on each arm. If it has no genuine word, that arm cannot contain a singleton at the named target. There is no reason to try more corrections on that same arm. If the arm might contain several genuine words this is not a certificate of global emptiness. Low additive isolation scores give a genuine singleton trial without providing the score or word.

## Blind score and carry replay

Use the degree-eight \(p=353,\ \omega=304\) coefficient shell at trial grade 6. The original score weights come from the earlier finite fixture. This replay takes neither a supplied score value nor a supplied raw carry. It scans all attained scores and carries \(-353,0,353\). Two p-free extrema passes, with raw moduli 6 and 18, certify which earlier score atoms can be used as true zero nuisances. In particular the coarse earliest range for score \(-12\) crosses the target zero, and its modulo-18 refinement has strictly negative extrema. This lets the entire earlier atom be used without a native membership query. The refined gate itself keeps multiple words on the winning score arm.

Two composite proposal evaluations modulo 900, in degree 24, jointly test the modulus menu \(2,3,5\) at squared precision. A separate degree-40 unramified validation certifies the selected correction modulo 4. On the second surviving score/carry arm, score \(-11\) and carry zero, the recovered mark is
\[
                     x_0+x_4=0\bmod2.
\]
Direct affine sectioning modulo 2 leaves this mark free, as the full independent coefficient audit checks. The selected window contains five physical words instead of eight, and the native verification gives the minimum \((-1,1,0,0,1,1,1,-1)\). Including the earlier failed arm, the replay pays 10,873 extrema transitions, 7,646 proposal transitions, 3,823 fresh validation transitions, and 6,656 cached physical-prefix states over two correction checks and two physical windows.

An independent control scans cyclic periods 2 through 12 in 42,053 transitions. It chooses the pair \(11,12\) by projected rank and exponent. Their full coefficient sketch has rank 17, while the true coefficient rank is 19. The smaller constraint projection already has the true rank 16 and the true largest invariant factor 6. This confirms on actual data why the local precision test can succeed before a rational full-sketch acquisition. The control is a separate calculation from the actual correction search. The finite proof does not show that all input charts admit a useful correction mark. [Replay](../code/experiments/local_native_section_cut.py)
