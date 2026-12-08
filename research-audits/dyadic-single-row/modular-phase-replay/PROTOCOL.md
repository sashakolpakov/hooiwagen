# Fixed checks for physical modular energy phases

The elementary cases are the four ordered pairs from \(n\in\{8,16\}\) and \(Q\in\{16,32\}\). The scaled cases are \(n=16\) and \((b,Q)=(2,64),(4,256)\). All cases compare to slope one.

For each case, construct the negacyclic matrices over the integers. Check the entire standard graph basis Gram modulo \(2Q\). Compare centered residue energies pointwise on zero, all signed coordinate vectors, boundary representatives and 64 fixed-seed pseudorandom inputs. Separately calculate every element of the binary kernel of the skew shift from its period-two description and check the description by Gaussian elimination. Use the proved guard \(D y=C x\) and the coprimality of \(C,D\) to enumerate all remaining possible words through the predicted minimum. This last enumeration has coefficient squared norm at most four and takes \(O(n^4)\) trials. Check every resulting word in the original physical congruence. Record total ties and how many have zero physical input modulo two.

All cases, degree and cap limits, seed, and assertions are fixed before running the program. The replay tests these finite deductions. The proof in the accompanying note supplies the unrestricted-size result and the exclusion of other lifts.
