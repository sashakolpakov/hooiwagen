Exact first shells of two subideals of the Darmstadt 256/512/0 challenge.
Setup: Python 3 with numpy and python-flint. A C++17 compiler is required.
Build and replay from this folder:
 c++ -std=c++17 -O3 replay.cpp -o replay
 c++ -std=c++17 -O3 dyadic/affine.cpp -o dyadic/affine
 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 verify.py
 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 dyadic/verify_mixed.py
The first verifier recreates all official HNF bytes from P, root and footer.
It certifies the generator x and y; all spectral and integral bounds; the
complete enumeration of a 48-dimensional projected numerator lattice; a
nonprincipal positive control; and the exact 512 signed principal words.
The second verifier shares that first checked form but checks the larger
8p numerator lattice, full joint label coverage/dyadic subgroup and actual
256-coordinate affine misses. Output receipts: verified.json and dyadic/verified.json.
All grades are squared Euclidean coefficient lengths.
