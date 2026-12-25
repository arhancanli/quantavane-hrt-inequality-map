Programs for "Which static entropy inequalities fail for holographic entropies near a null plane?".
Python 3.9 or newer, numpy, scipy.  Run from this folder:  ./run_and_check.sh python3 PROGRAM [arguments]
The script shows the output and succeeds only if the last line is "RESULT ALL CHECKS PASSED".

five_parties_certificate.py        Theorem 3 and the appendix: expands certificates.json; standard library only; under 1 s
five_parties_lp.py                 Theorem 3 again by linear programming, both answers checked in exact arithmetic; some seconds
families_explicit.py               Theorem 4: explicit sums of conditional mutual informations against the definitions; standard library only; some seconds
families_lp.py                     Theorem 4 for small members by linear programming (uses the functions of five_parties_lp.py); some seconds
entropy_vector.py                  Theorem 5: strong subadditivity and monogamy of two vectors, the algebra of part (a), superbalance; standard library only
cyclic_larger_regions.py           Section 12: identities for the cyclic inequalities, two functions, nested surfaces, with controls; integers; standard library only; some seconds
equal_wedges.py [N]                Section 13: the Killing field of step 6 on random slices; extremal surfaces of equal wedges on two slices, Q against its bound, with controls;
                                   floating point; N = layers of the mesh, default 14; about half a minute;
                                   the reference values 0.33333 and 0.18437 in its output come from differences of areas in a second
                                   program with a cutoff of 0.05 at the corners; with cutoffs of 0.025 and less they are 0.33346 and 0.18445
balanced_nets.py                   Section 14: conditions (B1) and (B2) for the wedges and for vertices of three parties, with controls; integers; standard library only; under 1 s
six_parties_criterion.py LIST      Section 9: criterion of Theorem 2 in closed form, integers; below 1 GB of memory
six_parties_vectors.py LIST        Section 9: explicit violating vectors, the same rows; below 1 GB of memory, about ten seconds
analysis_checks.py                 Section 10: kernel, area density, constants, Fourier transform, interlaced position; floating point; some seconds
nonlinear_d5.py NS NT              Section 10: extremal surfaces in D = 5 without expansion; floating point; 144 40 takes some seconds

certificates.json    178 records: numbers 3 to 8 and projective-plane inequalities m = 3, 4, 5, all pairs of parties
                     bit k of a mask is the party k; "e" and "o" are the parties in the roles of E and O; "terms" is the inequality;
                     "cmi": [i, j, K, weight] means weight * I(i:j|K e);  "QE_ABCD": the parties in the roles of A, B, C, D of Q_E
output/              the lines that the programs printed on 24 December 2026
LIST = data/n=6/facets.json of https://github.com/SergioHC95/Holographic-Entropy-Cone, commit 695490ac7799b6e1affe47dc0d9da7b81e8890e8
       sha256 6a8b6f73930ad3791318da0a553f3765920842320f930e1c9bca5317acced9c6.  The list is not copied into this repository.
