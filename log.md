# Work record for PC-91362

The proposal records extensive searches for dimension five and rules out transitive stabilizer action. Our starting point was that a common probability vector plus a finite choice of permutations fixes the density matrix. We indexed by the coordinate outcomes so that the five remaining permutations are unconstrained. This accounts for degeneracies of the common vector.

We tested all two-by-two minors as linear equations in quadratic monomials. A full-rank modular image rules out a state before any polynomial solving. Symmetries are used on assignments, independent of how the state transforms. A separate calculation over the fifth cyclotomic ring derived all 180 generator images directly from vectors and counted orbits without enumerating representatives.

For a second arithmetic check we changed the two constants in a temporary copy of verify.cpp to prime 11 and root 3. Again all 4147602 representatives gave rank 15. A separate implementation restricted the group to the 1000 maps fixing the computational basis. Its 24884148 representatives passed the rank test modulo 11 with the same total orbit weight. These are auxiliary checks. The proof uses the supplied verifier modulo 31.

The [selected tool excerpts](trace/steps.json) include the independent orbit count, file hashes, the modulus substitution and a clean run of both original programs. The group count and rank test do not rely on the proposal's numerical search or a proposed state's residual.
