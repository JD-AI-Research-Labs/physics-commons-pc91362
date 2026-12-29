# No MUB-balanced pure state in dimension five

**Partial result for [PC-91362](https://github.com/OpenRSI-Foundation/physics-commons/issues/13227).** For the computational basis and all five quadratic Fourier bases specified in the problem, no pure state has the same probability list up to permutation in all six measurements. This includes repeated probabilities, zero probabilities and states with trivial stabilizer.

The question asks for existence at *some* prime congruent to 1 modulo 4. We decide the first such prime. The question for 13 and larger such primes remains open here.

## Proof and reproduction

The [proof](proof.md) reconstructs the density matrix from the common probability list and the permutations in each basis. Rank one would force a system of linear equations in the 15 quadratic monomials of the five probabilities. For each of 4147602 symmetry classes the coefficient matrix already has full column rank modulo 31.

Run the following from the repository root with a C++17 compiler and Python 3.11. Only the standard libraries are needed. Keep assertions enabled.

    c++ -std=c++17 -O3 verify.cpp -o verify
    ./verify
    python3.11 -IB symmetry.py

The [C++ verifier](verify.cpp) checks the rank and sums the orbit sizes. The [Python cross-check](symmetry.py) independently determines the images of the 30 rays and counts orbits by Burnside's lemma. The expected output is

    first 0 representatives 3103444
    first 1 representatives 1044158
    group 6000 representatives 4147602 weight 24883200000
    mod 31 root 2 checked 4147602 all rank 15
    exact ray actions 180 group 6000
    fixed-point sum 24885612000 orbits 4147602

No candidate state is asserted. The proposal's candidate checker is designed for positive witnesses. This exclusion proof requires expert review.

## Background and attribution

[Amburg, Sharma, Sussman and Wootters](https://arxiv.org/abs/1407.4074) and [Appleby, Bengtsson and Dang](https://arxiv.org/abs/1409.7987) discuss the outstanding case of dimensions congruent to 1 modulo 4. [Andersson and coauthors](https://arxiv.org/abs/1412.8181) discuss the expected absence in dimension five. [Huai-Ming Yu's proposal](https://github.com/hmyuuu/OP/blob/5d09a597781f6c2cd5b56cc4eca130f7ce3b07c8/proposals/op-0079-quantum-state-look-same-every/proposal.md) gives numerical evidence and a symmetry obstruction. We do not assume that obstruction or require any symmetry of a putative state.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex and collaborating AI agents selected the problem, derived the arguments, implemented the enumeration and performed the checks. No independent human mathematical verification is claimed. See the [work record](log.md), [technical excerpts](trace/steps.json) and [licenses](LICENSE.md).
