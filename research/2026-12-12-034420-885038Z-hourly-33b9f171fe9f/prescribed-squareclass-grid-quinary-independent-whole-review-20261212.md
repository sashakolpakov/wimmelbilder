# Independent whole-file review of the prescribed local grid

The complete 6,230-byte, 41-line prescribing-local-squareclasses-for-a-two-row-grid.md source, SHA-256 431ce950a536a7b7400134bc6494e5ac9ef794d7d3548408eb65683e7663537d, passes the review.

The directed symbol table has precisely the two-atoms-per-old-group compatibility needed by the cited prime-pair construction. The candidate first atom remains free at each additional fixed small prime; the whole product is set equal to one there. Thus a quadratic exception involving a small-prime component remains nonconstant on the eligible coset, and private old supports spoil at most one list. The repeated native target is a square unit. The sign choice for nonsquare native N and the single positive tag at square N follow from the companion. The fixed 32,768 cutoff and six stages preserve polynomial bit cost.

At a coefficient prime, direct substitution fixes its exceptional coordinate to one integrally. The two quadratic polynomials for the opposite-row, off-column entries are squarefree with disjoint root sets in odd characteristic at all public helper primes. The expansion and exclusion leave the stated positive count. The other three cells receive the prescribed local signs, including the nonsquare 2 at primes equal to three modulo eight. The small, native, dyadic and real choices permit nonzero values for every parameter. At a larger good prime six distinct shifts are attainable and subset expansion gives 129 times sqrt(p) as stated. All unit square roots lift. Row conics inherit local points, and the vertical and crossed sign computations and known factorization provide the ordinary conic solvers. The identical vertical argument works in the middle column as well. The full rational five-equation intersection was not inferred from these local conclusions.

Separate deterministic N=77 fixtures, one for each sign, check all directed symbols, verify six equations modulo each of 3,511 small odd prime squares and each of twelve helper prime squares, and check the dyadic criterion. The test uses direct enumeration at small good primes above 47 instead of the full constant congruence condition from the construction theorem. The original program solves the outside vertical and crossed conics; a separate check solves both row conics and the middle vertical conic in both fixtures.

Portable replay (requires Python 3, SymPy and GP):

    python3 verify_six_signed_square_grid_bank.py > verify_six_signed_square_grid_bank.json
    python3 verify_six_signed_square_grid_bank.py 1 > verify_six_signed_square_grid_bank_positive.json
    python3 check_remaining_local_grid_conics.py verify_six_signed_square_grid_bank.json verify_six_signed_square_grid_bank_positive.json > check_remaining_local_grid_conics.json

The two main fixture outputs are 841a16fbd2639dd023d55b65caef7971accf9f96fb58c89a2c587219c2b4c908 and 0e941feafa2c3d48db2a6266c86ce240ac49c6c5f79a39b7283ab1515725872a. Main script d57b366e46d1bded426db9e7703083d723331ce71fd5db5f178f6afb009d1e11. Additional conic script 29ca4386f00764c0473f2297bff37a59cdd6bdd3808ba25072f18b5a66fc2ebb. Additional 2,070-byte conic receipt a853b94f354d7d6193f711d0328cd97718f679f0ddd4bdcbd42c8541f25abf67.
