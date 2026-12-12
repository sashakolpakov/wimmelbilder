# Independent finite replay receipt

Date: 2026-12-12. Reviewer: arithmetic_support_structure.

PASS for the finite-enumeration claims in `seeded-quadric-simulation-of-one-unlabelled-quadratic-bank.md`, 19,707 bytes, SHA-256 `1ce96da019811119f7bf85e121ab0a7014c21c621c6eb20cd77c0b1fce38ca59`.

I read both frozen protocols and both standard-library scripts before independently running `python3 -B check.py` and `python3 -B check_tags.py`. The new outputs, `independent-replay.json` and `independent-tag-replay.json`, are byte-identical to the respective supplied JSON files. Both executions returned successfully with every assertion enabled.

The first checker independently lists monic coefficient pairs by their three local signs, enumerates all relevant field directions for each of eight charts, and checks the pointwise direction count against the good-chart predicate. For every CRT root triple its sum of direction counts is the number of good charts times `(p-1)(q-1)`. This verifies the reciprocal-chart correction. Every admitted coefficient pair has exactly 64 unit-root preimages. The two orientations at 13 and 17 give 4,020 and 3,960 coefficient pairs, respectively, and 257,280 plus 253,440 = 510,720 CRT unit-root triples. All of these have at least three common good charts in these fixtures; the claimed general lower bound of two is not inferred from the enumeration. The first orientation's cell sizes range from 420 to 608, as stated.

The second checker covers every allowed V and every local sign triple at each of 13 and 17. It checks preservation of the binary norm by every admissible rational rotation and verifies monic interpolation for every resulting all-unit triple. Totals are 80 + 112 = 192 conics, 1,040 + 1,904 = 2,944 starting solutions, and 10,640 + 26,992 = 37,632 valid unit rotations. Each starting solution has a valid rotation, and at most six parameters are excluded. These are exactly the manuscript's reported totals.

Scope: this receipt verifies the frozen finite controls and their description. These controls use known small primes and correctly oriented local cells. They do not implement or benchmark the Adleman–Estes–McCurley algorithm, measure acquisition of unknown orientations, or validate asymptotic/adaptive complexity by experiment. No additional arithmetic targets were run and no manuscript or Git state was changed.

## Evidence pins

- `protocol.md`: 1,059 bytes; SHA-256 `706c43b30c9de3877578cb33823bf23d5b178eb54cce23d41e50de465cadec63`.
- `tag-protocol.md`: 897 bytes; SHA-256 `cf36b1ff0131e37c8e1a0ad1ec1695d29dbe064485c66d6885d09f67cd21fecb`.
- `check.py`: 3,239 bytes; SHA-256 `60efb8f36877a259a7e59b558ee8604cd1c8652d2fe021c55aa41dd9e1c8ce1e`.
- `check_tags.py`: 2,007 bytes; SHA-256 `308406f1b10cbd44dd8739f8be5aebd217793f22128320be57c19f1bad92deb0`.
- `results.json`: 751 bytes; SHA-256 `4886eab3666ba72e2e427a3f09a483141a123aeb621a09dc5b6f9fbba26cbce4`.
- `tag-results.json`: 296 bytes; SHA-256 `d2a76b4111e6759e526579474b4a4b476f9f8d10c5df37d0da06e51eb48d9c23`.
- `independent-replay.json`: 751 bytes; SHA-256 `4886eab3666ba72e2e427a3f09a483141a123aeb621a09dc5b6f9fbba26cbce4`.
- `independent-tag-replay.json`: 296 bytes; SHA-256 `d2a76b4111e6759e526579474b4a4b476f9f8d10c5df37d0da06e51eb48d9c23`.
