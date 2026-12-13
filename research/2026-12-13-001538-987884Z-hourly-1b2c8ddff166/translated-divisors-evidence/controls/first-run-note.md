# First-run implementation correction

The initial run stopped in the grader on the first arbitrary zero-total vector: the grader consumed a Python `zip` iterator while forming its reference vector, then passed the exhausted iterator to the public routine. The routine correctly saw an empty input, which disagreed with the already-created reference. The correction materializes the supplied entries once at the start of the grader. No mathematical assertion, input, seed, or public routine was changed. The deterministic replay starts from the original registered seed.
