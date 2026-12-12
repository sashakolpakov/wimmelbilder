# Final-parameter supplement

Declared before this supplemental execution. The first frozen suite used S equal to the least odd integer at least ceil(log_3(2n))+2, as originally requested. The final 8440-byte paper, SHA-256 6571032a5a949d10e2e2eae4e6c1549a62b52847aca413ba741a9d9186413258, uses +1. Preserve that first suite and its results unchanged.

Make a separate copy `check_final_s.py` of the first checker, changing only `S=z+2` to `S=z+1` and restricting the constructive coverage scan from odd s in [-S,S] to odd s in [1,S]. R1<R2 in the checker names corresponds to the paper's R2<R1; its smaller random prime is attached to the operand p, exactly as in the paper. All other finite fixtures, pad parameters, comparisons, artificial exceptions, and perturbed energy readings remain unchanged. Save and independently replay `final-s-results.json`.

These are still finite small-pad structural controls. The base B=9 and the auxiliary interval [128,256] deliberately do not implement the asymptotic setup or Y=n^a. They verify the exact structural identities after all needed coprimalities and ranked-pad inequalities have been checked.
