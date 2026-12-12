# Implementation correction before the successful run

The first checker invocation stopped in the small-gap control on a trivial pair (1,n) whose discriminant is a square. The manuscript requires testing proper divisibility before accepting. The checker had asserted properness for every square discriminant instead of rejecting the trivial one. It was corrected to reject and count those pairs explicitly. No protocol fixture or mathematical acceptance rule changed. The first failed invocation produced no JSON result. The subsequent result is the frozen successful output.
