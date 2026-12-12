# Additional control for the endpoint-pair construction

Registered December 12, 2026 before implementation and execution. The endpoint-pair coupling was suggested after the first protocol. The first protocol and all its controls remain separate.

For K=1,2,3 and d=0,1,2,3,4, enumerate endpoint pairs and their fair coin outcomes using an exact dynamic program with state given by the current component partition and parity mask. At the first connected state, replace the remaining walk by the uniform final parity class. Compare every output mask to the original ordered-index walk. Use seed 577215 to run 32 samples each for K=2,3,7,16 and d=2^1024+1. Record total and maximum number of endpoint-pair steps. These finite draws exercise binary-degree termination without evaluating the native arithmetic sampler.
