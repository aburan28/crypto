# Connected-state follow-up · tests before implementation

Start at the [joint verifier](../joint/README.md). Test a reusable circuit with one group target supplied on input wires. The application can fix those wires to the desired target afterward. Also distinguish verifiers which consume a known target as a constant internally. The aim is to reduce the degree and the normalized contraction cost at once.

1. Check an exact rolling sum of mixed bit windows with a common target input. Test against the signed group equation, including repeated states and infinity. Vary window order, size, and shared-state codings. Compare exact wires and degree with the direct joint design.
2. Challenge the need for wide hidden state by eliminating all individual partial point interfaces in the argument. For a cut that separates address bits, prove or refute a lower bound from crossed assignments. Distinguish concentrated target, split target and fully target-specialized topologies. Optimize the layout after sampling the weights in the small checks.
3. Test the resulting information bound on all partitions in small examples and on larger independent panels. Stress it with zero weights, redundant states, and an instance with the target fixed before compiling. Reserve the public p=3329 example for independent checks.
4. Price the strongest surviving design against the current theorem. Explicitly state which graph classes are excluded and which remain open.
