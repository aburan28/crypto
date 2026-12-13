# Compute a reduced S₄ Gröbner basis

Both Rust binaries accept `summation-gb`. Supply the prime modulus, fourth coordinate and a single domain for the other three coordinates.

```sh
cargo build --locked --no-default-features --bin crypto --bin ic
D=0,1,3,4,5,6,7,9,11,12,13,17,18,19
target/debug/crypto summation-gb --p 23 --target-x 0 --domain "$D"
target/debug/ic summation-gb --p 23 --target-x 0 --domain "$D" --json --out s4.json
```

The first command prints a summary. The second prints JSON and saves a copy to a **new** file. Use `--json` with either binary for the full basis. Only `ic` adds software provenance and supports `--out`.

For this example, expect 629 ordered solutions, 12 basis polynomials and 560 evaluations covering 2,744 grid cells. The [CLI tests](../tests/summation_gb_cli.rs) check both reports. [pcc:unverified]

## Inputs and limits

The curve is `Y² = X³ + aX + b` with defaults `--a 1 --b 1`. The ideal contains `S4(x,y,z,t)` with `t = --target-x` and one domain polynomial `∏(u − d)` for each of `u = x,y,z`, where `d` ranges over the supplied domain. The solver returns the reduced basis in lexicographic order `x > y > z`. It retains all polynomial zeros on the grid, including coordinates whose curve lifts require an extension field.

- Use a prime `3 < p < 2^32` and a nonsingular curve. Supply each coefficient and coordinate as a decimal integer from 0 through `p − 1`.
- Give 1 to 161 distinct elements. You can combine comma-separated values with repeated options, as in `--domain 0,1 --domain 3`.
- If more than 4,096 ordered solutions are found, the command exits unsuccessfully without returning a partial basis. Invalid parameters also produce a nonzero exit code.
- A grid with no solutions succeeds with the unit basis `{1}`.

## Reading the report

`points` is the number of ordered solutions. Each entry in `basis` is one polynomial with the leading term first. A term `[[i,j,k],c]` represents `c x^i y^j z^k` modulo `p`. For example, `[[[1,0,0],1],[[0,0,0],4]]` is `x − 1` over the field of five elements.

`grid_cells` is the domain width cubed. The scan exploits symmetry, evaluating one representative per unordered triple with repetition. `grid_evaluations` counts these representatives. The solver expands the distinct permutations of each zero before interpolation.

`field_operations.grid` covers construction of the quadratic coefficients and the resultant tests. `field_operations.interpolation` includes finding the standard monomials and constructing every basis polynomial. Each section counts field additions, subtractions, multiplications and inversions separately. Squaring counts as one multiplication. An inverse counts once. The counters exclude input checks, indexing, memory, output formatting and the integer work inside field operations.

## Reproduce the example sweep

```sh
SEMAEV_SPLIT_DOMAIN=fiber cargo run --locked --no-default-features --example ic_semaev_gb -- 6 8
```

This selects descending interpolation on the example’s generated domains. The previous default, `1` and `scaled` modes remain available. See the [derivation and scope](../research/summation_fiber_lex_20261212/README.md) and [Rust implementation](../src/cryptanalysis/f4_fp/split_domain_fiber/mod.rs). The CLI uses the schoolbook Newton and Horner routines.
