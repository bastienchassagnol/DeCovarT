# Deterministic cell counts of a bulk sample

Allocates \\n\\ cells to the cell types in proportion to \\\boldsymbol
p\\ by the largest-remainder rule: each type receives \\\lfloor
np_j\rfloor\\ cells, and the remaining cells go to the types with the
largest fractional parts. The counts sum to \\n\\ and equal
\\n\boldsymbol p\\ exactly when those products are integers. No
randomness is involved, so a simulation that uses these counts varies
the expression of the cells, not the composition.

## Usage

``` r
fixed_cell_counts(n, p)
```

## Arguments

- n:

  Number of cells, a positive integer.

- p:

  Composition of length \\J\\, nonnegative, summing to one.

## Value

Integer vector of length \\J\\, named as `p`.

## See also

[`simulate_bulk_from_cells()`](https://bastienchassagnol.github.io/DeCovarT/reference/simulate_bulk_from_cells.md)

## Examples

``` r
fixed_cell_counts(1000, c(0.85, 0.15))
#> [1] 850 150
fixed_cell_counts(10, c(1, 1, 1) / 3)
#> [1] 4 3 3
```
