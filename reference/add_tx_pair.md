# Add a transcript-pair column to splicelogic events

Labels each event with its unordered transcript pair, e.g.
`"tx_0-tx_5"`, so events reported from either transcript land in the
same group. Use it with `group_by(tx_pair)` to find complex events,
where one isoform switch combines several differences, e.g. a skipped
exon together with an alternative 3' splice site.

## Usage

``` r
add_tx_pair(events, sep = "-")
```

## Arguments

- events:

  A GRanges returned by
  [`find_all_events()`](https://thelovelab.github.io/splicelogic/reference/find_events.md)
  or any `find_*()` function.

- sep:

  Separator between the two transcript ids. Default `"-"`.

## Value

`events` with a new `tx_pair` metadata column, the two transcript ids
sorted and joined by `sep`. An existing `tx_pair` column is overwritten.

## See also

[`plot_transcripts_by_pair()`](https://thelovelab.github.io/splicelogic/reference/plot_transcripts_by_pair.md)
to plot each pair.

## Examples

``` r
exons <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
) |>
  preprocess(coef_col = "estimate") |>
  generate_se(n_events = 1) |>
  generate_a3ss(n_events = 1)

events <- find_all_events(exons, verbose = FALSE)

# number of events and event types per transcript pair
events |>
  add_tx_pair() |>
  dplyr::group_by(tx_pair) |>
  dplyr::summarise(
    n = plyranges::n(),
    types = paste(sort(unique(event_type)), collapse = "+")
  )
#> DataFrame with 3 rows and 3 columns
#>       tx_pair         n       types
#>   <character> <integer> <character>
#> 1         1-2         2     a3ss+se
#> 2         2-3         2     a3ss+se
#> 3         2-4         2     a3ss+se
```
