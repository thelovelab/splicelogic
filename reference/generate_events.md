# Generate mock splice events in a GRanges object

Functions to introduce specific types of alternative splicing events
into mock GRanges data for testing purposes.

Each generator edits the transcripts on one side and marks, in a logical
`sim_event` column, the exons the matching finder should report.
`generate_se()`, `generate_cse()`, `generate_ri()`, `generate_a5ss()`,
`generate_a3ss()`, `generate_atss()` and `generate_ates()` edit up
(positive `estimate`) transcripts. `generate_ie()`, `generate_cie()` and
`generate_si()` are their mirrors: the same edit made to a down
(negative `estimate`) transcript. `generate_mxe()` edits one transcript
on each side.

## Usage

``` r
generate_se(gr, n_events = 1)

generate_ie(gr, n_events = 1)

generate_cse(gr, n_events = 1, n_skip = 2)

generate_cie(gr, n_events = 1, n_skip = 2)

generate_mxe(gr, n_events = 1)

generate_ri(gr, n_events = 1)

generate_si(gr, n_events = 1)

generate_a5ss(gr, n_events = 1)

generate_a3ss(gr, n_events = 1)

generate_atss(gr, n_events = 1, mode = c("shift", "drop"))

generate_ates(gr, n_events = 1, mode = c("shift", "drop"))
```

## Arguments

- gr:

  A GRanges object with metadata columns: 'exon_rank', 'gene_id',
  'tx_id', and 'estimate'.

- n_events:

  Number of events to generate, i.e. the number of genes that get one.
  Every generator puts at most one event in a gene, so two events never
  edit the same transcripts. When fewer genes than `n_events` have a
  candidate, it warns and makes one in each of those.

- n_skip:

  Number of consecutive exons skipped (or included) together, at
  least 2. Every exon of the run is internal, so a transcript needs at
  least `n_skip + 2` exons to host one.

- mode:

  How to move the site: `"shift"` moves the terminal exon's outer
  boundary (so it still overlaps its partner), `"drop"` removes the
  terminal exon and re-ranks (so the new terminal exon does not overlap
  its partner at all).

## Value

`generate_se()`: A GRanges object with skipped exon events introduced:
an internal exon is removed from one up transcript per gene

`generate_ie()`: A GRanges object with included exon events introduced:
an internal exon is removed from one down transcript per gene, so the up
transcripts include it

`generate_cse()`: A GRanges object with consecutive skipped exon events
introduced: a run of `n_skip` internal exons is removed from one up
transcript per gene

`generate_cie()`: A GRanges object with consecutive included exon events
introduced: a run of `n_skip` internal exons is removed from one down
transcript per gene, so the up transcripts include it

`generate_mxe()`: A GRanges object with mutually exclusive exon events
introduced: a down transcript loses internal exon k + 1 and an up
transcript of the same gene loses exon k, so each keeps the exon the
other lacks. One pair per gene.

`generate_ri()`: A GRanges object with retained intron events
introduced: exons 2 and 3 of one up transcript per gene are fused

`generate_si()`: A GRanges object with spliced intron events introduced:
exons 2 and 3 of one down transcript per gene are fused, so the up
transcripts splice out the intron it retains

`generate_a5ss()`: A GRanges object with alternative 5' splice site
events introduced: the donor of an internal exon is moved by 2 bp in one
up transcript per gene

`generate_a3ss()`: A GRanges object with alternative 3' splice site
events introduced: the acceptor of an internal exon is moved by 2 bp in
one up transcript per gene

`generate_atss()`: A GRanges object with alternative transcription start
site events introduced: the first exon of one up transcript per gene is
shortened at its outer end (`"shift"`) or removed (`"drop"`)

`generate_ates()`: A GRanges object with alternative transcription end
site events introduced: the last exon of one up transcript per gene is
shortened at its outer end (`"shift"`) or removed (`"drop"`)

## Examples

``` r

gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_se(gr, n_events = 1)
#> GRanges object with 31 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]    chr11       1-5      + |         1         1         1 -0.345533
#>    [2]    chr11     11-15      + |         1         1         2 -0.345533
#>    [3]    chr11     21-25      + |         1         1         3 -0.345533
#>    [4]    chr11     31-35      + |         1         1         4 -0.345533
#>    [5]    chr11       1-5      + |         1         2         1  0.107581
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [27]    chr11   111-115      + |         2         7         3  0.423507
#>   [28]    chr11   121-125      + |         2         7         4  0.423507
#>   [29]    chr11     91-95      + |         2         8         1  0.936925
#>   [30]    chr11   111-115      + |         2         8         2  0.936925
#>   [31]    chr11   121-125      + |         2         8         3  0.936925
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [27]         7-3         4      TRUE     FALSE
#>   [28]         7-4         4     FALSE     FALSE
#>   [29]         8-1         3     FALSE     FALSE
#>   [30]         8-2         3      TRUE     FALSE
#>   [31]         8-3         3     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_ie(gr, n_events = 1)
#> GRanges object with 31 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]    chr16       1-5      + |         1         1         1 -0.906323
#>    [2]    chr16     11-15      + |         1         1         2 -0.906323
#>    [3]    chr16     21-25      + |         1         1         3 -0.906323
#>    [4]    chr16     31-35      + |         1         1         4 -0.906323
#>    [5]    chr16       1-5      + |         1         2         1  0.548393
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [27]    chr16   121-125      + |         2         7         4  0.187673
#>   [28]    chr16     91-95      + |         2         8         1 -0.404880
#>   [29]    chr16   101-105      + |         2         8         2 -0.404880
#>   [30]    chr16   111-115      + |         2         8         3 -0.404880
#>   [31]    chr16   121-125      + |         2         8         4 -0.404880
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [27]         7-4         4     FALSE     FALSE
#>   [28]         8-1         4     FALSE     FALSE
#>   [29]         8-2         4      TRUE     FALSE
#>   [30]         8-3         4      TRUE     FALSE
#>   [31]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 5
)
generate_cse(gr, n_events = 1)
#> GRanges object with 38 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]     chr5       1-5      + |         1         1         1 -0.503765
#>    [2]     chr5     11-15      + |         1         1         2 -0.503765
#>    [3]     chr5     21-25      + |         1         1         3 -0.503765
#>    [4]     chr5     31-35      + |         1         1         4 -0.503765
#>    [5]     chr5     41-45      + |         1         1         5 -0.503765
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [34]     chr5   131-135      + |         2         7         4  0.833308
#>   [35]     chr5   141-145      + |         2         7         5  0.833308
#>   [36]     chr5   101-105      + |         2         8         1  0.669017
#>   [37]     chr5   111-115      + |         2         8         2  0.669017
#>   [38]     chr5   141-145      + |         2         8         3  0.669017
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         5     FALSE     FALSE
#>    [2]         1-2         5      TRUE     FALSE
#>    [3]         1-3         5      TRUE     FALSE
#>    [4]         1-4         5      TRUE     FALSE
#>    [5]         1-5         5     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [34]         7-4         5      TRUE     FALSE
#>   [35]         7-5         5     FALSE     FALSE
#>   [36]         8-1         3     FALSE     FALSE
#>   [37]         8-2         3      TRUE     FALSE
#>   [38]         8-3         3     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths

# a run of three needs at least five exons
generate_cse(gr, n_events = 1, n_skip = 3)
#> GRanges object with 37 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]     chr5       1-5      + |         1         1         1 -0.503765
#>    [2]     chr5     11-15      + |         1         1         2 -0.503765
#>    [3]     chr5     21-25      + |         1         1         3 -0.503765
#>    [4]     chr5     31-35      + |         1         1         4 -0.503765
#>    [5]     chr5     41-45      + |         1         1         5 -0.503765
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [33]     chr5   101-105      + |         2         8         1  0.669017
#>   [34]     chr5   111-115      + |         2         8         2  0.669017
#>   [35]     chr5   121-125      + |         2         8         3  0.669017
#>   [36]     chr5   131-135      + |         2         8         4  0.669017
#>   [37]     chr5   141-145      + |         2         8         5  0.669017
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         5     FALSE     FALSE
#>    [2]         1-2         5      TRUE      TRUE
#>    [3]         1-3         5      TRUE      TRUE
#>    [4]         1-4         5      TRUE      TRUE
#>    [5]         1-5         5     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [33]         8-1         5     FALSE     FALSE
#>   [34]         8-2         5      TRUE     FALSE
#>   [35]         8-3         5      TRUE     FALSE
#>   [36]         8-4         5      TRUE     FALSE
#>   [37]         8-5         5     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 5
)
generate_cie(gr, n_events = 1)
#> GRanges object with 38 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]    chr16       1-5      + |         1         1         1 -0.509069
#>    [2]    chr16     11-15      + |         1         1         2 -0.509069
#>    [3]    chr16     21-25      + |         1         1         3 -0.509069
#>    [4]    chr16     31-35      + |         1         1         4 -0.509069
#>    [5]    chr16     41-45      + |         1         1         5 -0.509069
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [34]    chr16   101-105      + |         2         8         1 -0.588342
#>   [35]    chr16   111-115      + |         2         8         2 -0.588342
#>   [36]    chr16   121-125      + |         2         8         3 -0.588342
#>   [37]    chr16   131-135      + |         2         8         4 -0.588342
#>   [38]    chr16   141-145      + |         2         8         5 -0.588342
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         5     FALSE     FALSE
#>    [2]         1-2         5      TRUE     FALSE
#>    [3]         1-3         5      TRUE     FALSE
#>    [4]         1-4         5      TRUE     FALSE
#>    [5]         1-5         5     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [34]         8-1         5     FALSE     FALSE
#>   [35]         8-2         5      TRUE     FALSE
#>   [36]         8-3         5      TRUE     FALSE
#>   [37]         8-4         5      TRUE     FALSE
#>   [38]         8-5         5     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_mxe(gr, n_events = 1)
#> GRanges object with 30 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]     chr6       1-5      + |         1         1         1 -0.246551
#>    [2]     chr6     11-15      + |         1         1         2 -0.246551
#>    [3]     chr6     21-25      + |         1         1         3 -0.246551
#>    [4]     chr6     31-35      + |         1         1         4 -0.246551
#>    [5]     chr6       1-5      + |         1         2         1  0.966547
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [26]     chr6   121-125      + |         2         7         4 0.9691309
#>   [27]     chr6     91-95      + |         2         8         1 0.0722665
#>   [28]     chr6   101-105      + |         2         8         2 0.0722665
#>   [29]     chr6   111-115      + |         2         8         3 0.0722665
#>   [30]     chr6   121-125      + |         2         8         4 0.0722665
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [26]         7-4         4     FALSE     FALSE
#>   [27]         8-1         4     FALSE     FALSE
#>   [28]         8-2         4      TRUE     FALSE
#>   [29]         8-3         4      TRUE     FALSE
#>   [30]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_ri(gr, n_events = 1)
#> GRanges object with 31 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank   estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer>  <numeric>
#>    [1]    chr19       1-5      + |         1         1         1  -0.454646
#>    [2]    chr19     11-15      + |         1         1         2  -0.454646
#>    [3]    chr19     21-25      + |         1         1         3  -0.454646
#>    [4]    chr19     31-35      + |         1         1         4  -0.454646
#>    [5]    chr19       1-5      + |         1         3         1   0.351324
#>    ...      ...       ...    ... .       ...       ...       ...        ...
#>   [27]    chr19   111-115      + |         2         8         3 -0.1754872
#>   [28]    chr19   121-125      + |         2         8         4 -0.1754872
#>   [29]    chr19       1-5      + |         1         2         1  0.0876004
#>   [30]    chr19     11-25      + |         1         2         2  0.0876004
#>   [31]    chr19     31-35      + |         1         2         3  0.0876004
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         3-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [27]         8-3         4      TRUE     FALSE
#>   [28]         8-4         4     FALSE     FALSE
#>   [29]         2-1         3     FALSE     FALSE
#>   [30]         2-2         3      TRUE      TRUE
#>   [31]         2-3         3     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_si(gr, n_events = 1)
#> GRanges object with 31 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]     chr1       1-5      + |         1         2         1  0.301679
#>    [2]     chr1     11-15      + |         1         2         2  0.301679
#>    [3]     chr1     21-25      + |         1         2         3  0.301679
#>    [4]     chr1     31-35      + |         1         2         4  0.301679
#>    [5]     chr1       1-5      + |         1         3         1  0.677260
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [27]     chr1   111-115      + |         2         8         3 -0.311142
#>   [28]     chr1   121-125      + |         2         8         4 -0.311142
#>   [29]     chr1       1-5      + |         1         1         1 -0.246750
#>   [30]     chr1     11-25      + |         1         1         2 -0.246750
#>   [31]     chr1     31-35      + |         1         1         3 -0.246750
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         2-1         4     FALSE     FALSE
#>    [2]         2-2         4      TRUE     FALSE
#>    [3]         2-3         4      TRUE     FALSE
#>    [4]         2-4         4     FALSE     FALSE
#>    [5]         3-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [27]         8-3         4      TRUE     FALSE
#>   [28]         8-4         4     FALSE     FALSE
#>   [29]         1-1         3     FALSE     FALSE
#>   [30]         1-2         3      TRUE      TRUE
#>   [31]         1-3         3     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_a5ss(gr, n_events = 1)
#> GRanges object with 32 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank   estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer>  <numeric>
#>    [1]    chr14       1-5      + |         1         1         1  -0.930287
#>    [2]    chr14     11-15      + |         1         1         2  -0.930287
#>    [3]    chr14     21-25      + |         1         1         3  -0.930287
#>    [4]    chr14     31-35      + |         1         1         4  -0.930287
#>    [5]    chr14       1-5      + |         1         2         1   0.983434
#>    ...      ...       ...    ... .       ...       ...       ...        ...
#>   [28]    chr14   121-125      + |         2         7         4 -0.0977593
#>   [29]    chr14     91-95      + |         2         8         1  0.1575630
#>   [30]    chr14   101-105      + |         2         8         2  0.1575630
#>   [31]    chr14   111-115      + |         2         8         3  0.1575630
#>   [32]    chr14   121-125      + |         2         8         4  0.1575630
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [28]         7-4         4     FALSE     FALSE
#>   [29]         8-1         4     FALSE     FALSE
#>   [30]         8-2         4      TRUE     FALSE
#>   [31]         8-3         4      TRUE     FALSE
#>   [32]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_a3ss(gr, n_events = 1)
#> GRanges object with 32 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank  estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer> <numeric>
#>    [1]     chr8       1-5      + |         1         1         1 -0.568639
#>    [2]     chr8     11-15      + |         1         1         2 -0.568639
#>    [3]     chr8     21-25      + |         1         1         3 -0.568639
#>    [4]     chr8     31-35      + |         1         1         4 -0.568639
#>    [5]     chr8       1-5      + |         1         2         1  0.805113
#>    ...      ...       ...    ... .       ...       ...       ...       ...
#>   [28]     chr8   121-125      + |         2         7         4  0.840552
#>   [29]     chr8     91-95      + |         2         8         1  0.232029
#>   [30]     chr8   101-105      + |         2         8         2  0.232029
#>   [31]     chr8   111-115      + |         2         8         3  0.232029
#>   [32]     chr8   121-125      + |         2         8         4  0.232029
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [28]         7-4         4     FALSE     FALSE
#>   [29]         8-1         4     FALSE     FALSE
#>   [30]         8-2         4      TRUE     FALSE
#>   [31]         8-3         4      TRUE     FALSE
#>   [32]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_atss(gr, n_events = 1)
#> GRanges object with 32 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank   estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer>  <numeric>
#>    [1]     chr9       1-5      + |         1         1         1  -0.223640
#>    [2]     chr9     11-15      + |         1         1         2  -0.223640
#>    [3]     chr9     21-25      + |         1         1         3  -0.223640
#>    [4]     chr9     31-35      + |         1         1         4  -0.223640
#>    [5]     chr9       1-5      + |         1         2         1   0.252039
#>    ...      ...       ...    ... .       ...       ...       ...        ...
#>   [28]     chr9   121-125      + |         2         7         4 -0.0948951
#>   [29]     chr9     91-95      + |         2         8         1  0.7760304
#>   [30]     chr9   101-105      + |         2         8         2  0.7760304
#>   [31]     chr9   111-115      + |         2         8         3  0.7760304
#>   [32]     chr9   121-125      + |         2         8         4  0.7760304
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [28]         7-4         4     FALSE     FALSE
#>   [29]         8-1         4     FALSE     FALSE
#>   [30]         8-2         4      TRUE     FALSE
#>   [31]         8-3         4      TRUE     FALSE
#>   [32]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths

# the non-overlapping variant: drop the first exon altogether
generate_atss(gr, n_events = 1, mode = "drop")
#> GRanges object with 31 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank   estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer>  <numeric>
#>    [1]     chr9       1-5      + |         1         1         1  -0.223640
#>    [2]     chr9     11-15      + |         1         1         2  -0.223640
#>    [3]     chr9     21-25      + |         1         1         3  -0.223640
#>    [4]     chr9     31-35      + |         1         1         4  -0.223640
#>    [5]     chr9       1-5      + |         1         2         1   0.252039
#>    ...      ...       ...    ... .       ...       ...       ...        ...
#>   [27]     chr9   121-125      + |         2         7         4 -0.0948951
#>   [28]     chr9     91-95      + |         2         8         1  0.7760304
#>   [29]     chr9   101-105      + |         2         8         2  0.7760304
#>   [30]     chr9   111-115      + |         2         8         3  0.7760304
#>   [31]     chr9   121-125      + |         2         8         4  0.7760304
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [27]         7-4         4     FALSE     FALSE
#>   [28]         8-1         4     FALSE     FALSE
#>   [29]         8-2         4      TRUE     FALSE
#>   [30]         8-3         4      TRUE     FALSE
#>   [31]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths


gr <- create_mock_data(
  n_genes = 2, n_tx_per_gene = 4, n_exons_per_tx = 4
)
generate_ates(gr, n_events = 1)
#> GRanges object with 32 ranges and 8 metadata columns:
#>        seqnames    ranges strand |   gene_id     tx_id exon_rank   estimate
#>           <Rle> <IRanges>  <Rle> | <integer> <numeric> <integer>  <numeric>
#>    [1]    chr17       1-5      + |         1         1         1  -0.481586
#>    [2]    chr17     11-15      + |         1         1         2  -0.481586
#>    [3]    chr17     21-25      + |         1         1         3  -0.481586
#>    [4]    chr17     31-35      + |         1         1         4  -0.481586
#>    [5]    chr17       1-5      + |         1         2         1   0.436693
#>    ...      ...       ...    ... .       ...       ...       ...        ...
#>   [28]    chr17   121-125      + |         2         7         4 -0.7626336
#>   [29]    chr17     91-95      + |         2         8         1 -0.0836787
#>   [30]    chr17   101-105      + |         2         8         2 -0.0836787
#>   [31]    chr17   111-115      + |         2         8         3 -0.0836787
#>   [32]    chr17   121-125      + |         2         8         4 -0.0836787
#>                key    nexons  internal sim_event
#>        <character> <integer> <logical> <logical>
#>    [1]         1-1         4     FALSE     FALSE
#>    [2]         1-2         4      TRUE     FALSE
#>    [3]         1-3         4      TRUE     FALSE
#>    [4]         1-4         4     FALSE     FALSE
#>    [5]         2-1         4     FALSE     FALSE
#>    ...         ...       ...       ...       ...
#>   [28]         7-4         4     FALSE     FALSE
#>   [29]         8-1         4     FALSE     FALSE
#>   [30]         8-2         4      TRUE     FALSE
#>   [31]         8-3         4      TRUE     FALSE
#>   [32]         8-4         4     FALSE     FALSE
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
