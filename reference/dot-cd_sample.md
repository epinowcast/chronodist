# Sample true dates and error indicators for one individual

Forward filtering, backward sampling from the beliefs of
[`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md).

## Usage

``` r
.cd_sample(dates, g, pars, st, D, win, up)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay. Each pmf in
  `pars` covers the largest.

- win:

  Number of days a wrong date can fall on, the `ewin` of
  [`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md).

- up:

  Output of
  [`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md).

## Value

A list of draw by event matrices: `true` (relative true dates, `NA` for
events outside the group) and `error` (logical, `NA` where no date was
recorded).
