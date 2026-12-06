# Changelog

## chronodist 0.1.0

This is the first version of `chronodist`. It estimates the delays
between events in an outbreak line list while allowing for dates that
are wrong, missing or not yet recorded.

`chronodist` follows the model of
[`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash,
and keeps its model of true dates, errors and missing dates. Compared
with `chronofix` it:

- sums out the true dates rather than sampling them, so fits are much
  faster and the gap grows with the size of the line list;
- is an [`epidist`](https://epidist.epinowcast.org/) model type fitted
  with `brms`, so every delay, the error probability and the missingness
  probability take a formula;
- corrects for events that have not happened yet when `obs_time` is
  given, so it can be used during an outbreak;
- supports any delay family that `epidist` and
  [`primarycensored`](https://primarycensored.epinowcast.org/) support;
- returns draws and plots in the style of `epidist` and `tidybayes`,
  including posterior predictive draws of the recorded dates.

See the [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html) for
how the two compare, including the limitations of both.
