# chronodist: Line List Date Correction and Delay Estimation with 'epidist'

Estimates delay distributions between several events in an
epidemiological line list while allowing for recorded dates that are
wrong and dates that are missing. It follows the model of 'chronofix'
(Knock and Nash) <https://github.com/epic-ic/chronofix>, which extends
the latent variable approach of Ward et al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153) .
It marginalises the latent true dates and error indicators so the model
is fitted through 'epidist' and 'brms', giving every delay, the error
probability and the missingness probability a 'brms' formula. Unlike
'chronofix' it accounts for real-time right truncation across every
delay, separating events that are missing from events that have not
happened yet, and uses the censored delay distributions of
'primarycensored', following Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
.

## See also

Useful links:

- <https://samabbott.co.uk/chronodist/>

- <https://github.com/seabbs/chronodist>

- Report bugs at <https://github.com/seabbs/chronodist/issues>

## Author

**Maintainer**: Sam Abbott <contact@samabbott.co.uk>
([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]

Authors:

- Sam Abbott <contact@samabbott.co.uk>
  ([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]
