# chronodist: Real-Time Delay Estimation and Date Imputation from Error-Prone Line Lists

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. Builds on the model of 'chronofix' by
Knock and Nash (2026) <https://github.com/epic-ic/chronofix>, which
corrects line list dates by sampling the true dates, following the
latent variable approach of Ward et al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153) .
Here the true dates and error indicators are marginalised out, which is
faster than sampling them in most settings. The model has also been
implemented as a custom family for 'epidist', so it is fitted with
'brms' and every delay, the error probability and the missingness
probability can take a 'brms' formula. We also add a model for the date
of the first event in each row, with the default being a smooth latent
incidence curve rather than the flat prior of 'chronofix'. This reduces
bias in the imputed dates when incidence changes. We also account for
right censoring of events that have not happened yet and right
truncation of the line list on its entry event, so the approach can be
used in real-time outbreak settings. The censored delay distributions
come from 'primarycensored' (Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839) ,
building on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
.

## See also

Useful links:

- <https://chronodist.epinowcast.org/>

- <https://github.com/epinowcast/chronodist>

- Report bugs at <https://github.com/epinowcast/chronodist/issues>

## Author

**Maintainer**: Sam Abbott <contact@samabbott.co.uk>
([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]

Authors:

- Sam Abbott <contact@samabbott.co.uk>
  ([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]
