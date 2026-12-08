# epidisttree: Real-Time Delay Estimation and Date Imputation from Error-Prone Line Lists

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. True event dates are linked by delays
on a tree, and each recorded date may be wrong or missing. It draws on
earlier work. 'chronofix' by Knock and Nash (2026)
<https://github.com/epic-ic/chronofix> models line list dates in this
way, building on the latent variable approach of Ward et al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153) .
'cfrnow' <https://github.com/epiforecasts/cfrnow> estimates a real-time
case fatality ratio and the onset to death delay as an 'epidist' model
type, and an analysis of the 2018 to 2019 Andes virus outbreak
<https://github.com/epiforecasts/andv-linelist-analysis> estimates
linked delays jointly from an interval censored line list.
'ComposedDistributions.jl'
<https://github.com/EpiAware/ComposedDistributions.jl> composes delay
distributions along chains and branches of events. The true dates and
error indicators are summed out rather than sampled. The model is an
'epidist' model type, so it is fitted with 'brms' and every delay, the
error probability and the missingness probability can take a 'brms'
formula. The date of the first event in each row has a smooth latent
incidence curve by default, which reduces bias in the imputed dates when
incidence changes. Right censoring of events that have not happened yet
and right truncation of the line list on its entry event are accounted
for, so it can be used in real-time outbreak settings. The censored
delay distributions come from 'primarycensored' (Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839) ,
building on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
.

## See also

Useful links:

- <https://epidisttree.epinowcast.org/>

- <https://github.com/epinowcast/epidisttree>

- Report bugs at <https://github.com/epinowcast/epidisttree/issues>

## Author

**Maintainer**: Sam Abbott <contact@samabbott.co.uk>
([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]

Authors:

- Sam Abbott <contact@samabbott.co.uk>
  ([ORCID](https://orcid.org/0000-0001-8057-8037)) \[copyright holder\]
