# chronodist Stan functions

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

`chronodist` fits line lists with several event dates per individual, allowing for wrong, missing and not yet happened dates, as an `epidist` model fitted with `brms`.
This documentation covers its Stan functions.
They compute one individual's log-likelihood by summing out the true event dates on a daily grid.
The R package generates the vectorised lpmf that calls them, after building each delay's daily pmf with the [primarycensored](https://primarycensored.epinowcast.org/stan/) Stan functions.

Each function page gives its purpose, parameters, return value and call graph.
The sources the functions draw on are listed on the group page.

Click [here](https://seabbs.github.io/chronodist/) to return to the main website.
