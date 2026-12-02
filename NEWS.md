# revtriage 0.2.0

* `p_status_change()` gains the arguments `estimator` and `interval`. With
  `estimator = "REML"` and `interval = "cochrane"` it follows the analysis
  that Cochrane recommends: the between-study variance is estimated by
  restricted maximum likelihood, and the Hartung-Knapp-Sidik-Jonkman interval
  is used when that estimate is above zero and there are more than two
  studies. `interval = "hksj"` uses that interval in every analysis. The
  defaults, DerSimonian-Laird with a Wald-type interval, are unchanged.

# revtriage 0.1.0

* First release.
