# References for the Section V methods

Numbers in brackets match the Midyear Report reference list.

## Regression
- [22] A. E. Hoerl and R. W. Kennard, "Ridge regression: Biased estimation for nonorthogonal problems," *Technometrics* 12(1), 55–67, 1970. https://doi.org/10.1080/00401706.1970.10488634
- [23] R. Tibshirani, "Regression shrinkage and selection via the lasso," *J. Royal Statistical Society B* 58(1), 267–288, 1996. https://doi.org/10.1111/j.2517-6161.1996.tb02080.x

## Gaussian-copula autoregressive (GCAR) model
- [24] M. C. Cario and B. L. Nelson, "Autoregressive to anything: Time-series input processes for simulation," *Operations Research Letters* 19(2), 51–58, 1996. https://doi.org/10.1016/0167-6377(96)00017-X
  - The core method. Transform each well's values to normal scores, model them with an AR process, transform back, and calibrate the AR correlation so the autocorrelation matches.
- [25] M. C. Cario and B. L. Nelson, "Numerical methods for fitting and simulating autoregressive-to-anything processes," *INFORMS J. Computing* 10(1), 72–81, 1998. https://doi.org/10.1287/ijoc.10.1.72
- [26] S. M. Papalexiou, "Unified theory for stochastic modelling of hydroclimatic processes: Preserving marginal distributions, correlation structures, and intermittency," *Advances in Water Resources* 115, 234–252, 2018. https://doi.org/10.1016/j.advwatres.2018.02.013
  - The autocorrelation-matching integral, and how near-zero CH₄ readings are handled.

## Other sources used in `src/gcar_prototype.py`
- A. Bárdossy and G. G. S. Pegram, "Copula based multisite model for daily precipitation simulation," *Hydrology and Earth System Sciences* 13, 2299–2314, 2009. https://doi.org/10.5194/hess-13-2299-2009 (zeros handled by censoring a Gaussian copula)
- X. Chen and Y. Fan, "Estimation of copula-based semiparametric time series models," *J. Econometrics* 130(2), 307–335, 2006. https://doi.org/10.1016/j.jeconom.2005.03.004 (dependence estimated from ranks)
- K. Rehfeld, N. Marwan, J. Heitzig and J. Kurths, "Comparison of correlation analysis techniques for irregularly sampled time series," *Nonlinear Processes in Geophysics* 18, 389–404, 2011. https://doi.org/10.5194/npg-18-389-2011 (autocorrelation computed without interpolating gaps)
- S. Ghosh and S. G. Henderson, "Behavior of the NORTA method for correlated random vector generation as the dimension increases," *ACM TOMACS* 13(3), 276–294, 2003. https://doi.org/10.1145/937332.937336 (why infeasible correlation targets are clipped)
- C. W. Richardson, "Stochastic simulation of daily precipitation, temperature, and solar radiation," *Water Resources Research* 17(1), 182–190, 1981. https://doi.org/10.1029/WR017i001p00182 (per-site fitting; weather-generator approach)
- R. Srikanthan and T. A. McMahon, "Stochastic generation of annual, monthly and daily climate data: a review," *HESS* 5, 653–670, 2001. https://doi.org/10.5194/hess-5-653-2001 (how generated series are validated)
