# nbbp 1.1.0

## Compatibility

## Added

- Added runnable examples for the distribution functions and likelihood-surface calculation, and corrected examples for bundled datasets ([#79](https://github.com/CDCgov/nbbp/pull/79)).

## Changed

- Requires R 4.2 or later, up from R 4.1 ([#85](https://github.com/CDCgov/nbbp/pull/85)).
- The bundled model now uses modern Stan array syntax ([#73](https://github.com/CDCgov/nbbp/pull/73)).

## Fixed

- `dnbbp(..., log = TRUE)` returns log probabilities directly, avoiding underflow.
  The default still returns probabilities ([#90](https://github.com/CDCgov/nbbp/pull/90)).

# nbbp 1.0.0

First tagged release of the package ported from an internal repository.
The highlights below describe what was already available at that tag.

## Changes to defaults and terminology

## Added

- `dnbbp()`, `pnbbp()`, and `rnbbp()` support vectorized inputs ([#56](https://github.com/CDCgov/nbbp/pull/56)).
- Inference supports incompletely observed chains (distinct from chains with right-censored sizes) ([#41](https://github.com/CDCgov/nbbp/pull/41)).
- Utilities to match supercritical and subcritical reproduction numbers conditional on extinction, and to compute the mean and variance of finite chain sizes ([#47](https://github.com/CDCgov/nbbp/pull/47)).

## Changed

- The negative binomial parameter $k$ is called the concentration, not the dispersion ([#62](https://github.com/CDCgov/nbbp/pull/62)).
- Maximum likelihood estimation is off by default ([#52](https://github.com/CDCgov/nbbp/pull/52)).
- The reproduction number $R$ must be strictly positive ([#37](https://github.com/CDCgov/nbbp/pull/37)).
- The default prior on $R$ is Gamma, and the default Stan `adapt_delta` is 0.9 ([#22](https://github.com/CDCgov/nbbp/pull/22), [#4](https://github.com/CDCgov/nbbp/pull/4)).

## Fixes

- Fixed the upper-bound calculation for partially observed chains and a likelihood profiling bug ([#59](https://github.com/CDCgov/nbbp/pull/59), [#43](https://github.com/CDCgov/nbbp/pull/43)).
- Improved the initial point for the extinction-probability root finder ([#32](https://github.com/CDCgov/nbbp/pull/32)).
