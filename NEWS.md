# nbbp (development version)

- Fix numerical instabilities in extinction probabilities (#99).
- Fix `Sys.setenv()` typo in MLE error message (#88).
- Package requires `R >= 4.2` (#85).
- Updated/added examples (#79).
- Added this news file (#79).
- Updated Stan model array syntax (#73).
- Parameter $k$ is now called the concentration, not dispersion (#62).
- `dnbbp()`, `pnbbp()`, and `rnbbp()` are vectorized (#56).
- Bug fix in partial upper bound computation (#59).
- Maximum likelihood estimation is off by default (#52).
- Support for incompletely observed chains (#41).
- Fixed likelihood profiling bug (#43).
- Added utilities for matching sub- and supercritical $R$ and final size moments (#47).
- $R$ must now be positive (#37).
- Better initial point for extinction probability zero-finder (#32).
- Default prior on $R$ is now Gamma (#22).
- Default `adapt_delta` increased to 0.9 (#4).

# nbbp 1.0.0

- Port from internal repo.
