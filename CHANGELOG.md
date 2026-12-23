# Changelog

## v10.0.2
- Redrawn publication figures (`scripts/replot_publication_figures.py`,
  `results/publication_figures/`); layout only.
- Figs 11, 17, 18 and 19 redrawn with complete legends and one colour and marker per modulation.
- `results/decoder_checks.csv` regenerated on new random frames.

## v10.0.1
- Threshold records state their type (screening or decoder-qualified).
- Fig. 20 efficiency labelled as drain efficiency, Pout/PDC.
- Added `scripts/nearfield_spherical.py` and `scripts/tableA2_from_qualification.py`.

## v10.0.0
- Thresholds of the Table 10 and Figs 18-19 operating points qualified by RS decoding on
  512 independent frames per step.
- Decoded results reported per frame, with whole-frame bootstrap intervals.
- Word-error rate evaluated at the Es/N0 of each candidate.
- Energy per bit computed from the selected operating point.

## v9.0.0
- Link thresholds measured on the oversampled SC-FDE waveform; they replace the analytic
  link-level model of v8.
- RS(255,239) and QC-LDPC (1440,1056) decoding added.
- Gaseous absorption: dry-air pressure passed to the ITU-R P.676-12 calculation.
- Fig. 8: capacity integrated over the channel. Fig. 19: indoor air conditions.

## v8.0.0
- Fig. 8: noise power computed in the bandwidth of each channel.
- SC-FDE receiver with equalisation, phase tracking and I/Q compensation.
- Table 8 Es/N0 derived from the Table 7 parameters.
- Planar arrays and ITU-R P.836/P.1510 climate data in the availability analysis.
- Fig. 5: ETSI ABG model curves only.

## v7.0.0
- First public release. Full ITU-R P.676 line-by-line absorption.
