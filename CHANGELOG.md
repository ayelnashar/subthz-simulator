# Changelog

## v10.0.2 (2026-12-17) - publication figures
- `scripts/replot_publication_figures.py` redraws Figs 8, 12, 17 and 20 of the manuscript from
  the exported CSVs (no recomputation): larger text, labels clear of the data, legend terms
  matching the manuscript ("admitted", "assumed", near-field band in the Fig. 8 legend),
  panel labels on Fig. 20, closed axes box on Fig. 12. Output: `results/publication_figures/`.
- `results/decoder_checks.csv`: the four v8 configurations re-decoded on new random frames.
- No other change to the simulator, its data or any number.

## v10.0.1 (2026-12-07)
- Qualification lookup uses the exact (modulation, rate, IBO) key; manual
  threshold overrides no longer bypass it.
- Threshold records carry their type (screening or decoder-qualified); Fig. 20
  endpoints are labelled as screening thresholds.
- Fig. 20 efficiency labelled Pout/PDC (drain efficiency); PAE only under the
  high-gain approximation.
- Relative-humidity diagnostic labelled as a diagnostic, with explicit
  tolerance.
- Fig. 11 and Fig. 18 column layouts fixed; Table 8 gains the noiseless row.
- `results/` holds every exported CSV and the executed notebook of this release.
- `scripts/nearfield_spherical.py` (plane- versus spherical-wave mean gain of the 256-element ULA
  under 0.10° sway; `results/nearfield_spherical.csv`) and `scripts/tableA2_from_qualification.py`
  (`results/tableA2_decoder_qualification.csv`) reproduce the two values in the manuscript that
  were previously computed outside the notebook.
- Documentation: library header, zero-error wording above `table8_evm`, README scope.

## v10.0.0 (2026-12-07)
- **Decoder qualification of decision-critical thresholds.** The Table 10
  winner at every distance, every finalist within 1% of it, and the QPSK
  2 GBd / IBO 6 configuration of Figs 18-19 are decoded (real RS words) on
  512 reserved, independently randomised frames per step. Predeclared rule:
  decoded BER <= 0.5e-6 and whole-frame bootstrap 97.5th percentile <= 1e-6;
  otherwise +0.25 dB and a new frame set. Qualified thresholds feed back into
  the search until the winners stop changing.
- **Statistics.** Decoded results are frame-clustered (bit errors, failed
  words, error-bearing frames, whole-frame bootstrap). Clopper-Pearson is used
  only for counts of independent units (availability trials, error-bearing
  frames). Zero errors are reported as an observation, never as a BER bound.
- **FER at the actual Es/N0.** v9 held the RS word-error rate at the last
  calibration point for 245/252 candidates; v10 evaluates it at each
  finalist's actual Es/N0 and breaks goodput ties (< 0.5%) by link margin.
- **Delivered rate** counts complete RS words per frame (QPSK: 90 words in
  184,320 channel bits).
- **Radiated power** is calibrated on the transmitted frames (pilots, CP,
  I/Q, phase noise, PA ripple) at each symbol rate.
- **Fig. 20(b):** RF output, PA DC power (class-B-like envelope model) and
  delivered rate at the same operating point.
- **Fig. 11:** fixed sample per point; 192-block frames for RS and LDPC;
  zero-error points drawn at 1/N and labelled as observations.
- **Exports:** per-frame counts behind every threshold, success/trial counts
  for every sensitivity, one Table 11 row per city and distance, dry-tail
  counts. Cache keys include every effective input; atomic cache writes.
- **Sensitivity:** common random numbers across phase-noise masks; climate
  variant with temperature raised to the dew point where needed.
- Removed the unsupported historical 2*pi^2 phase-noise statement.

## v9.0.0 (2026-12-07)
- **Link-level model of the engines replaced by measurement.** v8 eq. (10)
  composed thermal noise, a high-SNR EVM floor and a constant 0.07 dB
  estimation loss and mapped the result through AWGN BER formulas; real
  decoding showed it under-predicted BER by up to 10x (QPSK 2 GBd, 6 dB IBO:
  4.4e-4 decoded at the v8 "1e-6" point). v9 measures, for every
  (modulation, symbol rate, IBO), per-frame raw bit errors of the full
  waveform link (192-block frames, 16 stratified ripple placements), predicts
  the post-RS BER frame by frame and admits a configuration only when the
  bootstrap 95th percentile of the prediction meets 1e-6. The plain iid model
  at the mean raw BER was found to under-predict decoded BER by 5-20x near the
  threshold, because RS failures concentrate in the worse frames.
- **Oversampled waveform.** RRC roll-off 0.3 at 4 samples/symbol, 32-symbol
  cyclic prefix; the Saleh PA, phase noise, I/Q imbalance and gain ripples
  act on the waveform; matched filter and symbol sampling at the receiver.
  Transmit power versus IBO is measured on the same waveform.
- **Bit-level counting.** Gray labels (exhaustive-search labelling for the
  2+6 8-APSK), Hamming-distance bit errors, no SER/m and no EVM-to-BER switch.
- **RS(255,239).** iid post-decoding BER p*P[Bin(254,q)>=8]
  (v8 used 128/255 per wrong byte: 4.46e-6 vs 1.11e-6 at p = 1e-3); real
  decoding with `reedsolo` and a bit interleaver checks the frame-conditional
  use of the model (decoder_validation.csv).
- **QC-LDPC (1440,1056), rate 11/15** simulated with soft min-sum decoding
  (author-constructed matrix with the length and rate of the 802.15.3d mode).
- **Receiver.** MMSE regularisation N0/Es from the training residual; Wiener
  phase tracker designed from the PLL mask; final gain and LLR variance from
  pilots, never from the payload.
- **Throughput** counts delivered information bits per second (training
  blocks, embedded pilots, CP, RS rate, FER); every feasible candidate exported.
- **P.676:** dry pressure (total - e) is passed to the itur 0.4.0 kernel,
  which implements ITU-R P.676-12 (44 O2 + 35 H2O lines).
- **P.836:** log-p interpolation, full-year sampling with flagged tails;
  P.1510 temperature with +/-10 C sensitivity.
- **Fig. 8:** root-solved 1 Tb/s crossing, capacity integrated over the
  channel (IEEE 802.15.3d ch. 69), near-field region of the 45 dBi aperture shaded.
- **Fig. 19:** indoor air (23 C, RH 40-60%) instead of outdoor Singapore climate.
- **Fig. 20(b):** E_b = P_DC / R_delivered from the operating-point engine.
- **Statistics/export:** Clopper-Pearson intervals, integer counts, unrounded
  CSV for every figure; cache keyed by the exact configuration; paired
  realisations in Table 8; HPBW by root bracketing; gain-conflict check.
- Sensitivity: phase-noise mask (knee, floor, plateau), IBO extension for
  64-QAM, threshold rule, temperature, sway.

## v8.0.0 (2026-12-07) - journal revision (ITUJ-2026-0081)
- **Fig. 8 capacity.** Noise is computed in the bandwidth of each curve
  (`LinkBudget.snr_db(..., B_hz)`). v7 used the 2.16 GHz noise floor for the
  20 and 69.12 GHz curves. 69.12 GHz now gives 100.5 Gb/s at 100 m and
  1 Tb/s only up to about 1 m.
- **RF chain rebuilt as an SC-FDE link with receiver compensation.**
  Pilot-based MMSE frequency-domain equalisation of the PA and mixer
  responses, pilot-aided phase tracking, widely-linear I/Q compensation.
  PA compression (Saleh), residual phase noise and estimation noise remain.
  `compensate=False` gives the uncompensated reference.
- **Phase noise.** PLL-type PSD (plateau to the loop bandwidth, -20 dB/dec,
  white floor) replaces the single-point Wiener walk.
- **Table 8 SNR** is derived from the Table 7 parameters (12 dBm,
  -58.4 dB, NF 10 dB) at the symbol rate: 25.4 dB at 1.66 GBd, not 42 dB.
- **RS(255,239).** RS-symbol error probability from the bit error rate
  over GF(256) and the standard bounded-distance expression.
- **PA back-off** now lowers the transmit power along the Saleh curve.
- **Availability antennas.** 56x56 (40 dBi) and 10x10 (25 dBi) planar
  arrays, so the pointing loss is evaluated on the beams that give the
  link-budget gains (HPBW 1.81 and 10.2 deg).
- **Climate.** Water-vapour density from the ITU-R P.836 annual
  distribution, temperature from ITU-R P.1510, at Dubai, London, Singapore.
- **Indoor pointing.** Beam-management error (codebook quantization and
  tracking jitter) replaces the mast-sway model for Fig. 19.
- **Fig. 5.** ETSI ABG model curves with the +/- sigma band; model-generated
  points and their refit are no longer plotted.
- 10 000 Monte-Carlo trials per availability point with 95% intervals;
  parameter table for Figs 17-20 written to CSV; Fig. A pointing loss vs sway.

## v7.0.0 (2026-11-29) - first public release
- **Gaseous absorption.** New default `ABSORPTION_MODEL = 'full'`: complete
  ITU-R P.676 Annex 1 line-by-line calculation through the `itur` package
  (P.676-12 line data). The earlier model (41 O2 and 11 H2O lines, none above
  448 GHz) is kept as `'reduced'`. It underestimates absorption by about
  25-30% at 300 GHz (e.g. 5.32 vs 7.22 dB/km at 20 C, 60% RH; 3.78 vs
  5.25 dB/km at the ITU-R reference atmosphere). Long-range, high-frequency
  results change; short-range results do not change materially.
- **Climates.** `CLIMATE_RH` entries may now carry a temperature `T`. Three
  temperature-aware UAE cases added. Documentation clarifies that the legacy
  city entries are RH distributions at the link-budget temperature (20 C).
- Notebook section headings realigned with their code cells; intro rewritten.
- New importable module `subthz_sim.py` and `examples/quickstart.py`.

## v6
- 600 dpi figure export, marker policy (every Monte-Carlo point marked;
  stride markers on analytic sweeps; resonance peaks on Fig. 3).
- Fig. 3 on a 40,000-point grid (the 1,600-point grid under-resolved the
  424.76 GHz line by 19.5%).
- Fig. 8 adds the 69.12 GHz IEEE 802.15.3d channel; Fig. 10 floored at -40 dB.

## v5
- Pointing-error geometry selectable: `pointing_model='sway'` (default,
  angular deviation constant with range) or `'displacement'` (v4 behaviour,
  `sigma_theta = sqrt(var)/d`, which made availability improve with range).
- Committed value `sigma_theta_deg = 0.10`.

## v4
- Dynamic two-state blockage model, first-order power and energy-per-bit
  comparison, operating-point sensitivity analysis.
