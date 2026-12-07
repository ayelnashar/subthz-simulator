# Simulator v10: response to the independent review of v9

All numbers below come from the executed notebook (`figures_sim/*.csv`). Decoded counts are
real RS(255,239) words on reserved, independently randomised 192-block frames.

## Part A findings

| # | Finding | v10 change | Evidence |
|---|---|---|---|
| 1 | Admission at 1e-6 not established | Decision-critical thresholds qualified by decoding 512 reserved frames per step. Predeclared rule: decoded BER ≤ 0.5e-6 and whole-frame bootstrap 97.5th percentile ≤ 1e-6, else +0.25 dB on a new frame set. Covered: every Table 10 winner, every finalist within 1% of it (17 configurations), and QPSK 2 GBd IBO 6. 9 of 18 needed +0.25 dB, one (8-APSK 12 GBd IBO 6) +0.5 dB. The search was repeated with qualified thresholds until the winners stopped changing (3 rounds) | `decoder_qualification.csv` |
| 2 | Bit-level Clopper–Pearson | Decoded results reported as bit errors, failed words, error-bearing frames, whole-frame bootstrap; exact binomial bound only on the error-frame probability; zero errors reported as an observation | `decoder_qualification.csv`, `decoder_checks.csv`, `fig11_ber.csv` |
| 3 | FER held at the calibration endpoint; IBO tie | FER evaluated at each finalist's actual Es/N0 (measured beyond the calibration points); goodputs within 0.5% tied and broken by link margin, then larger IBO; tie sets exported | `table10_operating_point.csv` (`tie_set`), `fig17_all_candidates.csv` |
| 4 | Fig. 20(b) numerator fixed at 32 W | RF output per element from the framed-waveform PA calibration of the selected mode; PA DC from a class-B-like model (DC current ∝ output envelope, measured) calibrated to the stated PAE at QPSK/6 dB; same operating point for RF, DC and rate. Sub-THz/mmWave E_b ratio 1.28× (5–10 m, 16-QAM 12 GBd IBO 12, screening threshold) to 19.8× (125 m) | `fig20_energy_per_bit.csv` |
| 5 | Annual city availability | Presented as conditional climate scenarios. Added a dew-point variant (T = max(P.1510 mean, dew point), no supersaturated draw): London 280 m 99.76% → 100%, Dubai 220 m 99.82% → 99.96%; −10 °C/+10 °C rows kept with counts | `fig18_sensitivity.csv`, notebook text |
| 6 | 64-QAM at high back-off | Labelled screening (predicted) thresholds, not decoder-qualified; sampled rates 1, 4, 8, 12 GBd listed individually; no feasibility claim beyond that | `ibo_extension_64qam.csv` |
| 7 | Packing and PA calibration | Delivered rate = complete RS words per frame × 1912 / frame duration × (1 − FER) (QPSK 12 GBd: 19.367 Gb/s). PA output calibrated on the transmitted frames (pilots, CP, I/Q, phase noise, PA ripple) at each symbol rate (QPSK 8 GBd IBO 3: −1.014 dB rel. saturation) | `c06_phy`, `c09_engines`, self-test |

## Part B items

- Fig. 11: fixed sample per point (16 raw, 24 RS, 12 LDPC frames, all 192 blocks); zero
  errors plotted at 1/N and labelled; error words and error-bearing frames exported.
- Per-frame counts behind every threshold: `threshold_frames.csv` (frame, seed, ripple
  phases, errors, bits).
- Sensitivity exports carry successes/trials; Table 11 has one row per city and distance;
  dry-tail counts exported.
- Cache keys include every effective input (Table 7 link, frame counts, LDPC decoder
  settings, qualification rule); atomic cache writes.
- Phase-noise sensitivity uses common random numbers across masks (seed depends only on
  modulation, rate and IBO). Thresholds move −0.26 to +1.87 dB (largest: 16-QAM 4 GBd,
  3 MHz knee).
- CHANGELOG 2π² statement removed.
- Still open: `<github-user>` placeholder (needs the repository owner's username).

## Results for the manuscript

**Table 10** (140 GHz, Pt 10 dBm, Gt 30 / Gr 15 dBi, 20 °C, 60% RH), all thresholds
decoder-qualified:

| d (m) | Mode | Es/N0 (dB) | Qualified threshold (dB) | Margin (dB) | Delivered (Gb/s) |
|---|---|---|---|---|---|
| 10 | 8-PSK 12 GBd IBO 3 | 24.10 | 19.32 | 4.79 | 29.05 |
| 25 | QPSK 12 GBd IBO 3 | 16.12 | 11.93 | 4.20 | 19.37 |
| 50 | QPSK 7 GBd IBO 3 | 12.41 | 11.90 | 0.52 | 11.30 |
| 75 | QPSK 3 GBd IBO 3 | 12.54 | 12.45 | 0.09 | 4.84 |
| 100 | QPSK 1 GBd IBO 3 | 14.80 | 11.25 | 3.54 | 1.61 |
| 125 | QPSK 1 GBd IBO 3 | 12.83 | 11.25 | 1.57 | 1.61 |
| ≥ 150 | outage | | | | |

At 10 m the winner is one of eight tied modes (8-PSK/8-APSK at 12 GBd, 16-QAM 9 GBd IBO 12);
the exact IBO there is a tie-break, not a throughput optimum. At the actual link Es/N0 each
winner decoded 0 errors in 128 independent frames (22–33 million information bits).

**Former v8 failures** (128 independent frames each, all rejected by v10): 10 m 16-QAM
1.07×10⁻⁴; 25 m 8-PSK 3.58×10⁻⁴; 50 m QPSK 8.1×10⁻⁵; QPSK 2 GBd at 10.231 dB 2.24×10⁻⁴.

**Fig. 11** (Table 7 link, IBO 6 dB, 24 RS frames per point): zero decoded RS errors for QPSK at
1–12 GBd, 8-PSK at 1–10 GBd, 8-APSK at 1–6 GBd; 16-QAM and 64-QAM fail at every rate. QC-LDPC:
zero word errors for QPSK, 8-PSK, 8-APSK and 16-QAM at every rate (12 frames); 64-QAM fails.

**Figs 18–19 / Table 11** (qualified threshold 11.43 dB, unchanged from screening; 17 errors in
88.1 million bits, 2/512 frames): ≥ 99% up to 220 m (Dubai), 280 m (London), 250 m
(Singapore), as conditional scenarios. Indoor: no blocker 100% to 150 m; pedestrian below 99%
from 20 m (≈93% plateau); dense crowd from 10 m (≈77%); industrial vehicle from 5 m (≈87%).
