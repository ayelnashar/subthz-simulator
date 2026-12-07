# Simulator v9: response to the independent audit of v8

Each audit finding, the change made in v9, and where the evidence is. File names under
`figures_sim/` are written by the executed notebook; code sections are the notebook cells
(and the same code in `subthz_sim.py`).

## Headline result

The four configurations that failed the audit's decoded test are now rejected by the v9
engine, and real decoding at the Es/N0 v9 assigns them confirms they miss 10⁻⁶
(`decoder_validation.csv`, rows 8–11):

| Audit point | v9 Es/N0 (dB) | v9 decision | Decoded info-bit errors / bits | Decoded BER | Flagged / words | Frame-model prediction |
|---|---|---|---|---|---|---|
| 10 m, 16-QAM, 12 GBd, IBO 9 | 20.62 | rejected | 1282 / 11,013,120 | 1.16×10⁻⁴ | 141 / 5760 | 1.20×10⁻⁴ |
| 25 m, 8-PSK, 9 GBd, IBO 3 | 17.39 | rejected | 3429 / 11,099,160 | 3.09×10⁻⁴ | 372 / 5805 | 3.26×10⁻⁴ |
| 50 m, QPSK, 10 GBd, IBO 3 | 10.88 | rejected | 896 / 11,013,120 | 8.14×10⁻⁵ | 99 / 5760 | 7.34×10⁻⁵ |
| QPSK 2 GBd IBO 6 at v8 threshold 10.231 dB | 10.23 | below v9 threshold (11.44 dB) | 2726 / 11,013,120 | 2.48×10⁻⁴ | 290 / 5760 | 2.52×10⁻⁴ |

At the operational thresholds the v9 engine admits, decoding gives (rows 1–6):

| Configuration | Es/N0 (dB) | Decoded errors / bits | Decoded BER (95% upper) |
|---|---|---|---|
| QPSK 2 GBd IBO 6 (Figs 18–19) | 11.44 | 0 / 11,013,120 | 0 (≤ 3.35×10⁻⁷) |
| 8-PSK 12 GBd IBO 12 (Table 10, 10 m) | 16.85 | 0 / 11,099,160 | 0 (≤ 3.32×10⁻⁷) |
| QPSK 12 GBd IBO 9 (25 m) | 11.34 | 0 / 11,013,120 | 0 (≤ 3.35×10⁻⁷) |
| QPSK 8 GBd IBO 3 (50 m) | 11.67 | 8 / 11,013,120 | 7.3×10⁻⁷ (≤ 1.43×10⁻⁶) |
| QPSK 2 GBd IBO 3 (75 m) | 12.00 | 0 / 11,013,120 | 0 (≤ 3.35×10⁻⁷) |
| QPSK 1 GBd IBO 3 (100–150 m) | 11.04 | 0 / 11,013,120 | 0 (≤ 3.35×10⁻⁷) |

A first v9 attempt (threshold where the 95% upper limit of the mean raw BER reached
p\* = 9.85×10⁻⁴, then the iid formula) failed this check: QPSK 2 GBd decoded 2.6×10⁻⁶ and
QPSK 3 GBd IBO 3 decoded 2.0×10⁻⁵ at their thresholds. The cause is frame-to-frame variation
of the raw BER (per-frame BER ranged 4×10⁻⁴ to 2.4×10⁻³ at one setting); RS failures
concentrate in the worse frames. The final rule predicts the post-RS BER frame by frame and
averages (Section 8 of the notebook). The plain iid model at the mean raw BER under-predicts
by up to 20× at the boundary (row 1: 3.7×10⁻⁸ predicted against 8.2×10⁻⁷ decoded); the
frame model predicts 6.8×10⁻⁷.

## Finding-by-finding

| # | Audit finding | v9 change | Evidence |
|---|---|---|---|
| 1 | Table 10 points miss target | Engines use measured Es/N0 thresholds (frame-conditional RS prediction, bootstrap 95th percentile), 240 configurations | `threshold_table_v9.csv`, `threshold_measurements_v9.csv`, `decoder_validation.csv` |
| 2 | Eq. (10) misclassifies availability | Eq. (10) removed; availability uses the measured QPSK 2 GBd IBO 6 threshold (11.44 dB operational, 11.33 dB central; v8 used 10.23 dB) | `table11_availability.csv`, rows 0–1 and 10 of `decoder_validation.csv` |
| 3 | RS byte-to-bit factor | `rs_post_ber_iid(p) = p·P[Bin(254,q) ≥ 8]` (1.1137×10⁻⁶ at p = 10⁻³); real decoding with `reedsolo`; failed words passed through; miscorrections counted | `c07_fec`, `decoder_validation.csv` (`miscorrected_words` = 0 everywhere) |
| 4 | SER/m, 100-error switch, 8-APSK formula | Bit labels (Gray; exhaustive-search labelling for the 2+6 8-APSK, d_min 0.662), Hamming-distance bit errors, integer counts with Clopper–Pearson limits; zero-error points drawn at the upper bound | `fig11_ber.csv`, self-test output |
| 5 | PA at 1 sample/symbol; Gaussian output power | RRC (β = 0.3) at 4 samples/symbol; PA, PN, I/Q, ripples on the waveform; matched filter; radiated power vs IBO measured on each modulation's waveform (QPSK: +1.32 / 0 / −1.98 / −4.40 dB at IBO 3/6/9/12 relative to 6 dB) | `c06_phy`, self-test output |
| 6 | Throughput ignores overhead | Delivered rate = m·R_s × 0.8643 (192/196 × 15/16 × 512/544) × 239/255 × (1 − FER); winner and all candidates exported; SE over occupied bandwidth R_s(1+β) | `table10_operating_point.csv`, `fig17_all_candidates.csv` |
| 7 | Fig. 20 Eb typed in | E_b = P_DC,array / R_delivered with R_delivered from the operating-point engine at 300 GHz (64 elements); mmWave reference stated, not simulated. Ratio now 1.5× (5–10 m) to 18× (125 m) | `fig20_energy_per_bit.csv`, `fig20_per_element_power.csv` |
| 8 | MMSE term, payload gain, fixed penalty | MMSE N0/Es from the training residual; Wiener pilot phase tracker; final gain and LLR variance from embedded pilots only; no constant penalty (receiver loss is inside the measured thresholds; Table 8 AWGN-only EVM −24.8 dB at 25.37 dB Es/N0) | `c06_phy`, `table8_evm.csv` |
| 9 | "64-QAM not viable"; FEC attribution | 64-QAM is floor-limited by PA compression at every IBO ≤ 12 dB (raw floor 3–4×10⁻³ at 12 dB); it becomes feasible at IBO 15 dB (1–8 GBd, Es/N0 ≥ 27.9 dB) and 18 dB, at −7.2 / −10.0 dB transmit power. RS(255,239) labelled author-selected; QC-LDPC (1440,1056) rate 11/15 simulated, labelled author-constructed (not the standard's matrix) | `ibo_extension_64qam.csv`, `fig11_ber.csv` (panel c), `parameters.csv` |
| 10 | P.676 pressure, version | Dry pressure = total − e passed to itur; P.676-12 (itur 0.4.0, 44 O2 + 35 H2O lines). 300 GHz, 20 °C, 90% RH: 11.6704 dB/km. 90% RH vs no gas: 2.33 / 5.84 dB at 200 / 500 m; 10→90% RH: 2.13 / 5.32 dB | `c02_p676`, `table5_lb_200m.csv`, `table6_lb_500m.csv` |
| 11 | P.836 interpolation, tails, joint T–ρ | Log-p interpolation (Dubai 40%: 17.793 g/m³); full year sampled, draws beyond 0.1% / 99% held at the end values and counted; conservative availability counts every wettest-tail draw as outage; ±10 °C sensitivity. **Open:** P.1510 annual mean T with P.836 density implies RH > 100% in 2% (Dubai) and 24% (London) of draws; reported per point (`rh_over_100_frac`), not corrected | `table11_availability.csv`, `fig18_sensitivity.csv` |
| 12 | Fig. 8 crossing, channel, near field | Root-solved crossing; capacity integrated over the channel with uniform PSD. 100 m: 93.24 Gb/s (300 GHz-centred), 107.15 Gb/s (IEEE ch. 69, 252.72–321.84 GHz); 1 Tb/s up to 1.003 / 1.004 / 1.050 m. d < 6.40 m shaded as the near field of the 45 dBi aperture | `fig8_capacity_summary.csv`, `fig8_capacity_curves.csv` |
| 13 | Wald CIs, incomplete CSVs | Clopper–Pearson everywhere, integer successes/trials exported; one unrounded dataset per figure and table; CSV for every figure (2, 3, 5–11, 17–20, A) | `figures_sim/*.csv` |
| 14 | Seeds, cache keys, HPBW, gain conflict | Table 8 paired (same frames and draws for both receivers, 4 frames); cache key = SHA-1 of the full configuration (all impairments, receiver constants, frame length, frame count, target); independent seeds per availability point; `link_availability` raises on Gt/Gr vs array-gain conflict; HPBW by root bracketing to the first null (N = 2 gives 59.9°) | `c08_perf`, `c09_engines`, `c05b_upa` |
| 15 | Indoor tracking / blockage ceiling | Fig. 19 uses indoor air (23 °C, RH 40–60%); stated as stationary snapshot availability (no motion, latency or re-acquisition); 1 − p_block lines described as the complete-blockage reference only | `fig19_blockage.csv`, notebook text |
| 16 | PN mask sourcing, v7 2π² claim | v7 claim dropped from the code history notes. Mask bracketed: knee 0.3 / 1 / 3 MHz, floor −130 / −140 / −150 dBc/Hz, plateau −80 / −85 / −90 dBc/Hz; thresholds move by −0.4 to +1.7 dB (largest: 16-QAM, 3 MHz knee) | `phase_noise_sensitivity.csv` |
| 17 | Arrays (correct) | Unchanged: 39.964 / 25.000 dBi, HPBW 1.8102° / 10.1930° | self-test, `figA_pointing_loss.csv` |
| 18 | Table 7 SNR, I/Q (correct) | Unchanged: Es/N0 25.374 dB at 1.66 GBd (24.23 dB in 2.16 GHz); IRR 23.44 dB; Es/N0 vs channel SNR stated in the Table 8 cell | `table8_evm.csv` cell output |
| 19 | Fig. 5 provenance (correct) | Curves only, ±σ labelled shadowing; synthetic self-check not plotted | `fig5_abg_models.csv` |

## What the v9 evidence supports for the manuscript

- Table 10 (140 GHz, Gt 30 / Gr 15 dBi, Pt 10 dBm): 8-PSK 12 GBd IBO 12 at 10 m (29.16 Gb/s
  delivered); QPSK from 25 m (19.44 Gb/s at 25 m, 12.96 at 50 m, 3.24 at 75 m, 1.62 at 100–150 m);
  outage at 175 m and beyond. 16-QAM is feasible up to 25 m but never the winner; 64-QAM is never
  feasible within IBO ≤ 12 dB.
- Fig. 11 (Table 7 link, IBO 6 dB, RS): QPSK meets 10⁻⁶ at every rate 1–12 GBd; 8-PSK up to
  9 GBd; 8-APSK up to 6 GBd; 16-QAM and 64-QAM at no rate. With the QC-LDPC code, QPSK, 8-PSK,
  8-APSK and 16-QAM decode with zero word errors at every rate (≈1.5×10⁶ information bits each,
  so BER ≤ 2.5×10⁻⁶ at 95%); 64-QAM fails.
- Fig. 18 / Table 11 (300 GHz, QPSK 2 GBd): ≥ 99% availability up to 220 m in Dubai, 280 m in
  London, 250 m in Singapore; 0% beyond 370 m (Dubai), 400 m (London), 310 m (Singapore).
- Fig. 19 (indoor, no blocker): 100% at every distance to 150 m. Indoor pedestrian falls below
  99% at 20 m and settles at about 93%; dense crowd is below 99% from 10 m (settles at about 77%);
  industrial vehicle is below 99% already at 5 m (settles at about 87%).
- Fig. 20: per-element DC 33.3 vs 500 mW (15×); energy per delivered bit 0.82–9.9 nJ/bit for the
  sub-THz array over 5–125 m against 0.54 nJ/bit for the stated mmWave reference (1.5× to 18×).
