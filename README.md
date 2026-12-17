# Sub-THz Link-Level Simulator (v10.0.2)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ayelnashar/subthz-simulator/blob/main/SubTHz_Simulator.ipynb)

Companion code for the ITU J-FET manuscript ITUJ-2026-0081, *Sub-Terahertz as a 6G
Capacity Layer: A Deployment and Use Cases Survey*. The notebook generates Figs 2, 3, 5–11,
17–20 and A1 of the paper and exports the numerical data for Tables 5, 6, 8, 10 and 11, all
computed at run time from physical models; no curve data is hard-coded. Every figure writes a CSV of the full,
unrounded values it plots.

## What it models

| Area | Model |
|---|---|
| Free-space loss | Friis |
| Gaseous absorption | ITU-R P.676-12 Annex 1 line-by-line (`itur` 0.4.0: 44 O2 + 35 H2O lines); dry pressure = total − vapour pressure |
| Measured path loss | ETSI GR THz 003 ABG models (Table 9 parameters), ±σ shadowing |
| Link budget | FSPL + absorption + antenna gains + thermal noise in the bandwidth used; capacity integrated over the channel |
| Arrays | ULA (beam squint, Fig. 9 misalignment) and square planar arrays (56×56 = 40 dBi, 10×10 = 25 dBi) |
| Waveform | SC-FDE, RRC roll-off 0.3 at 4 samples/symbol, 512-symbol blocks with 32-symbol cyclic prefix, training blocks and embedded pilots |
| Transceiver impairments | Tx I/Q imbalance, PLL phase noise, PA and mixer gain ripple, Saleh PA on the oversampled waveform, AWGN |
| Receiver | LS channel estimate, MMSE FDE, Wiener pilot phase tracker, widely-linear I/Q compensation, pilot-based gain and LLR variance |
| FEC | RS(255,239) (iid model validated by real decoding with `reedsolo`); QC-LDPC (1440,1056) rate 11/15 with min-sum decoding |
| Link-level performance | measured Es/N0 thresholds for every (modulation, symbol rate, IBO); exact (Clopper–Pearson) confidence limits |
| Deployment analysis | operating point (delivered throughput), Monte-Carlo availability with ITU-R P.836/P.1510 climate, beam-management error, two-state blockage, energy per delivered bit |

## Quick start

**Colab:** click the badge, then `Runtime > Run all`. Figures appear inline and are saved
at 600 dpi to `figures_sim/` with their CSV files. The measured link tables are read from
`data/perf_tables_v10.json` (shipped). Set `RECOMPUTE = True` in the first cell to
re-measure everything (several hours on two cores).

**Local:**

```bash
git clone https://github.com/ayelnashar/subthz-simulator.git
cd subthz-simulator
pip install -r requirements.txt
python subthz_sim.py                       # self-test
python examples/quickstart.py              # link budget, thresholds, operating point, availability
python scripts/validate_v8_points.py       # real RS decoding at the four v8 configurations that missed 1e-6 (128 independent frames each)
jupyter notebook SubTHz_Simulator.ipynb
```

**As a library:**

```python
import subthz_sim as s
s.threshold_snr("QPSK", 2e9, 6.0)                       # measured Es/N0 threshold
lb = s.LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15)
s.optimal_operating_point(lb, 140e9, 50, 60)              # winner at 50 m
s.link_availability(s.LinkBudget(Gt_dbi=40, Gr_dbi=25), 300e9, 300, "QPSK", 2e9, climate="Dubai")
```

## How the deployment engines decide feasibility

1. **Screening.** For every (modulation, symbol rate, PA input back-off) the full waveform
   link is run with the operational 192-block frame over 16 frames with stratified ripple
   placements; raw bit errors are counted per frame and the post-RS(255,239) BER is
   predicted frame by frame (iid expression p·P[Bin(254,q) ≥ 8] at each frame's raw BER,
   averaged over frames). The screening threshold is where the bootstrap 95th percentile of
   that prediction reaches 10⁻⁶ (`threshold_snr()`).
2. **Qualification.** Decision-critical configurations (each Table 10 winner, finalists
   within 1% of it, and the Figs 18–19 configuration) are decoded with real RS words on 512
   reserved, independently randomised frames. Predeclared rule: decoded BER ≤ 0.5×10⁻⁶ and
   whole-frame bootstrap 97.5th percentile ≤ 10⁻⁶; otherwise +0.25 dB and a new frame set
   (`qualify_threshold()`). Qualified thresholds replace the screening values.
3. **Statistics.** Decoded errors cluster within words and frames, so results are reported
   as bit errors, failed words and error-bearing frames, with whole-frame bootstrap
   intervals. Zero errors are an observation, not a BER bound.

## Key settings

| Setting | Default | Notes |
|---|---|---|
| `RECOMPUTE` | `False` | `True` re-measures all link tables |
| `OP_RULE` | `'upper95'` | `'central'` uses the central threshold estimate |
| `N_FRAMES`, `FRAME_BLOCKS` | `16`, `192` | frames per Es/N0 point, data blocks per frame |
| `ABSORPTION_MODEL` | `'full'` | `'reduced'` is the legacy model (before v7) |
| `ND_OPERATIONAL` | `192` | data blocks per frame used for throughput |
| `FIGDPI` | `600` | figure export resolution |

## Model status

The blockage, climate and power/energy analyses are first-order models with stated
assumptions. Their parameters are not measurement-validated; read the results as
illustrative trends, not site predictions. RS(255,239) is an author-selected outer code;
the QC-LDPC matrix is author-constructed with the length and rate of the IEEE 802.15.3d
THz-SC rate-11/15 mode, not the standard's matrix.

## Citation

See `CITATION.cff`.

## Licence

MIT. See `LICENSE`. Uses [`itur`](https://github.com/inigodelportillo/ITU-Rpy) (MIT) and
[`reedsolo`](https://github.com/tomerfiliba-org/reedsolomon) (MIT-style / public domain).

## Results of this release

`results/` contains every CSV exported by the executed notebook and the executed
notebook itself (`results/SubTHz_Simulator_executed.ipynb`). The manuscript
ITUJ-2026-0081 (revision 1) uses these files unchanged.
