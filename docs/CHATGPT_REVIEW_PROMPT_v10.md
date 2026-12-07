# Prompt for the independent re-review of simulator v10

You reviewed v9 of the sub-THz simulator for ITUJ-2026-0081 and returned seven
manuscript-level findings plus audit dispositions. v10 is attached: the repository zip
(with `data/perf_tables_v10.json`), the executed notebook, the figures with their CSV files,
and `docs/V10_REVIEW_RESPONSE.md`, which maps each of your findings to the change and evidence.

Please review v10 as strictly as v9:

1. Decoder qualification (`qualify_threshold`, `qualify_operating_points`,
   `decoder_qualification.csv`): is the predeclared rule (512 reserved independent frames;
   decoded BER <= 0.5e-6 and whole-frame bootstrap 97.5th percentile <= 1e-6; +0.25 dB steps)
   adequate for a 1e-6 claim? Re-decode, with your own independent frames, every Table 10
   winner at its qualified threshold and the QPSK 2 GBd IBO 6 threshold (11.432 dB).
2. Check the frame-clustered statistics (`frame_cluster_stats`) and that no bit-level
   binomial bound remains for decoded BER.
3. Check FER at the actual Es/N0 (`rs_at` beyond calibration points), the tie rule and the
   tie sets in `table10_operating_point.csv`.
4. Check frame packing (`delivered_rate_bps`) and the framed-waveform PA calibration
   (`pa_calibration`, `tx_power_offset_db`).
5. Check Fig. 20(b): RF, PA DC (class-B-like envelope model) and rate at one operating point.
6. Check Fig. 11 fixed sampling, the zero-error presentation, exports (`threshold_frames.csv`,
   sensitivity counts, Table 11 rows) and cache keys.
7. For each of your v9 findings state resolved / partially / not resolved with evidence, list
   any new error, and state which figures and tables may now be rebuilt in the manuscript.

Report numbers with counts. Do not accept any claim in the response document without
checking it against the code or the CSV files.
