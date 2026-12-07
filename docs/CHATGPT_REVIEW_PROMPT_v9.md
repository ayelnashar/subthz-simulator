# Prompt for the independent re-review of simulator v9

You audited v8 of the sub-THz simulator for ITUJ-2026-0081 and found it insufficient
(19 findings; four decoded test points failed the 1e-6 post-FEC target). v9 is attached:
the repository zip (with `data/perf_tables_v9.json`), the executed notebook, the figures
with their CSV files, and `docs/V9_AUDIT_RESPONSE.md`, which maps each of your 19 findings
to the change made and to the file that shows the evidence.

Please review v9 as strictly as v8:

1. Re-run your independent decoder check (valid systematic RS(255,239) words, Gray labels,
   seeded bit interleaver, 192-block frames, failed words passed through) at:
   - every mode selected in `table10_operating_point.csv`, at the operational threshold
     `snr_op_dB` from `threshold_table_v9.csv` (the lowest Es/N0 the engine admits);
   - QPSK, 2 GBd, 6 dB IBO at its operational threshold (Figs 18-19);
   - your four v8 test points, at the Es/N0 v9 assigns them.
   Compare with `decoder_validation.csv`.
2. Check the threshold rule in `c08_perf` / `threshold_snr()`: per-frame raw errors over
   16 frames with stratified ripple placement, frame-conditional iid prediction, bootstrap
   95th percentile. Is the rule sound and conservative enough? Is 16 frames enough?
3. Check the oversampled RRC chain (`c06_phy`): PA on the waveform, CP, matched filter,
   Es/N0 definition, PA output power vs IBO, receiver (MMSE N0/Es, Wiener phase tracker,
   pilot-only gain and LLR variance), bit labels including 8-APSK.
4. Check `c07_fec`: the RS iid expression, the reedsolo path, the QC-LDPC construction
   (no 4-cycles, rank 384) and the min-sum decoder.
5. Check P.676 dry pressure, P.836 log-p interpolation and tails, Fig. 8 integration and
   crossing, Clopper-Pearson intervals, CSV completeness, Fig. 20(b) derivation.
6. For each of your 19 findings state: resolved / partially resolved / not resolved, with
   evidence, and list any new error introduced by v9.
7. State whether v9 is sufficient to rebuild Fig. 11, Figs 17-20 and Tables 8, 10, 11 of the
   manuscript, and which conclusions the evidence does or does not support.

Report numbers with their counts and intervals. Do not accept any claim in the response
document without checking it against the code or the CSV files.
