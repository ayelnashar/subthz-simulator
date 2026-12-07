"""Real RS(255,239) decoding on independently randomised frames at the four
configurations the independent audit found failing in v8 (at the Es/N0 the
v10 link budget assigns them) and at the qualified Figs 18-19 threshold.

    python scripts/validate_audit_points.py [frames]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import subthz_sim as s

n = int(sys.argv[1]) if len(sys.argv) > 1 else 128
lb = s.LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15)
cases = []
for d, m, R, i in [(10, "16-QAM", 12e9, 9.0), (25, "8-PSK", 9e9, 3.0), (50, "QPSK", 10e9, 3.0)]:
    e = s.evaluate_mode(lb, 140e9, d, 60.0, m, R, i)
    cases.append((f"{d} m, v10 admits={e['feasible']}", m, R, i, e['snr']))
cases.append(("QPSK 2 GBd at v8 threshold 10.231 dB", "QPSK", 2e9, 6.0, 10.231))
_, th = s._thr("QPSK", 2e9, 6.0)
cases.append(("QPSK 2 GBd at v10 admission threshold", "QPSK", 2e9, 6.0, th))
for lbl, m, R, i, snr in cases:
    st = s.decode_check(m, R, i, snr, n_frames=n, tag="script", processes=2)
    print(f"{lbl:40s} {m:6s} {R/1e9:4.0f} GBd  Es/N0 {snr:6.2f} dB  errors {st['info_bit_errors']}/{st['info_bits']} "
          f"= {st['BER']:.2e}  failed words {st['error_words']}/{st['words']}  "
          f"error frames {st['error_frames']}/{st['frames']}")
