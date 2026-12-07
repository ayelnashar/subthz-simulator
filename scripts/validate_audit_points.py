"""Real RS(255,239) decoding at the four configurations the independent audit
found failing in v8, at the Es/N0 the v9 link budget assigns them, and at the
v9 threshold of the Figs 18-19 configuration.  ~1.1e7 information bits each.

    python scripts/validate_audit_points.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import subthz_sim as s

lb = s.LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15)
rows = []
for d, m, R, i in [(10, "16-QAM", 12e9, 9.0), (25, "8-PSK", 9e9, 3.0), (50, "QPSK", 10e9, 3.0)]:
    e = s.evaluate_mode(lb, 140e9, d, 60.0, m, R, i)
    rows.append(s.rs_validation_point(f"{d} m, v9 admits={e['feasible']}", m, R, i, e['snr']))
t = s.threshold_snr("QPSK", 2e9, 6.0)
rows.append(s.rs_validation_point("QPSK 2 GBd at v8 threshold 10.231 dB", "QPSK", 2e9, 6.0, 10.231))
rows.append(s.rs_validation_point("QPSK 2 GBd at v9 operational threshold", "QPSK", 2e9, 6.0, t['snr_op_db']))
for r in rows:
    print(f"{r['case']:42s} {r['modulation']:6s} {r['symrate_GBd']:4.0f} GBd  Es/N0 {r['EsN0_dB']:6.2f} dB  "
          f"raw {r['raw_BER']:.2e}  decoded {r['info_bit_errors']}/{r['info_bits']} = {r['decoded_BER']:.2e} "
          f"(95% <= {r['decoded_hi95']:.2e})  flagged {r['flagged_words']}/{r['words']}")
