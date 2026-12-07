"""Quick start: absorption, link budget, measured thresholds, operating point
and a small availability run.

    pip install -r requirements.txt
    python examples/quickstart.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import subthz_sim as s

for f in (140, 220, 300):
    print(f"{f} GHz, 20 C, 90% RH: {s.gaseous_attenuation_db_per_km(f, 20, 90):6.3f} dB/km "
          f"({s.P676_IMPLEMENTATION})")

lb = s.LinkBudget()
for f in (24e9, 140e9, 300e9):
    print(f"Rx @200 m, {f/1e9:.0f} GHz, 90% RH: {lb.rx_power_dbm(f, 200, 90):7.2f} dBm")

for mod, R, ibo in [("QPSK", 2e9, 6.0), ("8-PSK", 9e9, 3.0), ("16-QAM", 12e9, 9.0)]:
    t = s.threshold_snr(mod, R, ibo)
    print(f"{mod} {R/1e9:.0f} GBd IBO {ibo:.0f} dB: Es/N0 threshold {t['snr_op_db']:.2f} dB "
          f"(noiseless raw BER {t['floor_ber']:.2e})")

lb_op = s.LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15)
for d in (10, 50, 100):
    b = s.optimal_operating_point(lb_op, 140e9, d, 60)
    print(f"140 GHz, {d} m: {b['mod']} {b['symrate']/1e9:.0f} GBd IBO {b['ibo']:.0f} dB -> "
          f"{b['rate']/1e9:.2f} Gb/s delivered")

lb_av = s.LinkBudget(Gt_dbi=40, Gr_dbi=25)
for d in (250, 310, 370):
    r = s.link_availability(lb_av, 300e9, d, "QPSK", 2e9, climate="Dubai", n_trials=2000)
    print(f"Dubai, {d} m: availability {100*r['avail']:.1f}% "
          f"[{100*r['ci_lo']:.1f}, {100*r['ci_hi']:.1f}]")
