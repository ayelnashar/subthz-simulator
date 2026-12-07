"""Re-measure every cached link table from scratch: threshold table, Fig. 11
counts and the decoder qualification of the Table 10 / Figs 18-19 operating
points. Writes data/perf_tables_v10.json. Several hours on two cores.

    python scripts/build_tables.py [processes]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import subthz_sim as s

n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
s.build_threshold_table(processes=n).to_csv("data/threshold_table_v10.csv", index=False)
s.fig11_dataset(processes=n).to_csv("data/fig11_v10.csv", index=False)
lb = s.LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15)
s.qualify_operating_points(lb, 140e9, [10, 25, 50, 75, 100, 125, 150, 175, 200], 60.0, processes=n)
s.qualify_threshold("QPSK", 2e9, 6.0, processes=n)
