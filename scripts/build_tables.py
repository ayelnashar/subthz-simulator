"""Re-measure every cached link table from scratch (threshold table, Fig. 11
counts). Writes data/perf_tables_v9.json.  About 30-60 min on two cores.

    python scripts/build_tables.py [processes]
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import subthz_sim as s

n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
s.build_threshold_table(processes=n).to_csv("data/threshold_table_v9.csv", index=False)
s.fig11_dataset(processes=n).to_csv("data/fig11_v9.csv", index=False)
