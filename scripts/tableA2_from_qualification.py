"""Table A2 of the manuscript: the passing row of each decision-critical configuration in
results/decoder_qualification.csv, with the screening threshold and the number of decode rounds."""
import os, pandas as pd
here = os.path.join(os.path.dirname(__file__), '..', 'results')
q = pd.read_csv(os.path.join(here, 'decoder_qualification.csv'))
rows = []
for (m, r, i), g in q.groupby(['modulation', 'symrate_GBd', 'IBO_dB'], sort=False):
    g = g.sort_values('step'); last = g.iloc[-1]
    rows.append(dict(modulation=m, symrate_GBd=r, IBO_dB=i,
                     screening_threshold_dB=round(g.iloc[0].screening_threshold_dB, 2),
                     qualified_threshold_dB=round(last.qualified_threshold_dB, 2), decode_rounds=len(g),
                     passed=bool(last.passed), info_bit_errors=int(last.info_bit_errors), info_bits=int(last.info_bits),
                     error_frames=int(last.error_frames), frames=int(last.frames)))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(here, 'tableA2_decoder_qualification.csv'), index=False)
print(out.to_string(index=False))
