"""Rank gold dimming events by similarity to ASASSN-24fw (criteria from arXiv:2507.03080, 2507.05367, 2511.02581)."""
import pandas as pd, numpy as np, sys
g = pd.read_csv('catalog/gold_new_dimming_events.csv')
e = pd.read_csv('catalog/extinction_law.csv')[['source_id', 'A_BP_over_A_RP', 'err']]
ir = pd.read_csv('catalog/ir_extinction_best.csv')[['source_id', 'A_W1_over_A_opt', 'err_W1', 'ir_class']]
d = g.merge(e, on='source_id', how='left').merge(ir, on='source_id', how='left')
d['dur_d'] = d.ev_end_mjd - d.ev_start_mjd
d['depth'] = d[['ev_depth', 'ztf_maxdip']].max(axis=1)
# 1. depth: 24fw was 4.1 mag; full credit at >=3.5, zero below 1.5
s_depth = np.clip((d.depth - 1.5) / 2.0, 0, 1)
# 2. duration: 24fw ~275 d (flat bottom ~200 d); full credit 120-600 d, partial outside
s_dur = np.where(d.dur_d.between(120, 600), 1.0, np.where(d.dur_d.between(50, 1000), 0.5, 0.0))
# 3. isolated event on a quiet star: 24fw was quiescent >10 yr, recurrences decades apart
s_iso = np.where(d.n_events <= 1, 1.0, np.where(d.n_events <= 3, 0.6, 0.2)) * np.where(d.quiet_rms < 0.03, 1.0, 0.6)
# 4. near-achromatic: 24fw delta(g-z)=0.31 (ISM-like dust would be ~1.6 in A_BP/A_RP)
r = d.A_BP_over_A_RP
s_grey = np.where(r.isna(), 0.3, np.where(r <= 1.3, 1.0, np.where(r <= 1.5, 0.5, 0.0)))
# 5. pre-existing warm-dust IR excess (24fw: L_IR/L* ~0.5%, ~1070 K and ~390 K components)
s_ir = np.where(d.ir_excess.fillna(False) | (d.w2w3 > 1.0), 1.0, np.where(d.w2w3.isna(), 0.3, 0.0))
# 6. main-sequence FGK host (24fw: F-type MS / slightly evolved)
ms_fgk = d.M_G.between(1.5, 6.5) & d.bp_rp.between(0.4, 1.6)
ms_km = d.M_G.between(6.5, 12) & d.bp_rp.between(1.6, 3.2)
s_host = np.where(ms_fgk, 1.0, np.where(ms_km, 0.5, 0.25))
ok = ~(d.flag_blend.fillna(False) | d.flag_crowded.fillna(False)) & (d.ruwe.fillna(1) < 1.4)
d['score'] = (2*s_depth + 1.5*s_dur + 1.5*s_iso + 1.5*s_grey + 1*s_ir + 1*s_host) * ok
for n, v in dict(s_depth=s_depth, s_dur=s_dur, s_iso=s_iso, s_grey=s_grey, s_ir=s_ir, s_host=s_host).items(): d[n] = v
d['deep_ok'] = d.depth >= 2.0
d = d.sort_values(['deep_ok', 'score'], ascending=False)
cols = ['source_id', 'grade', 'deep_ok', 'score', 'depth', 'ev_depth', 'ztf_maxdip', 'dur_d', 'n_events', 'quiet_rms', 'A_BP_over_A_RP', 'w2w3', 'ir_excess',
        'A_W1_over_A_opt', 'M_G', 'bp_rp', 'ruwe', 'morph', 'ra', 'dec', 'parallax', 's_depth', 's_dur', 's_iso', 's_grey', 's_ir', 's_host']
d[cols].to_csv('followup/ranking_24fw.csv', index=False)
pd.set_option('display.width', 250); print(d[cols[:17]].head(14).to_string(index=False))
