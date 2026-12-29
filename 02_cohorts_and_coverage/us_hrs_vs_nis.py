"""US check (post hoc): HRS self-reported hip fracture (intervals with mid-point 2015.5-2020.5) and NIS weighted principal-diagnosis
S72.0-S72.2 discharges (all ages, 2016-2019), each relative to GBD 2023 (ages 65+). NIS includes ages <65, so NIS/GBD is an upper bound
for the NIS-to-GBD count ratio at ages 65+ and HRS/NIS is a lower bound.
The HRS cohort adds decedent intervals from exit interviews (hrs_exit_intervals.py)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import survey_lib as sl
X = sl.load('hrs'); X = X[X.year_mid.between(2015.5, 2020.5)]
a = sl.oe(X, 'Eg', B=1000)
G = pd.read_csv(sl.H1); G = G[(G.cause_id == 687) & (G.metric_name == 'Number') & (G.location_name == 'United States of America') & G.sex_name.isin(['Female', 'Male'])]
gbd65 = G[G.year.between(2016, 2019) & G.age_id.isin([18, 19, 20, 30, 31, 32, 235])].val.sum()
nis = pd.read_csv(sl.paths.NATIONAL / 'hip_external/us_ahrq/principal_us_allages.csv')
nis = nis[nis.definition == 'S720_S721_S722'].set_index('year').published_weighted_subtotal.loc[2016:2019].sum()
out = dict(hrs_events=int(X.event.sum()), hrs_py=float(X.pt.sum()), hrs_oe_gbd=a['OE'], hrs_oe_lo=a['lo'], hrs_oe_hi=a['hi'],
           nis_allage_2016_19=float(nis), gbd65_2016_19=float(gbd65), nis_over_gbd65=float(nis / gbd65), gbd65_over_nis=float(gbd65 / nis),
           hrs_over_nis=float(a['OE'] / (nis / gbd65)))
# survivors + decedents (exit interviews), same window
D = sl.load('hrs_exit'); D = D[D.year_mid.between(2015.5, 2020.5)]
c = sl.oe(pd.concat([X, D], ignore_index=True), 'Eg', B=1000)
out.update(hrs_cohort_events=int(X.event.sum() + D.event.sum()), hrs_cohort_oe_gbd=c['OE'], hrs_cohort_oe_lo=c['lo'], hrs_cohort_oe_hi=c['hi'],
           hrs_cohort_over_nis=float(c['OE'] / (nis / gbd65)))
json.dump(out, open(sl.HERE / 'results/us_hrs_vs_nis.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
