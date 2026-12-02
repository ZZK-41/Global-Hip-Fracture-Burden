"""Final analysis, step 4: one table of the level evidence (GBD 2023 incidence / independently observed incidence) used by
Figure 1 and Table 1. Values come from the checked Stage 1-3 result files (Stage 3 R check: max difference 2.8e-13) and, for the
population-based studies in low-income and middle-income countries, from lmic_compare.py.
Writes results/level_by_source.csv (one row per figure row) and results/level_summary.json."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common as cm
HERE = cm.HERE; R1, R2, R3 = cm.P1 / 'results', cm.P2 / 'results', cm.P3 / 'results'
J = lambda p: json.load(open(p))
E = J(R3 / 'evidence_update.json'); AU = pd.read_csv(R3 / 'audit_ratios.csv'); S72 = pd.read_csv(R3 / 'eurostat_s72_matched_by_country.csv')
HS = pd.read_csv(HERE / 'results/national_series_summary.csv')   # Stage 1 file with the Ecuador row corrected (national_corrections.py)
SG = pd.read_csv(R1 / 'vintage_gbd2019_vs_2023_sing_sites.csv')
CH = pd.read_csv(R2 / 'china_gbd_vs_claims.csv'); NIS = J(R2 / 'us_hrs_vs_nis.json')
SD = pd.read_csv(R2 / 'survey_survivors_decedents_vs_gbd.csv'); SD = SD[SD.band == 'all'].set_index(['survey', 'group'])
SV = pd.read_csv(R2 / 'survey_vs_gbd_hospital.csv').drop_duplicates('survey').set_index('survey'); SM = J(R2 / 'survey_survivorship_measured.json')
FAC = max(SM['HRS']['factor'], SM['KLoSA']['factor'])
rows = []
def row(group, label, est, lo, hi, interval, observed, obs_unit, ages, years, ascertainment, gbd_input, kind='filled', survivors=None, n_units=None):
    rows.append(dict(group=group, label=label, ratio=est, lo=lo, hi=hi, interval=interval, observed=observed, observed_unit=obs_unit, ages=ages, years=years,
                     ascertainment=ascertainment, gbd2023_input=gbd_input, kind=kind, survivors_only=survivors, n_units=n_units))
q = lambda s: (float(s.median()), float(s.quantile(.25)), float(s.quantile(.75)))
rr = lambda d: (float(d.ratio.median()), float(d.ratio.min()), float(d.ratio.max()))
g = 'Hospital discharges'
row(g, 'Eurostat, all femur fractures, 29 countries', *q(S72.ratio_s72_matched), 'IQR', int(S72.obs.sum()), 'discharges', '≥65', '2015–19',
    'Inpatient discharges, principal diagnosis S72; GBD hip plus other femur categories', 'National discharge data are inputs for some countries (latest input year, median 2008)', n_units=len(S72))
row(g, 'National hip fracture series, 9 countries', *q(HS.gbd_to_hospital_ratio), 'IQR', int(round(HS.mean_annual_cases.sum())), 'cases per year', '≥65', '2015–19',
    'National hospital series, S72.0–S72.2', 'Partly (eg, Chile discharges)', n_units=len(HS))
he = AU[AU.source.str.startswith('England HES')].iloc[0]
row(g, 'England, first admissions', np.nan, he.ratio_if_upper, he.ratio, 'bounds', f"{int(he.observed)}–{int(he.observed_upper)}", 'first admission episodes', '≥65', '2023–24',
    'Hospital Episode Statistics, first admission episodes; published count bounds', 'HES 2001–17 is an input; 2023–24 is outside the input years', kind='bounds')
row(g, 'USA, National Inpatient Sample', NIS['gbd65_over_nis'], NIS['gbd65_over_nis'], NIS['gbd65_over_nis'], 'lower bound', int(round(NIS['nis_allage_2016_19'])), 'weighted discharges (all ages)', 'All', '2016–19',
    'Weighted inpatient discharges, S72.0–S72.2, all ages', 'Same HCUP system as an input (State Inpatient Databases)')
g = 'Hip fracture audits and registries'
for key, lab, ag, asc, inp in (('England NHFD', 'England, National Hip Fracture Database', '≥60', 'Clinical audit, all hospitals admitting hip fractures', 'Not listed among inputs'),
                               ('Scotland', 'Scotland, Scottish Hip Fracture Audit', '≥50', 'Clinical audit, all 17 hospitals; includes non-operated cases and deaths before admission', 'Not listed among inputs'),
                               ('Ireland', 'Ireland, Irish Hip Fracture Database', '≥60', 'Clinical audit, all 16 trauma hospitals', 'Not listed among inputs'),
                               ('Denmark', 'Denmark, hip fracture registry, operated', '≥65', 'Clinical registry, surgically treated cases only', 'Not listed among inputs')):
    d = AU[AU.source.str.startswith(key)]
    yrs = f"{int(d.year.min())}–{str(int(d.year.max()))[2:]}" if d.year.nunique() > 1 else str(int(d.year.iloc[0]))
    est = rr(d) if len(d) > 1 else (float(d.ratio.iloc[0]), np.nan, np.nan)
    row(g, lab, *est, 'range' if len(d) > 1 else 'point', int(d.observed.sum()), 'cases', ag, yrs, asc, inp)
row(g, 'Hip fracture databases, 8 countries', *q(SG.ratio_gbd2023_to_obs), 'IQR', int(SG.observed_sing.sum()), 'cases', '≥50', '2018', 'National hip fracture databases with near-complete coverage (multinational registry study)', 'Not checked', n_units=len(SG))
g = 'Insurance claims'
row(g, 'China, urban health-insurance claims', float(CH.ratio.median()), float(CH.ratio.min()), float(CH.ratio.max()), 'range', np.nan, 'rates only', '≥65', '2012–16',
    'Urban employee and resident basic medical insurance, 23 provinces', 'No hospital or claims input listed for China')
g = 'Population cohorts, self-reported hip fracture, decedents included'
coh = []
for s, lab, inp in (('HRS', 'HRS, USA', 'None found'), ('KLoSA', 'KLoSA, Republic of Korea', 'No non-fatal injury input listed for the Republic of Korea')):
    c, sv = SD.loc[(s, 'cohort')], SD.loc[(s, 'survivors')]
    row(g, lab, 1 / c.OE_gbd, 1 / c.hi, 1 / c.lo, '95% CI', int(c.events), 'events', '≥65', '2010–20', 'Core and exit (proxy) interviews', inp, survivors=1 / sv.OE_gbd, n_units=int(c.persons))
    coh.append((int(c.events), int(c.persons)))
el = E['elsa']; ev = SV.loc['ELSA']
row(g, 'ELSA, England', el['corrected_england'][0], *el['corrected_england_ci_at_fmax'], '95% CI', int(ev.events_2010on), 'events', '≥65', '2010–18', 'Core interviews; survivor estimate corrected for decedents', 'None found',
    survivors=el['survivor_gbd_over_survey_england'], n_units=int(ev.persons_2010on)); coh.append((int(ev.events_2010on), int(ev.persons_2010on)))
o = SV.loc['SHARE']
row(g, 'SHARE, 20 countries', 1 / (o.OE_gbd_2010on * FAC), 1 / (o.OE_gbd_2010on_hi * FAC), 1 / (o.OE_gbd_2010on_lo * FAC), '95% CI', int(o.events_2010on), 'events', '≥65', '2010–19',
    'Core interviews; survivor estimate corrected for decedents', 'None found', survivors=1 / o.OE_gbd_2010on, n_units=int(o.persons_2010on)); coh.append((int(o.events_2010on), int(o.persons_2010on)))
pe = E['pooled_4_cohorts']['england_rates']
row(g, 'Four cohorts pooled, 23 countries', pe[0], pe[1], pe[2], '95% CI', sum(c[0] for c in coh), 'events', '≥65', '2010–20', '', '', kind='pooled', n_units=sum(c[1] for c in coh))
# ---- population-based studies in low-income and middle-income countries (systematic search; primary studies only)
LS = HERE / 'results/lmic_studies_vs_gbd.csv'
g = 'Population-based studies, low-income and middle-income countries'
if LS.exists():
    L = pd.read_csv(LS); L = L[L.primary.astype(bool)].copy()
    SR = pd.read_csv(cm.H1, usecols=['location_id', 'location_name']).drop_duplicates(); srm = cm.superregion_of()
    L['sr'] = L.location.map(dict(zip(SR.location_name, SR.location_id.map(srm))))
    ORD = ['Sub-Saharan Africa', 'South Asia', 'North Africa and the Middle East', 'Latin America and the Caribbean', 'Central Europe, eastern Europe, and central Asia', 'Southeast Asia, east Asia, and Oceania']
    L['o'] = L.sr.map({k: i for i, k in enumerate(ORD)})
    DISP = {'Gambia': 'The Gambia', 'Iran (Islamic Republic of)': 'Iran', 'Republic of Moldova': 'Moldova'}
    LAB = {'GMB_Wilson2026': 'The Gambia, western region', 'ZAF_Hawley2022': 'South Africa, 8 districts', 'BWA_Kebaetse2021': 'Botswana, national',
           'ZWE_Wilson2025': 'Zimbabwe, Harare', 'IND_Dhanwal2013': 'India, Rohtak district', 'IRN_Valizadeh2008': 'Iran, Zanjan province',
           'IRN_Beyranvand2009': 'Iran, Kermanshah city', 'BRA_Silveira2005': 'Brazil, Fortaleza', 'KAZ_Issayeva2020': 'Kazakhstan, Taldykorgan',
           'MDA_Zakroyeva2020': 'Moldova, two districts', 'UKR_Povoroznyuk2018': 'Ukraine, two regions', 'THA_Sucharitpongpan2019': 'Thailand, Nan province'}
    def short(sv):
        sv = re.sub(r'\s*\(.*?\)', '', str(sv)).strip()
        return {'national': 'national', 'national ': 'national'}.get(sv, sv)
    for r in L.sort_values(['o', 'location', 'data_years']).itertuples():
        y = str(r.data_years); y = y if '-' not in y else y[:4] + '–' + y.split('-')[1][2:]
        lab = LAB.get(r.study_id, f"{DISP.get(r.location, r.location)}, {short(r.setting_short)}")
        row(g, lab, r.ratio_65plus, r.lo_65plus, r.hi_65plus, '95% CI' if pd.notna(r.lo_65plus) else 'point', r.cases_65plus, 'cases', '≥' + str(r.ages_primary).rstrip('+'), y,
            str(getattr(r, 'ascertainment', '')), cm.LMIC_INPUTS[r.location][0])
    row(g, f"Median of {len(L)} studies", float(L.ratio_65plus.median()), float(L.ratio_65plus.quantile(.25)), float(L.ratio_65plus.quantile(.75)), 'IQR',
        L.cases_65plus.sum(min_count=1), 'cases', '≥65', '', '', '', kind='median')
L1 = pd.DataFrame(rows)
def txt(r):
    if r.interval == 'lower bound': return f'≥{r.ratio:.2f}'
    if r.interval == 'point' or pd.isna(r.lo): return f'{r.ratio:.2f}'
    if r.interval == 'bounds': return f'{r.lo:.2f}–{r.hi:.2f}'
    return f'{r.ratio:.2f} ({"IQR " if r.interval == "IQR" else ""}{r.lo:.2f}–{r.hi:.2f})'
L1['text'] = L1.apply(txt, axis=1)
L1.to_csv(HERE / 'results/level_by_source.csv', index=False)
nonpool = L1[~L1.kind.isin(['pooled', 'median'])]; pts = nonpool.ratio.where(nonpool.interval != 'bounds', (nonpool.lo + nonpool.hi) / 2)
UIc = pd.read_csv(R1 / 'A_ui_coverage.csv')
sc = E['scope_eu27_2_2019_50plus']
summ = dict(scope_gbd_over_scope=sc['ratio'], rows=int(len(nonpool)), min_point=[nonpool.loc[pts.idxmin(), 'label'], float(pts.min())], max_point_excl_lower_bound=[nonpool.loc[pts[nonpool.interval != 'lower bound'].idxmax(), 'label'], float(pts[nonpool.interval != 'lower bound'].max())],
            all_above_1=bool((pts > 1).all()), non_input_sources_range=None,
            audit_years_below_gbd_lower_ui=[int((AU.lower_ui_ratio > 1).sum()), int(len(AU))], lowest_lower_ui_ratio=float(AU.lower_ui_ratio.min()),
            eurostat_countries_below_lower_ui=[int(UIc.obs_below_lower.sum()), int(len(UIc))],
            cohorts=dict(events=sum(c[0] for c in coh), persons=sum(c[1] for c in coh)),
            hrs_proxy_half=SM['HRS']['cohort_gbd_over_survey_if_proxy_half'], hrs_cohort_over_nis=NIS['hrs_cohort_over_nis'])
(HERE / 'results/level_summary.json').write_text(json.dumps(summ, indent=1, ensure_ascii=False))
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 60)
print(L1[['group', 'label', 'text', 'observed', 'observed_unit', 'ages', 'years', 'n_units']].to_string(index=False)); print(json.dumps(summ, indent=1, ensure_ascii=False))
