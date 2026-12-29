"""Final analysis, step 2: GBD 2023 hip fracture incidence vs population-based incidence studies in low-income and middle-income countries
(systematic search, Research_Data/systematic_review/). Usage: python3 -I lmic_compare.py <review_dir>
Inputs: included_studies.csv and extracted_rates.csv (rates per 100,000). Before selection, CORRECT recomputes
one inconsistent printed rate from cases and population. The selection rules for each study follow.
  1. Rows without a numeric rate, and bands starting below 50 years, are not used.
  2. Summary rows are dropped: a row whose age band contains another row's band in the same period, area, and sex (eg, "total over 65").
  3. Period: the most recent period with age-specific rows from 65 years upwards, excluding periods labelled as pandemic years.
  4. Use sex-specific rows if each sex has at least two distinct band starts. Otherwise prefer combined-sex rows when available.
  5. Areas reported separately within one study are combined (pooled rate = cases / population when both are given, otherwise the mean rate).
  6. Annualise partial-year rates specified in ANNUAL.
  7. Primary studies must cover the selected starting age (no later than 65) through 89 without gaps, have more than
     one distinct band start in the selected rows, have no high overall risk of bias and be outside NATIONAL.
Comparison: GBD 2023 counts and populations (5-year groups; 95+ treated as 95-104) are allocated to the study's age bands by the share of
each GBD group's years that fall in the band. Ratio = GBD expected events / study expected events on the GBD population.
Start with the largest band start at or below 65, or the earliest available start if all exceed 65. Include later bands.
GBD estimates are averaged over study years within 2010-2023. For periods wholly outside this interval, use the nearer endpoint.
95% CI: exact Poisson limits based on the study cases in the selected bands when all counts are available and their sum is positive.
Studies already analysed as national sources are not computed (EXCLUDE: China, urban insurance claims) or are computed for comparison but kept out
of the primary summary (NATIONAL: Ecuador, the INEC discharge system that gives the Ecuador national series).
Writes results/lmic_studies_vs_gbd.csv, results/lmic_studies_cells.csv, results/lmic_selection_log.csv, results/lmic_studies_vs_gbd.json."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import chi2
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common as cm
HERE = cm.HERE; RV = Path(sys.argv[1])
EXCLUDE = {'CHN_Zhang2020': 'analysed as the national urban insurance-claims source (table 1)'}
# Reports excluded at the final eligibility check
ADJUDICATED = {'BRA_Coelho2025': 'preprint, not published in a peer-reviewed journal',
               'CHN_Hou2022': 'no age-specific rates at ages ≥65 years (only >60 years, abstract)',
               'MEX_Clark2024': 'no age-specific rates at ages ≥65 years (only ≥60 years, abstract)'}
NATIONAL = {'ECU_LopezGavilanez2022': 'same national discharge system (INEC) as the Ecuador national series (table 1)'}
ANNUAL = {'ECU_LopezGavilanez2022': (12 / 10, 'rates printed as cases / population for March-December (10 months)')}
CASE_YEARS = {'GMB_Wilson2026': 2, 'ZWE_Wilson2025': 2}   # cases printed as annual means over the study period
S = pd.read_csv(RV / 'included_studies.csv'); X = pd.read_csv(RV / 'extracted_rates.csv')
_adj_log = [dict(study_id=k, step='excluded after review', detail=v) for k, v in ADJUDICATED.items() if k in set(S.study_id)]
S = S[~S.study_id.isin(ADJUDICATED)].copy()
h = cm.load_h1(); w = h.pivot_table(index=['location_name', 'sex_name', 'age_name', 'year'], columns='metric_name', values='val').reset_index()
w['a0'] = w.age_name.str[:2].astype(int); w['pop'] = 1e5 * w.Number / w.Rate
wpp = pd.read_csv(cm.WPP, usecols=['Location', 'LocTypeName', 'ISO3_code'], low_memory=False).drop_duplicates()
wpp = wpp[wpp.LocTypeName == 'Country/Area'].set_index('Location').ISO3_code
NAME = {"Democratic People's Republic of Korea": "Dem. People's Republic of Korea", 'Micronesia (Federated States of)': 'Micronesia (Fed. States of)', 'Palestine': 'State of Palestine'}
iso2gbd = {wpp[NAME.get(g, g)]: g for g in h.location_name.unique() if NAME.get(g, g) in wpp.index}
SEX = {'female': 'Female', 'women': 'Female', 'f': 'Female', 'male': 'Male', 'men': 'Male', 'm': 'Male', 'both': 'Both', 'total': 'Both', 'all': 'Both'}
def years_of(s):
    ys = [int(y) for y in re.findall(r'(?:19|20)\d{2}', str(s))]
    return (min(ys), max(ys)) if ys else (None, None)
def area_key(s):
    s = re.sub(r'\(.*?\)', '', str(s)); s = re.sub(r'\b(STOP|study|residents?|city)\b:?', '', s, flags=re.I)
    return re.sub(r'[^a-z]', '', s.lower())
X = X.assign(sex=X.sex.astype(str).str.strip().str.lower().map(SEX), rate=pd.to_numeric(X.rate_per_100k, errors='coerce'),
             a=pd.to_numeric(X.age_start, errors='coerce'), e=pd.to_numeric(X.age_end, errors='coerce'),
             cases=pd.to_numeric(X.cases, errors='coerce'), popn=pd.to_numeric(X.population, errors='coerce'), area=X.subpopulation.map(area_key))
X['e_eff'] = X.e.fillna(104)
# printed rates contradicted by the same study's printed cases, population, and 95% CI: recomputed from cases / population (logged)
CORRECT = {('IRN_Beyranvand2009', 'Male', 80): 'men 80+: printed 52.4 per 100 000; printed cases 31 / population 3794 give 817.1, consistent with the printed 95% CI 579.8-1207.7'}
_corr_log = []
for (sid_, sx_, a_), why in CORRECT.items():
    ix = X.index[(X.study_id == sid_) & (X.sex == sx_) & (X.a == a_) & X.cases.notna() & X.popn.notna()]
    assert len(ix) == 1, (sid_, sx_, a_, len(ix))
    X.loc[ix, 'rate'] = 1e5 * X.loc[ix, 'cases'] / X.loc[ix, 'popn']; _corr_log.append(dict(study_id=sid_, step='printed rate corrected', detail=why))
log, rows, cells = list(_adj_log) + list(_corr_log), [], []
for s in S.itertuples(index=False):
    sid = s.study_id
    if sid in EXCLUDE: log.append(dict(study_id=sid, step='excluded', detail=EXCLUDE[sid])); continue
    x = X[(X.study_id == sid) & X.rate.notna() & (X.a >= 50)].copy()
    if x.empty: log.append(dict(study_id=sid, step='no numeric age-specific rates from 50 years', detail='')); continue
    # 2. summary rows
    keep = []
    for (per, ar, sx), gq in x.groupby(['data_years', 'area', 'sex'], dropna=False):
        for i, r in gq.iterrows():
            inner = gq[(gq.index != i) & (gq.a >= r.a) & (gq.e_eff <= r.e_eff) & ((gq.a > r.a) | (gq.e_eff < r.e_eff))]
            if len(inner): log.append(dict(study_id=sid, step='summary row dropped', detail=f'{per} {sx} {int(r.a)}-{"" if pd.isna(r.e) else int(r.e)}'))
            else: keep.append(i)
    x = x.loc[keep]
    # 3. period
    per_ok = [p for p in x.data_years.unique() if not re.search(r'covid|pandemic', str(p), re.I) and (x[(x.data_years == p) & (x.a >= 65)].shape[0] > 0)]
    if not per_ok: log.append(dict(study_id=sid, step='no period with bands from 65 years', detail='')); continue
    per = max(per_ok, key=lambda p: (years_of(p)[1] or 0, x[x.data_years == p].shape[0]))
    x = x[x.data_years == per]
    # 4. sex: sex-specific rows when both sexes have at least two age bands; otherwise prefer both sexes combined if available
    nb = x[x.sex.isin(['Female', 'Male'])].groupby('sex').a.nunique()
    x = x[x.sex.isin(['Female', 'Male'])] if len(nb) == 2 and nb.min() >= 2 else x[x.sex == 'Both'] if (x.sex == 'Both').any() else x[x.sex.isin(['Female', 'Male'])]
    # 5. areas
    if x.area.nunique() > 1:
        def comb(gq):
            if gq.cases.notna().all() and gq.popn.notna().all() and gq.popn.sum() > 0:
                return pd.Series(dict(rate=1e5 * gq.cases.sum() / gq.popn.sum(), cases=gq.cases.sum(), popn=gq.popn.sum()))
            return pd.Series(dict(rate=gq.rate.mean(), cases=gq.cases.sum(min_count=len(gq)), popn=np.nan))
        x = x.groupby(['sex', 'a', 'e_eff'], dropna=False).apply(comb, include_groups=False).reset_index()
        log.append(dict(study_id=sid, step='areas combined', detail=str(sorted(X[(X.study_id == sid) & (X.data_years == per)].subpopulation.dropna().unique()))))
    # 6. annualise
    f_ann = ANNUAL.get(sid, (1.0, ''))[0]; x = x.assign(rate=x.rate * f_ann)
    if f_ann != 1: log.append(dict(study_id=sid, step='annualised', detail=ANNUAL[sid][1]))
    loc = iso2gbd.get(str(s.iso3).upper()); assert loc, (sid, s.iso3)
    y0, y1 = years_of(per)
    if y0 is None: y0, y1 = years_of(s.data_years)
    gy = [y for y in range(y0, y1 + 1) if 2010 <= y <= 2023] or ([2010] if y1 < 2010 else [2023])
    g = w[(w.location_name == loc) & w.year.isin(gy)].groupby(['sex_name', 'a0'])[['Number', 'pop']].sum().reset_index(); g[['Number', 'pop']] /= len(gy)
    if (x.sex == 'Both').all():
        g = g.groupby('a0')[['Number', 'pop']].sum().reset_index().assign(sex_name='Both')
    for r in x.itertuples():
        gg = g[g.sex_name == r.sex].copy()
        hi_ = np.where(gg.a0 >= 95, 104, gg.a0 + 4)
        ov = np.clip(np.minimum(r.e_eff, hi_) - np.maximum(r.a, gg.a0) + 1, 0, None) / (hi_ - gg.a0 + 1)
        if ov.sum() == 0: continue
        n_g, p_g = float((ov * gg.Number).sum()), float((ov * gg['pop']).sum())
        cells.append(dict(study_id=sid, location=loc, period=per, sex=r.sex, age_start=int(r.a), age_end=(None if r.e_eff >= 104 else int(r.e_eff)), study_rate=r.rate,
                          gbd_rate=1e5 * n_g / p_g, gbd_events=n_g, gbd_pop=p_g, study_events_on_gbd_pop=r.rate / 1e5 * p_g, study_cases=r.cases * CASE_YEARS.get(sid, 1) if pd.notna(r.cases) else np.nan))
    c = pd.DataFrame([q for q in cells if q['study_id'] == sid])
    starts = sorted(c.age_start.unique()); lowstart = max([a_ for a_ in starts if a_ <= 65], default=min(starts))   # latest start <=65, or earliest available start
    c65 = c[c.age_start >= lowstart]
    cov = set()
    for q in c65.itertuples(): cov |= set(range(int(q.age_start), int(q.age_end if q.age_end is not None and not pd.isna(q.age_end) else 104) + 1))
    complete = set(range(lowstart, 90)) <= cov and lowstart <= 65
    o, e_ = c65.gbd_events.sum(), c65.study_events_on_gbd_pop.sum()
    ncas = c65.study_cases.sum() if c65.study_cases.notna().all() and len(c65) else np.nan
    lo = hi = np.nan
    if pd.notna(ncas) and ncas > 0:
        lo, hi = (o / e_) / (chi2.ppf(.975, 2 * ncas + 2) / (2 * ncas)), (o / e_) / (chi2.ppf(.025, 2 * ncas) / (2 * ncas))
    rec = dict(study_id=sid, location=loc, iso3=s.iso3, setting_short=getattr(s, 'setting_short', ''), period=per, data_years=(f'{y0}-{y1}' if y1 and y1 > y0 else str(y0)),
               gbd_years=(f'{min(gy)}-{max(gy)}' if len(gy) > 1 else str(gy[0])), sexes=','.join(sorted(c.sex.unique())), ages_primary=f'{lowstart}+', bands_primary=int(len(c65.age_start.unique())),
               ratio_65plus=o / e_, lo_65plus=lo, hi_65plus=hi, cases_65plus=ncas, age_coverage_65_89=complete,
               study_rate_65plus_std=1e5 * e_ / c65.gbd_pop.sum(), gbd_rate_65plus=1e5 * o / c65.gbd_pop.sum(),
               ratio_50plus=c.gbd_events.sum() / c.study_events_on_gbd_pop.sum(), overall_risk_of_bias=getattr(s, 'overall_risk_of_bias', ''),
               ascertainment=getattr(s, 'ascertainment_sources', ''), flag=('' if complete else 'incomplete age coverage at 65-89 years') + ('' if len(c65.age_start.unique()) > 1 else '; single age band'))
    for sx in ('Female', 'Male'):
        dd = c65[c65.sex == sx]
        if len(dd): rec[f'ratio_65plus_{sx.lower()}'] = dd.gbd_events.sum() / dd.study_events_on_gbd_pop.sum()
    rows.append(rec)
R = pd.DataFrame(rows); C = pd.DataFrame(cells); L = pd.DataFrame(log)
R.to_csv(HERE / 'results/lmic_studies_vs_gbd.csv', index=False); C.to_csv(HERE / 'results/lmic_studies_cells.csv', index=False); L.to_csv(HERE / 'results/lmic_selection_log.csv', index=False)
R['primary'] = R.age_coverage_65_89 & (R.bands_primary > 1) & ~R.overall_risk_of_bias.astype(str).str.lower().str.startswith('high') & ~R.study_id.isin(NATIONAL)
R['use'] = np.where(R.primary, 'primary', np.where(R.study_id.isin(NATIONAL), R.study_id.map(NATIONAL),
                    np.where(R.overall_risk_of_bias.astype(str).str.lower().str.startswith('high'), 'high risk of bias', R.flag.str.strip('; '))))
R.to_csv(HERE / 'results/lmic_studies_vs_gbd.csv', index=False)
P = R[R.primary]
def dl(y, s_):
    wv = 1 / s_ ** 2; ybar = np.sum(wv * y) / wv.sum(); qq = np.sum(wv * (y - ybar) ** 2); df = len(y) - 1
    tau2 = max(0.0, (qq - df) / (wv.sum() - (wv ** 2).sum() / wv.sum())) if df > 0 else 0.0
    ws = 1 / (s_ ** 2 + tau2); m = np.sum(ws * y) / ws.sum(); sm = np.sqrt(1 / ws.sum())
    return dict(pooled=float(np.exp(m)), lo=float(np.exp(m - 1.96 * sm)), hi=float(np.exp(m + 1.96 * sm)), tau2=float(tau2), I2=float(max(0, (qq - df) / qq)) if qq > 0 else 0.0, k=int(len(y)))
ok = P.cases_65plus.notna() & (P.cases_65plus > 0)
res = dict(studies=int(len(P)), countries=int(P.location.nunique()), studies_listed=int(len(R)), studies_flagged=int((~R.age_coverage_65_89).sum()),
           median_ratio_65plus_all_studies=float(P.ratio_65plus.median()), iqr_65plus=[float(P.ratio_65plus.quantile(.25)), float(P.ratio_65plus.quantile(.75))],
           range_65plus=[float(P.ratio_65plus.min()), float(P.ratio_65plus.max())], studies_above_1=int((P.ratio_65plus > 1).sum()),
           random_effects_65plus=dl(np.log(P[ok].ratio_65plus.values), 1 / np.sqrt(P[ok].cases_65plus.values)) if ok.sum() >= 3 else None,
           country_median_ratio_65plus=P.groupby('location').ratio_65plus.median().to_dict(),
           median_ratio_65plus_country_level=float(P.groupby('location').ratio_65plus.median().median()),
           studies_from_2010=dict(n=int((P.data_years.str[:4].astype(int) >= 2010).sum()), median=float(P[P.data_years.str[:4].astype(int) >= 2010].ratio_65plus.median())))
cmed = P.groupby('location').ratio_65plus.median()
res['country_level'] = dict(countries=int(cmed.size), median=float(cmed.median()), q1=float(cmed.quantile(.25)), q3=float(cmed.quantile(.75)), min=float(cmed.min()), max=float(cmed.max()))
res['within_20pct'] = int(((P.ratio_65plus >= 0.8) & (P.ratio_65plus <= 1.25)).sum()); res['below_1'] = int((P.ratio_65plus < 1).sum()); res['above_2'] = int((P.ratio_65plus > 2).sum())
res['all_listed'] = dict(studies=int(len(R)), median=float(R.ratio_65plus.median()), range=[float(R.ratio_65plus.min()), float(R.ratio_65plus.max())])
res['excluded_from_primary'] = {r.study_id: r.use for r in R[~R.primary].itertuples()}
res['not_computed'] = {q['study_id']: (q['step'] + (': ' + q['detail'] if q['detail'] else '')) for q in log if q['step'] in ('excluded', 'no numeric age-specific rates from 50 years', 'no period with bands from 65 years')}
res['excluded_after_review'] = {k: v for k, v in ADJUDICATED.items()}; res['included_studies'] = int(len(S)); res['included_countries'] = int(S.iso3.nunique())
res['computed'] = int(len(R))
old_ = P[P.data_years.str[:4].astype(int) < 2010]; res['studies_before_2010'] = dict(n=int(len(old_)), median=float(old_.ratio_65plus.median()))
from scipy.stats import spearmanr
_sp = spearmanr(P.study_rate_65plus_std, P.gbd_rate_65plus); res['spearman_study_vs_gbd_rate'] = dict(rho=float(_sp.statistic), p=float(_sp.pvalue), n=int(len(P)))
res['study_rate_range'] = [float(P.study_rate_65plus_std.min()), float(P.study_rate_65plus_std.max())]; res['gbd_rate_range'] = [float(P.gbd_rate_65plus.min()), float(P.gbd_rate_65plus.max())]
res['national_source_ratio'] = {r.study_id: float(r.ratio_65plus) for r in R[R.study_id.isin(NATIONAL)].itertuples()}
lowb = P[P.overall_risk_of_bias.astype(str).str.lower().str.startswith('low')]
res['low_risk_of_bias'] = dict(n=int(len(lowb)), median=float(lowb.ratio_65plus.median()) if len(lowb) else None)
(HERE / 'results/lmic_studies_vs_gbd.json').write_text(json.dumps(res, indent=1, default=float))
pd.set_option('display.width', 250)
print(R[['study_id', 'location', 'period', 'gbd_years', 'sexes', 'ratio_65plus', 'lo_65plus', 'hi_65plus', 'cases_65plus', 'age_coverage_65_89', 'overall_risk_of_bias']].round(2).to_string(index=False))
print(L.to_string(index=False)); print(json.dumps({k: v for k, v in res.items() if k != 'country_median_ratio_65plus'}, indent=1, default=float))
