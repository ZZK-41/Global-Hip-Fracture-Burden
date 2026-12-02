"""Stage 3 evidence update, using the GBD 2023 extract (derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz).
(1) Eurostat S72 ratio with GBD 'Fracture of hip' + 'Fracture of femur, other than femoral neck' (the exact S72 counterpart); Stage 1 rules.
(2) National hip-fracture audits: England NHFD (60+), Scotland SHFA (50+), Ireland IHFD (60+), Denmark DMHFR (65+, surgically treated).
(3) England HES finished admission episodes, 65+, S72.0-S72.2, financial year 2023/24 (bounds as published in the handoff).
(4) EU27+2 (EU27, UK, Switzerland), ages 50+, 2019: GBD 2023 vs SCOPE 2021 (Kanis et al., Arch Osteoporos 2021;16:82, Table 6: 826,708).
(5) ELSA covers England only: GBD England rates instead of United Kingdom; four-cohort pooled estimate recomputed the Stage 2 way.
(6) GBD 2023 world figures: sums over the 203 countries and territories of this study (country extract H1, ages 50+, location_id 8
excluded; the GBD 'Global' aggregate includes location_id 8 and is not used); decomposition of the change in the 65+ count into population
(each country's age-sex rates of the first year applied to its population of the second year) and within-country rate change; and each
country's GBD 2010-2019 trend in the age-standardised 65+ rate (own pooled 2010-19 population as standard, log-linear)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
HERE = paths.STAGE3; ROOT = paths.CODE
P1 = paths.STAGE1_IN; P2 = paths.STAGE2_IN
W3 = (paths.NATIONAL / 'hip_external')
OUT = HERE / 'results'
G = pd.read_csv(HERE / 'derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz')
G = G[G.sex_name.isin(['Female', 'Male'])].copy()
G['a0'] = pd.to_numeric(G.age_name.str[:2], errors='coerce').fillna(-1).astype(int)   # 'All ages' -> -1
HIP, OTH = 'Fracture of hip', 'Fracture of femur, other than femoral neck'
res = {}
def gsum(loc, years, amin, rei=HIP, col='val'):
    x = G[(G.location_name == loc) & G.year.isin(list(years)) & (G.a0 >= amin) & (G.rei_name == rei) & (G.metric_name == 'Number')]
    return float(x[col].sum())

# ---- (1) S72-matched Eurostat ratio
p = pd.read_csv(P1 / 'derived/panel_eurostat_gbd2023.csv')
q = p[p.year.between(2015, 2019) & p.gbd_inc.notna()].copy()
q = q[(q.groupby(['country', 'year']).age_start.transform('size') == 14) & (q.groupby(['country', 'year']).discharges_S72.transform('min') > 0)]
o = G[(G.rei_name == OTH) & (G.metric_name == 'Number') & (G.a0 >= 65)].rename(columns={'location_name': 'country', 'sex_name': 'sex', 'a0': 'age_start', 'val': 'gbd_other'})
q = q.merge(o[['country', 'year', 'sex', 'age_start', 'gbd_other']], on=['country', 'year', 'sex', 'age_start'], how='left', validate='one_to_one')
assert q.gbd_other.notna().all()
c = q.groupby('country').agg(obs=('discharges_S72', 'sum'), gbd_hip=('gbd_inc', 'sum'), gbd_other=('gbd_other', 'sum'), years=('year', 'nunique'))
c = c[c.obs / c.years >= 500]
c['ratio_hip_only'] = c.gbd_hip / c.obs; c['ratio_s72_matched'] = (c.gbd_hip + c.gbd_other) / c.obs; c['other_share_of_gbd_femur'] = c.gbd_other / (c.gbd_hip + c.gbd_other)
A1 = pd.read_csv(P1 / 'results/A_country_level.csv').set_index('country').ratio
assert len(c) == 29 and np.allclose(c.ratio_hip_only.sort_index(), A1.sort_index()), 'Phase 1 hip-only ratio not reproduced'
c.to_csv(OUT / 'eurostat_s72_matched_by_country.csv')
qa = q[q.country.isin(c.index)].assign(band=lambda d: d.age_start.clip(upper=90)).groupby(['sex', 'band'])[['discharges_S72', 'gbd_inc', 'gbd_other']].sum()
qa['ratio_s72_matched'] = (qa.gbd_inc + qa.gbd_other) / qa.discharges_S72; qa['ratio_hip_only'] = qa.gbd_inc / qa.discharges_S72
qa.to_csv(OUT / 'eurostat_s72_matched_by_age.csv')   # 29 countries pooled, 2015-19; band 90 = 90+
res['eurostat_s72_matched_by_age'] = dict(cells=int(len(qa)), min=float(qa.ratio_s72_matched.min()), max=float(qa.ratio_s72_matched.max()))
qq = lambda s: [float(s.median()), float(s.quantile(.25)), float(s.quantile(.75))]
res['eurostat_s72_matched'] = dict(countries=int(len(c)), hip_only_median_iqr=qq(c.ratio_hip_only), matched_median_iqr=qq(c.ratio_s72_matched),
                                   matched_min=[c.ratio_s72_matched.idxmin(), float(c.ratio_s72_matched.min())],
                                   other_share_median=float(c.other_share_of_gbd_femur.median()))

# ---- (2)-(3) audits and HES
rows = []
def audit(source, loc, year, amin, obs, note, obs_hi=None):
    v, lo = gsum(loc, [year], amin), gsum(loc, [year], amin, col='lower')
    rows.append(dict(source=source, location=loc, year=year, ages=f'{amin}+', observed=obs, observed_upper=obs_hi, gbd2023=v, gbd2023_lower_ui=lo,
                     ratio=v / obs, ratio_if_upper=(v / obs_hi if obs_hi else np.nan), lower_ui_ratio=lo / (obs_hi or obs), note=note))
n = pd.read_csv(W3 / 'nhfd_site_sums.csv'); n = n[n.nation_of_audit_site == 'England']
for r in n[n.admission_calendar_year.between(2019, 2023)].itertuples():
    audit('England NHFD (clinical audit)', 'England', r.admission_calendar_year, 60, r.publicly_counted_cases, f'{r.sites} sites; patients aged 60+')
# Scottish Hip Fracture Audit, Public Health Scotland official 2024 publication: 8,355 hip fracture episodes in 2023, 17 hospitals, ages 50+
audit('Scotland SHFA (clinical audit)', 'Scotland', 2023, 50, 8355, '17 hospitals, all health boards; incl. conservatively managed and deaths before admission')
ie = pd.read_csv(W3 / 'ireland_ihfd/report_totals.csv')
for r in ie[ie.year.between(2020, 2023)].itertuples():
    audit('Ireland IHFD (clinical audit)', 'Ireland', r.year, 60, r.audit_cases, '16 trauma hospitals; patients aged 60+')
dk = pd.read_csv(W3 / 'dk_surgical_registry_counts.csv')
for r in dk[dk.report_year.isin([2022, 2023])].itertuples():
    audit('Denmark DMHFR (clinical registry)', 'Denmark', r.report_year, 65, r.count_65_plus, f'surgically treated only; {r.period_start} to {r.period_end}')
hes = pd.read_csv(W3 / 'england_hes/actual_hes_by_diagnosis.csv'); h23 = hes[hes.fiscal_start == 2023]
audit('England HES (admissions)', 'England', 2023, 65, int(h23.fae_65plus_lower.sum()), 'first admission episodes, S72.0-S72.2, FY2023/24; lower and upper bounds',
      obs_hi=int(h23.fae_65plus_upper.sum()))
AU = pd.DataFrame(rows); AU.to_csv(OUT / 'audit_ratios.csv', index=False)
res['audits'] = {s: dict(years=[int(d.year.min()), int(d.year.max())], ratio_min=float(d.ratio.min()), ratio_max=float(d[['ratio']].max().iloc[0]),
                         lower_ui_ratio_min=float(d.lower_ui_ratio.min())) for s, d in AU.groupby('source')}
res['audits']['England HES (admissions)']['ratio_range_bounds'] = [float(AU.iloc[-1].ratio_if_upper), float(AU.iloc[-1].ratio)]

# ---- (4) SCOPE EU27+2
EU27 = ['Austria', 'Belgium', 'Bulgaria', 'Croatia', 'Cyprus', 'Czechia', 'Denmark', 'Estonia', 'Finland', 'France', 'Germany', 'Greece', 'Hungary', 'Ireland',
        'Italy', 'Latvia', 'Lithuania', 'Luxembourg', 'Malta', 'Netherlands', 'Poland', 'Portugal', 'Romania', 'Slovakia', 'Slovenia', 'Spain', 'Sweden']
E2 = EU27 + ['United Kingdom', 'Switzerland']
gv = sum(gsum(x, [2019], 50) for x in E2); gl = sum(gsum(x, [2019], 50, col='lower') for x in E2); gu = sum(gsum(x, [2019], 50, col='upper') for x in E2)
res['scope_eu27_2_2019_50plus'] = dict(gbd2023=gv, gbd2023_lower_ui_sum=gl, gbd2023_upper_ui_sum=gu, scope2021=826708, ratio=gv / 826708, lower_ui_ratio=gl / 826708,
                                       source='Kanis JA et al. SCOPE 2021. Arch Osteoporos 2021;16:82, Table 6 (women 603,967, men 222,741)')

# ---- (5) ELSA with GBD England rates; pooled four cohorts
sys.path.insert(0, str(paths.CODE / '02_cohorts_and_coverage'))   # survey_lib (reads stage 2 person-level files)
import survey_lib as sl
SM = json.load(open(P2 / 'results/survey_survivorship_measured.json')); fmax = max(SM['HRS']['factor'], SM['KLoSA']['factor']); fmin = min(SM['HRS']['factor'], SM['KLoSA']['factor'])
er = G[(G.location_name == 'England') & (G.rei_name == HIP) & (G.metric_name == 'Rate') & (G.a0 >= 65)]
er = er.rename(columns={'year': 'gy', 'sex_name': 'sex', 'a0': 'a5'}).assign(g_eng=lambda d: d.val / 1e5)[['gy', 'sex', 'a5', 'g_eng']]
el = sl.load('elsa'); el = el[el.year_mid >= 2010].merge(er, on=['gy', 'sex', 'a5'], how='left'); el['Eg_eng'] = el.pt * el.g_eng
assert el.g_eng.notna().all()
a_uk, a_en = sl.oe(el, 'Eg'), sl.oe(el, 'Eg_eng')
res['elsa'] = dict(survivor_gbd_over_survey_uk=1 / a_uk['OE'], survivor_gbd_over_survey_england=1 / a_en['OE'],
                   corrected_england=[1 / (a_en['OE'] * fmax), 1 / (a_en['OE'] * fmin)], corrected_england_ci_at_fmax=[1 / (a_en['hi'] * fmax), 1 / (a_en['lo'] * fmax)],
                   corrected_uk_phase2=SM['ELSA']['corrected_gbd_over_survey_lo'], england_over_uk_expected=float(el.Eg_eng.sum() / el.Eg.sum()))
def person_sums(X, ecol, w=1.0):
    a = X.dropna(subset=[ecol]).groupby('pid').agg(o=('event', 'sum'), e=(ecol, 'sum')); return w * a.o.values, a.e.values
def pooled(elsa_col):
    parts = []
    for s_ in ('hrs', 'klosa'):
        S_, D_ = sl.load(s_), sl.load(f'{s_}_exit'); parts.append(person_sums(pd.concat([S_[S_.year_mid >= 2010], D_[D_.year_mid >= 2010]]), 'Eg'))
    parts.append(person_sums(el, elsa_col, fmax))
    sh = sl.load('share'); parts.append(person_sums(sh[sh.year_mid >= 2010], 'Eg', fmax))
    Ot = sum(x[0].sum() for x in parts); Et = sum(x[1].sum() for x in parts)
    rg = np.random.default_rng(20261124); bs = []
    for _ in range(1000):
        o_ = e_ = 0.0
        for po, pe in parts:
            i_ = rg.integers(0, len(po), len(po)); o_ += po[i_].sum(); e_ += pe[i_].sum()
        bs.append(e_ / o_)
    return float(Et / Ot), float(np.quantile(bs, .025)), float(np.quantile(bs, .975))
uk = pooled('Eg'); assert abs(uk[0] - SM['pooled_4_cohorts']['gbd_over_survey']) < 1e-9, 'Phase 2 pooled estimate not reproduced'
# ELSA trend 2010-2018 with GBD England rates: same Poisson GLMs as Stage 2 survey_compare.py (cluster-robust by person)
import statsmodels.api as sm
def elsa_trend(ecol, rate_col):
    X = el[el.year_mid.between(2010, 2023)].dropna(subset=[ecol]).copy()
    gref = (er if rate_col == 'g_eng' else sl.g[sl.g.country == 'United Kingdom'].rename(columns={'year': 'gy', 'g_rate': 'g_eng'}))
    gref = gref[gref.gy.between(2015, 2019)].groupby(['sex', 'a5']).g_eng.mean().rename('g_ref').reset_index()
    X = X.merge(gref, on=['sex', 'a5'], how='left'); t = (X.year_mid - 2015) / 10; Xm = pd.DataFrame({'const': 1.0, 't': t}); cl = {'groups': pd.factorize(X.pid)[0]}
    fa = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit(cov_type='cluster', cov_kwds=cl)
    fb = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X[ecol])).fit(cov_type='cluster', cov_kwds=cl)
    gb = sm.GLM(X[ecol], Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit().params.t
    pct = lambda b: float(100 * (np.exp(b / 10) - 1))
    return dict(events=int(X.event.sum()), survey_trend_pct_yr=pct(fa.params.t), lo=pct(fa.conf_int().loc['t', 0]), hi=pct(fa.conf_int().loc['t', 1]),
                gbd_trend_pct_yr=pct(gb), survey_minus_gbd_pct_yr=pct(fb.params.t), d_lo=pct(fb.conf_int().loc['t', 0]), d_hi=pct(fb.conf_int().loc['t', 1]))
res['elsa_trend'] = dict(england_rates=elsa_trend('Eg_eng', 'g_eng'), uk_rates=elsa_trend('Eg', 'g_uk'))
res['pooled_4_cohorts'] = dict(phase2_uk_rates=uk, england_rates=pooled('Eg_eng'))

# ---- (6) GBD world figures and decomposition, 203 countries and territories
h = pd.read_csv(paths.GBD_EXTRACT)
h = h[(h.cause_id == 687) & h.sex_name.isin(['Female', 'Male']) & (h.location_id != 8)]; assert h.location_id.nunique() == 203
h = h.pivot_table(index=['location_id', 'sex_name', 'age_name', 'year'], columns='metric_name', values='val').reset_index()
assert (h.Rate > 0).all(); h['pop'] = 1e5 * h.Number / h.Rate; h['a0'] = h.age_name.str[:2].astype(int)
x = h.groupby(['sex_name', 'a0', 'year'])[['Number', 'pop']].sum().reset_index(); x['Rate'] = 1e5 * x.Number / x['pop']
K = ['location_id', 'sex_name', 'a0']
def dec(y0, y1, amin):
    a = h[(h.year == y0) & (h.a0 >= amin)].set_index(K); b = h[(h.year == y1) & (h.a0 >= amin)].set_index(K)
    c0, c1 = a.Number.sum(), b.Number.sum(); cf = (a.Rate / 1e5 * b['pop']).sum()     # each country's y0 rates on its y1 population
    wa = x[(x.year == y0) & (x.a0 >= amin)].set_index(['sex_name', 'a0']); wb = x[(x.year == y1) & (x.a0 >= amin)].set_index(['sex_name', 'a0'])
    std = wa['pop'] / wa['pop'].sum()
    return dict(count_change_pct=100 * (c1 / c0 - 1), population_component_pct=100 * (cf / c0 - 1), within_country_rate_component_pct=100 * (c1 / cf - 1),
                world_age_std_rate_change_pct=100 * ((wb.Rate * std).sum() / (wa.Rate * std).sum() - 1))
tc = []
for loc, d in h[(h.a0 >= 65) & h.year.between(2010, 2019)].groupby('location_id'):
    std = d.groupby(['sex_name', 'a0'])['pop'].sum(); std = std / std.sum()
    asr = d.assign(wt=d.set_index(['sex_name', 'a0']).index.map(std)).groupby('year').apply(lambda q: (q.Rate * q.wt).sum(), include_groups=False)
    tc.append(dict(location_id=loc, trend_pct_yr=100 * (np.exp(np.polyfit(asr.index - 2015, np.log(asr.values), 1)[0]) - 1), n2019=float(d[d.year == 2019].Number.sum())))
tc = pd.DataFrame(tc); nm = pd.read_csv(paths.GBD_EXTRACT, usecols=['location_id', 'location_name']).drop_duplicates()
tc = tc.merge(nm, on='location_id', validate='one_to_one'); tc.to_csv(OUT / 'gbd2023_country_trend_65plus_2010_2019.csv', index=False)
c50 = {int(y): float(x[(x.year == y) & (x.a0 >= 50)].Number.sum()) for y in (2010, 2019, 2023)}
res['gbd_203'] = dict(decomposition_65plus_2010_2019=dec(2010, 2019, 65), decomposition_65plus_2019_2023=dec(2019, 2023, 65),
                      count_65plus={int(y): float(x[(x.year == y) & (x.a0 >= 65)].Number.sum()) for y in (2010, 2019, 2023)}, count_50plus=c50,
                      country_trend_2010_2019=dict(countries=int(len(tc)), rising=int((tc.trend_pct_yr > 0).sum()), median_pct_yr=float(tc.trend_pct_yr.median()),
                                                   share_of_2019_count_in_rising=float(tc[tc.trend_pct_yr > 0].n2019.sum() / tc.n2019.sum()),
                                                   examples={c: float(tc.set_index('location_name').trend_pct_yr[c]) for c in ('China', 'United States of America', 'Germany', 'United Kingdom', 'Japan', 'India')}))
(OUT / 'evidence_update.json').write_text(json.dumps(res, indent=1, ensure_ascii=False, default=float))
pd.set_option('display.width', 220)
print(c[['obs', 'ratio_hip_only', 'ratio_s72_matched', 'other_share_of_gbd_femur']].round(3).sort_values('ratio_s72_matched').to_string())
print(AU[['source', 'year', 'ages', 'observed', 'gbd2023', 'ratio', 'ratio_if_upper', 'lower_ui_ratio']].round(2).to_string(index=False))
print(json.dumps({k: v for k, v in res.items() if k != 'audits'}, indent=1, ensure_ascii=False, default=float))
