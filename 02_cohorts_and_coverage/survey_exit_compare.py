"""Survivorship check with measured data: incident hip fracture among survivors (core interviews) and decedents (exit interviews,
proxy report of a hip fracture between the last core interview and death), HRS and KLoSA, intervals with mid-point >= 2010, vs GBD 2023.
Person-cluster bootstrap (survey_lib.oe); a person's survivor and decedent intervals share one cluster. The survivor-to-cohort factor
(cohort O/E / survivor O/E) is applied to ELSA and SHARE, which have no exit hip item, as an empirical correction."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survey_lib import *
rows, fac = [], {}
for s in ('hrs', 'klosa'):
    S = load(s); S = S[S.year_mid >= 2010]
    D = load(f'{s}_exit'); D = D[D.year_mid >= 2010]
    C = pd.concat([S, D], ignore_index=True)
    for lab, X in [('survivors', S), ('decedents', D), ('cohort', C)]:
        for band in ['all', '65-74', '75-84', '85+']:
            Z = X if band == 'all' else X[X.band == band]
            r = oe(Z, 'Eg')
            rows.append(dict(survey=s.upper() if s == 'hrs' else 'KLoSA', group=lab, band=band, events=int(Z.event.sum()), py=round(Z.pt.sum()),
                             persons=Z.pid.nunique(), OE_gbd=r['OE'], lo=r['lo'], hi=r['hi']))
R = pd.DataFrame(rows); R['gbd_over_survey'] = 1 / R.OE_gbd
R.to_csv(HERE / 'results/survey_survivors_decedents_vs_gbd.csv', index=False)
a = R[R.band == 'all'].set_index(['survey', 'group'])
summ = {}
for s in ('HRS', 'KLoSA'):
    summ[s] = dict(decedent_event_share=float(a.loc[(s, 'decedents'), 'events'] / a.loc[(s, 'cohort'), 'events']),
                   decedent_py_share=float(a.loc[(s, 'decedents'), 'py'] / a.loc[(s, 'cohort'), 'py']),
                   factor=float(a.loc[(s, 'cohort'), 'OE_gbd'] / a.loc[(s, 'survivors'), 'OE_gbd']),
                   cohort_gbd_over_survey=float(1 / a.loc[(s, 'cohort'), 'OE_gbd']),
                   cohort_lo=float(1 / a.loc[(s, 'cohort'), 'hi']), cohort_hi=float(1 / a.loc[(s, 'cohort'), 'lo']))
# sensitivity: decedents without a usable exit interview assumed to have the same fracture rate as those with one
for s_, f_ in (('HRS', 'hrs'), ('KLoSA', 'klosa')):
    au = pd.read_csv(HERE / f'results/{f_}_exit_audit.csv').dropna(subset=['deaths_65_after_core'])
    cov = au.deaths_with_exit_interval.sum() / au.deaths_65_after_core.sum()
    Sx = load(f_); Sx = Sx[Sx.year_mid >= 2010]; Dx = load(f'{f_}_exit'); Dx = Dx[Dx.year_mid >= 2010].dropna(subset=['Eg'])
    o = Sx.event.sum() + Dx.event.sum() / cov; e = Sx.Eg.sum() + Dx.Eg.sum() / cov
    summ[s_].update(exit_coverage_of_deaths=float(cov), cohort_gbd_over_survey_coverage_adjusted=float(e / o))
    # sensitivity: proxies report only half of decedents' hip fractures (decedent events doubled)
    o2 = Sx.dropna(subset=['Eg']).event.sum() + 2 * Dx.event.sum(); e2 = Sx.Eg.sum() + Dx.Eg.sum()
    summ[s_].update(cohort_gbd_over_survey_if_proxy_half=float(e2 / o2))
V = pd.read_csv(HERE / 'results/survey_vs_gbd_hospital.csv').set_index('survey')
fmin, fmax = min(v['factor'] for v in summ.values()), max(v['factor'] for v in summ.values())
for s in ('ELSA', 'SHARE'):
    oe0 = V.loc[s, 'OE_gbd_2010on']
    hz = V.loc[s, 'OE_hosp_2010on']
    summ[s] = dict(survivor_gbd_over_survey=float(1 / oe0), corrected_gbd_over_survey_lo=float(1 / (oe0 * fmax)), corrected_gbd_over_survey_hi=float(1 / (oe0 * fmin)),
                   survivor_over_hospital=float(hz), corrected_over_hospital_lo=float(hz * fmin), corrected_over_hospital_hi=float(hz * fmax))
# pooled four-cohort estimate, intervals from 2010: HRS and KLoSA survivors + decedents; ELSA and SHARE survivors x the larger measured
# factor. Persons resampled within each survey (1,000 draws); uncertainty in the factor itself is not propagated.
def person_sums(X, w=1.0):
    a = X.dropna(subset=['Eg']).groupby('pid').agg(o=('event', 'sum'), e=('Eg', 'sum'))
    return w * a.o.values, a.e.values
parts, ctry = [], set()
for s_ in ('hrs', 'klosa'):
    Sx = load(s_); Dx = load(f'{s_}_exit'); Xx = pd.concat([Sx[Sx.year_mid >= 2010], Dx[Dx.year_mid >= 2010]])
    parts.append(person_sums(Xx)); ctry |= set(Xx.dropna(subset=['Eg']).country)
for s_ in ('elsa', 'share'):
    Sx = load(s_); Xx = Sx[Sx.year_mid >= 2010]; parts.append(person_sums(Xx, fmax)); ctry |= set(Xx.dropna(subset=['Eg']).country)
Ot = sum(p_[0].sum() for p_ in parts); Et = sum(p_[1].sum() for p_ in parts)
rg = np.random.default_rng(20261124); bs = []
for _ in range(1000):
    o_ = e_ = 0.0
    for po, pe in parts:
        i_ = rg.integers(0, len(po), len(po)); o_ += po[i_].sum(); e_ += pe[i_].sum()
    bs.append(e_ / o_)
summ['pooled_4_cohorts'] = dict(gbd_over_survey=float(Et / Ot), lo=float(np.quantile(bs, .025)), hi=float(np.quantile(bs, .975)),
                                persons=int(sum(len(p_[0]) for p_ in parts)), countries=len(ctry), factor_used=float(fmax))
json.dump(summ, open(HERE / 'results/survey_survivorship_measured.json', 'w'), indent=1)
pd.set_option('display.width', 200)
print(R.round(3).to_string(index=False)); print(json.dumps(summ, indent=1))

# ---- trend for available intervals with midpoints in 2010-2023: survivors only vs survivors + decedents, same Poisson GLM as survey_compare.py (offset person-years x 2015-19 GBD
# cell rate; slope vs GBD year-specific rates gives the survey-minus-GBD difference); cluster-robust by person
import statsmodels.api as sm
ref = g[g.year.between(2015, 2019)].groupby(['country', 'sex', 'a5']).g_rate.mean().rename('g_ref').reset_index()
pct = lambda b: 100 * (np.exp(b / 10) - 1)
tr = []
for s, lab in (('hrs', 'HRS'), ('klosa', 'KLoSA')):
    S = load(s); S = S[S.year_mid.between(2010, 2023)]; D = load(f'{s}_exit'); D = D[D.year_mid.between(2010, 2023)]
    for grp, X in (('survivors', S), ('cohort', pd.concat([S, D], ignore_index=True))):
        X = X.dropna(subset=['Eg']).merge(ref, on=['country', 'sex', 'a5'], how='left')
        t = (X.year_mid - 2015) / 10; Xm = pd.DataFrame({'const': 1.0, 't': t})
        cl = {'groups': pd.factorize(X.pid)[0]}
        fa = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit(cov_type='cluster', cov_kwds=cl)
        fb = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X.Eg)).fit(cov_type='cluster', cov_kwds=cl)
        gb = sm.GLM(X.Eg, Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit().params.t   # expected-event weighted
        tr.append(dict(survey=lab, group=grp, events=int(X.event.sum()), survey_trend_pct_yr=pct(fa.params.t), lo=pct(fa.conf_int().loc['t', 0]),
                       hi=pct(fa.conf_int().loc['t', 1]), gbd_trend_pct_yr=pct(gb), survey_minus_gbd_pct_yr=pct(fb.params.t),
                       d_lo=pct(fb.conf_int().loc['t', 0]), d_hi=pct(fb.conf_int().loc['t', 1])))
T = pd.DataFrame(tr); T.to_csv(HERE / 'results/survey_cohort_trend_vs_gbd.csv', index=False)
print(T.round(2).to_string(index=False))
