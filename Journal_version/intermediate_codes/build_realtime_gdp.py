"""Real-time GDP data set: one data vintage per QR forecast origin.

Origins t = 2004Q1 ... 2025Q4 (same origins as the first-release and latest runs).
Publication lag assumed: 45 days after the end of the reference period.

At origin t (QR dating: the model at t uses GDP up to t-1 and monthly GDP
for months 1-2 of t):
  information date D = last day of month 2 of t + 45 days
  quarterly GDP : latest ABMI vintage published in a month before D's month,
                  kept up to quarter t-1;   g4rgdp = (L_q / L_q-4 - 1) * 100
  monthly GDP   : from 2018Q2 (ONS vintages start in July 2018): the release
                  that first contains month 2 of t, with its
                  whole revised history; growth for quarter p =
                  mean(m1, m2 of p) / mean(m1, m2, m3 of p-4) - 1, stored in
                  mgdp_yoy dating (value for p sits in row p-1), in percent.
                  Before 2018Q2 (no monthly vintages exist): the first-estimate
                  series mgdp_fe (sheet in GaRDataRaw_quarterly_BIS_march.xlsx)
                  up to t-1, i.e. first estimates, not revised.
                  Before 1998 (no monthly data): fitted values from an OLS of
                  that growth on g4rgdp over 1998q1..t-1, within the vintage.
Inputs : Data/gdpinchainedvolumemeasuresrealtimedatabaseabmi.xlsx
         Data/ecy2_vintages/*.csv|*.xls
Output : Data/GaRDataRT_gdp.xlsx (read by functions/load_realtime_gdp.m in MAIN_gdp / BVAR_gdp)
Rows = reference quarters 1970q1..2025q4 (as GaRDataRaw_quarterly_BIS_march.xlsx),
columns = origins. Dates are MATLAB datenums of quarter ends.
"""
import csv, glob, os, re, calendar
from datetime import date, timedelta
import numpy as np, pandas as pd, openpyxl

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'Data')
MON = 'JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()

# ── ABMI quarterly vintages: {(pub_year, pub_month): {(y, q): level}} ─────
abmi = {}
wb = openpyxl.load_workbook(os.path.join(data, 'gdpinchainedvolumemeasuresrealtimedatabaseabmi.xlsx'),
                            read_only=True, data_only=True)
for sh in ['1961 - 1982', '1983 - 2003', '2004 - 2017', '2018 - ']:
    rows = list(wb[sh].iter_rows(values_only=True))
    hi = [i for i, r in enumerate(rows) if r[0] and str(r[0]).startswith('Publication')][0]
    for j, h in enumerate(rows[hi]):
        if j == 0 or h is None:
            continue
        m = re.match(r'\s*([A-Za-z]{3})[a-z]*\s*-\s*(\d{2})', str(h))
        assert m, ('cannot parse vintage label', h)
        yy = int(m.group(2)); py = 1900 + yy if yy > 50 else 2000 + yy
        key = (py, MON.index(m.group(1).upper()) + 1)
        lev = {}
        for r in rows[hi + 1:]:
            if r[0] and re.fullmatch(r'Q[1-4] \d{4}', str(r[0]).strip()) and j < len(r) \
                    and isinstance(r[j], (int, float)):
                q, y = str(r[0]).strip().split()
                lev[(int(y), int(q[1]))] = float(r[j])
        if lev:
            abmi[key] = (str(h).replace('\n', ' ').strip(), lev)   # later sheets overwrite duplicates

# ── ECY2 monthly vintages: {(y, m) of last month: (release date, {(y, m): level})} ─
def read_rows(f):
    if f.lower().endswith('.xls'):
        return pd.read_excel(f, header=None, dtype=str).fillna('').values.tolist()
    with open(f, newline='', encoding='utf-8-sig') as fh:
        return list(csv.reader(fh))
ecy2 = {}
for f in glob.glob(os.path.join(data, 'ecy2_vintages', '*.csv')) + glob.glob(os.path.join(data, 'ecy2_vintages', '*.xls')):
    rel, lev = None, {}
    for row in read_rows(f):
        if not row:
            continue
        if row[0] == 'Release date':
            rel = row[1]
        m = re.fullmatch(r'(\d{4}) ([A-Z]{3})', str(row[0]).strip())
        if m and str(row[1]).strip():
            lev[(int(m.group(1)), MON.index(m.group(2)) + 1)] = float(row[1])
    last = max(lev)
    if last in ecy2:
        assert ecy2[last][0] == rel, ('two different releases end in', last)
        continue
    ecy2[last] = (rel, lev)

def qend(y, q):
    return date(y, 3 * q, calendar.monthrange(y, 3 * q)[1])
def datenum(d):
    return d.toordinal() + 366
def qshift(y, q, k):
    n = y * 4 + q - 1 + k
    return n // 4, n % 4 + 1

ref = [(y, q) for y in range(1970, 2026) for q in range(1, 5)]          # 224 rows
rix = {k: i for i, k in enumerate(ref)}
origins = [(y, q) for y in range(2004, 2026) for q in range(1, 5)]
FIRST_ECY2 = (2018, 2)                     # first origin with an ONS monthly vintage
# first-estimate monthly series (mgdp_yoy dating: the value in row r is growth of quarter r+1)
fe = pd.read_excel(os.path.join(here, '..', 'GaRDataRaw_quarterly_BIS_march.xlsx'), sheet_name='mgdp_fe')
fe = {tuple(int(v) for v in str(k).split('q')): float(x) for k, x in zip(fe.iloc[:, 0], fe['UK']) if x < 1e8}
G = np.full((len(ref), len(origins)), np.nan)
M = np.full((len(ref), len(origins)), np.nan)
info = []
for j, (y, q) in enumerate(origins):
    m2 = 3 * q - 1
    D = date(y, m2, calendar.monthrange(y, m2)[1]) + timedelta(days=45)
    # quarterly GDP vintage
    keys = [k for k in abmi if k < (D.year, D.month)]
    vkey = max(keys); vlab, L = abmi[vkey]
    tm1 = qshift(y, q, -1)
    assert tm1 in L, ('vintage', vlab, 'lacks', tm1)
    for (ry, rq) in ref:
        if (ry, rq) > tm1:
            break
        p4 = qshift(ry, rq, -4)
        if (ry, rq) in L and p4 in L:
            G[rix[(ry, rq)], j] = (L[(ry, rq)] / L[p4] - 1) * 100
    g = {}
    if (y, q) < FIRST_ECY2:                  # no monthly vintages: first estimates up to t-1 (row), i.e. quarter t
        rel = 'first estimates (mgdp_fe), no ONS vintage'
        for (py, pq) in ref + [(y, q)]:
            r = qshift(py, pq, -1)
            if (py, pq) >= (1998, 1) and r in fe:
                g[(py, pq)] = fe[r]
            if (py, pq) == (y, q):
                break
        Mv = None
    else:                                    # monthly GDP vintage: first release containing month 2 of t
        rel, Mv = ecy2[(y, m2)]
    for (py, pq) in ([] if Mv is None else ref + [(y, q)]):
        k1 = 3 * pq - 2
        try:
            g[(py, pq)] = ((Mv[(py, k1)] + Mv[(py, k1 + 1)]) / 2) / \
                          ((Mv[(py - 1, k1)] + Mv[(py - 1, k1 + 1)] + Mv[(py - 1, k1 + 2)]) / 3) * 100 - 100
        except KeyError:
            pass
        if (py, pq) == (y, q):
            break
    # splice before 1998 on this vintage's g4rgdp
    ov = [p for p in g if p <= tm1 and not np.isnan(G[rix[p], j])]
    xs = np.array([G[rix[p], j] for p in ov]); ys = np.array([g[p] for p in ov])
    b = np.linalg.lstsq(np.column_stack([np.ones(len(xs)), xs]), ys, rcond=None)[0]
    r2 = 1 - ((ys - b[0] - b[1] * xs) ** 2).sum() / ((ys - ys.mean()) ** 2).sum()
    for (py, pq) in ref:
        if (py, pq) > (y, q):
            break
        row = qshift(py, pq, -1)                      # mgdp_yoy dating: p sits in row p-1
        if row not in rix:
            continue
        if (py, pq) in g:
            M[rix[row], j] = g[(py, pq)]
        elif (py, pq) < (1998, 1) and not np.isnan(G[rix[(py, pq)], j]):
            M[rix[row], j] = b[0] + b[1] * G[rix[(py, pq)], j]
    info.append(['%dq%d' % (y, q), D.isoformat(), vlab, rel, b[0], b[1], r2])

cols = [i[0] for i in info]
with pd.ExcelWriter(os.path.join(data, 'GaRDataRT_gdp.xlsx')) as xw:
    pd.DataFrame([['quarter = reference period (rows), origin = forecast origin (columns); NaN = not yet published at that origin'],
                  ['g4rgdp_rt: y-o-y GDP growth, % (simple), as published at each origin; mgdp_rt: monthly GDP growth in mgdp_yoy dating, %'],
                  ['Built by intermediate_codes/build_realtime_gdp.py; 45-day publication lag assumed']]).to_excel(xw, sheet_name='read_me', header=False, index=False)
    pd.DataFrame(G, index=['%dq%d' % k for k in ref], columns=cols).to_excel(xw, sheet_name='g4rgdp_rt', index_label='quarter')
    pd.DataFrame(M, index=['%dq%d' % k for k in ref], columns=cols).to_excel(xw, sheet_name='mgdp_rt', index_label='quarter')
    pd.DataFrame(info, columns=['origin', 'information_date', 'abmi_vintage', 'ecy2_release',
                                'splice_intercept', 'splice_slope', 'splice_R2']).to_excel(xw, sheet_name='vintages', index=False)
print(len(origins), 'origins', cols[0], '-', cols[-1])
