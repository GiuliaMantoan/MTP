"""First-release year-on-year GDP growth from the ONS ABMI real-time database.

For each reference quarter q, take the first vintage that contains both q and
q-4, and compute (L_q / L_{q-4} - 1) * 100 within that vintage. Output:
Data/gdp_first_release_yoy.csv (quarter, growth, vintage used). These values
were pasted into the UK column of sheet g4rgdp_first (1971q1 onwards) of
GaRDataRaw_quarterly_BIS_march.xlsx on 1 Dec 2026.
"""
import re
import openpyxl
import pandas as pd

SRC = 'Data/gdpinchainedvolumemeasuresrealtimedatabaseabmi.xlsx'
SHEETS = ['1961 - 1982', '1983 - 2003', '2004 - 2017', '2018 - ']


def prevq(q, k):
    y, n = int(q[:4]), int(q[-1])
    t = y * 4 + n - 1 - k
    return '%dq%d' % (t // 4, t % 4 + 1)


wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
vintages = []  # chronological: (header, {quarter: level})
for sh in SHEETS:
    rows = list(wb[sh].iter_rows(values_only=True))
    hi = [i for i, r in enumerate(rows) if r[0] and str(r[0]).startswith('Publication date')][0]
    hdr = rows[hi]
    body = [r for r in rows[hi + 1:] if r[0] and re.match(r'Q[1-4] \d{4}$', str(r[0]).strip())]
    for j in range(1, len(hdr)):
        if hdr[j] is None:
            continue
        lev = {}
        for r in body:
            v = r[j] if j < len(r) else None
            if isinstance(v, (int, float)):
                qq, yy = str(r[0]).strip().split()
                lev['%sq%s' % (yy, qq[1])] = float(v)
        if lev:
            vintages.append((str(hdr[j]).replace('\n', ' '), lev))

growth, used = {}, {}
for name, lev in vintages:
    for q in lev:
        if q not in growth and prevq(q, 4) in lev:
            growth[q] = (lev[q] / lev[prevq(q, 4)] - 1) * 100
            used[q] = name

out = pd.DataFrame({'quarter': list(growth), 'gdp_yoy_first_release': list(growth.values()),
                    'vintage': [used[q] for q in growth]}).sort_values('quarter')
out.to_csv('Data/gdp_first_release_yoy.csv', index=False)
print(out.tail())
