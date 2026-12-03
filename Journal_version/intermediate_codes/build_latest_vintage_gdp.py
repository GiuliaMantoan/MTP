"""Latest-vintage GDP inputs (Nov 2026) for GaRDataRaw_quarterly_BIS_march.xlsx.

Quarterly GDP level (ABMI, CVM £m): last vintage column of
  Data/gdpinchainedvolumemeasuresrealtimedatabaseabmi.xlsx  ('Nov-26 1st').
Monthly GDP growth (ECY2): ONS release of 12 Nov 2026 saved in
  Data/ecy2_vintages/ (the .xls whose release date is 12-11-2026), using the
  mgdp definition: mean(months 1-2 of q) / mean(months 1-3 of q-4) - 1.
Output: Data/latest_vintage_gdp.csv  (quarter, rgdp_level, mgdp_growth)
These were pasted into sheets rgdp (UK) and spliced_mgdp (col B, 1998q1+)
on 2 Dec 2026; g4rgdp = (rgdp_t / rgdp_t-4 - 1) * 100 in the workbook.
"""
import csv, glob, os
import openpyxl
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'Data')

# quarterly levels, last vintage
ws = openpyxl.load_workbook(os.path.join(data, 'gdpinchainedvolumemeasuresrealtimedatabaseabmi.xlsx'),
                            read_only=True, data_only=True)['2018 - ']
rows = list(ws.iter_rows(values_only=True))
hi = [i for i, r in enumerate(rows) if r[0] and str(r[0]).startswith('Publication')][0]
last_col = max(j for j, h in enumerate(rows[hi]) if h is not None)
vint_q = str(rows[hi][last_col]).replace('\n', ' ')
lev = {}
for r in rows[hi + 1:]:
    if r[0] and str(r[0]).strip()[:1] == 'Q' and isinstance(r[last_col], (int, float)):
        q, y = str(r[0]).strip().split()
        lev['%sq%s' % (y, q[1])] = float(r[last_col])

# monthly index, 12 Nov 2026 release
MON = 'JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()
m = None
for f in glob.glob(os.path.join(data, 'ecy2_vintages', '*.xls')):
    d = pd.read_excel(f, header=None, dtype=str).fillna('')
    if d.iloc[5, 1] == '12-11-2026':
        m = {(int(a[:4]), MON.index(a[5:]) + 1): float(b) for a, b in d.values
             if len(a) == 8 and a[:4].isdigit()}
assert m, '12 Nov 2026 ECY2 release not found'

def mg(y, q):
    k = 3 * q - 2
    try:
        return ((m[(y, k)] + m[(y, k + 1)]) / 2) / ((m[(y - 1, k)] + m[(y - 1, k + 1)] + m[(y - 1, k + 2)]) / 3) - 1
    except KeyError:
        return ''

out = os.path.join(data, 'latest_vintage_gdp.csv')
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['quarter', 'rgdp_level', 'mgdp_growth'])
    for y in range(1970, 2027):
        for q in range(1, 5):
            k = '%dq%d' % (y, q)
            if k in lev or (y >= 1998 and mg(y, q) != ''):
                w.writerow([k, lev.get(k, ''), mg(y, q) if y >= 1998 else ''])
print('ABMI vintage:', vint_q, '| quarters', min(lev), '-', max(lev))
