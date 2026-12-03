"""First-release monthly GDP growth (ECY2) from ONS vintages, in the mgdp definition.

For each quarter q, take the ONS release whose latest month is month 2 of q
(i.e. the first release containing months 1-2 of q) and compute, within that
vintage:  mean(m1, m2 of q) / mean(m1, m2, m3 of q-4) - 1.
Input : Data/ecy2_vintages/*.csv  (ONS 'previous versions' downloads of ECY2)
Output: Data/mgdp_first_release.csv (quarter, growth as decimal, release date)
Monthly GDP vintages exist only from July 2018, so the series starts in 2018Q2.
"""
import csv, glob, os, re

MON = {m: i + 1 for i, m in enumerate('JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split())}
here = os.path.dirname(os.path.abspath(__file__))
vdir = os.path.join(here, '..', 'Data', 'ecy2_vintages')

vint = {}  # last month (y, m) -> (release date, {(y, m): level})
def read_rows(f):
    if f.lower().endswith('.xls'):            # same layout, saved as Excel
        import pandas as pd
        d = pd.read_excel(f, header=None, dtype=str).fillna('')
        return d.values.tolist()
    with open(f, newline='', encoding='utf-8-sig') as fh:
        return list(csv.reader(fh))


for f in glob.glob(os.path.join(vdir, '*.csv')) + glob.glob(os.path.join(vdir, '*.xls')):
    rel, lev = None, {}
    if True:
        for row in read_rows(f):
            if not row:
                continue
            if row[0] == 'Release date':
                rel = row[1]
            m = re.fullmatch(r'(\d{4}) ([A-Z]{3})', row[0].strip())
            if m and row[1].strip():
                lev[(int(m.group(1)), MON[m.group(2)])] = float(row[1])
    last = max(lev)
    if last in vint:   # the same release downloaded twice is fine; two different releases is not
        assert vint[last][0] == rel, ('two different releases end in', last, f)
        continue
    vint[last] = (rel, lev)

rows = []
for y in range(2018, 2027):
    for q in range(1, 5):
        m1 = 3 * q - 2
        key = (y, m1 + 1)                      # month 2 of the quarter
        if key not in vint:
            continue
        rel, L = vint[key]
        num = (L[(y, m1)] + L[(y, m1 + 1)]) / 2
        den = (L[(y - 1, m1)] + L[(y - 1, m1 + 1)] + L[(y - 1, m1 + 2)]) / 3
        rows.append(('%dq%d' % (y, q), num / den - 1, rel))

out = os.path.join(here, '..', 'Data', 'mgdp_first_release.csv')
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['quarter', 'mgdp_growth_first_release', 'release_date'])
    w.writerows(rows)
have = {r[0] for r in rows}
missing = ['%dq%d' % (y, q) for y in range(2018, 2027) for q in range(1, 5)
           if (y, q) >= (2018, 2) and (y, 3 * q - 1) <= max(vint) and '%dq%d' % (y, q) not in have]
print(len(rows), 'quarters;', 'missing:', missing)
