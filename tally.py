from pathlib import Path
import csv, collections
d = Path(__file__).resolve().parent / 'ReviewKit'
for name, expected in dict(archive=49, common=38, common_gap=20, D1_split=1, only_D1=0).items():
    groups = collections.defaultdict(dict)
    with (d/'pairs.csv').open() as f:
        for row in csv.DictReader(f):
            if row['scenario'] == name and float(row['d_pct']) == 87:
                cell = groups[row['x'], row['y']]
                key = row['case'], row['level']
                assert key not in cell
                cell[key] = min(float(row['margin_A']), float(row['margin_B'])) > 0
    assert len(groups) == 49 and all(len(g)==6 for g in groups.values())
    count = sum(all(g.values()) for g in groups.values())
    print(name, count, '/ 49')
    assert count == expected
