"""Read stored JSONL. Run python3 -B score.py runs.jsonl > measurements.csv."""
import csv,sys,json,statistics
from collections import defaultdict
med=statistics.median
buckets=defaultdict(list)
for row in map(json.loads,open(sys.argv[1])):
    if row['method']!='reference':buckets[row['case'],row['method']].append(row)
out=csv.writer(sys.stdout)
out.writerow('case method b entries passed prep_ms evaluation_ms warm_total_ms first_ms max_peak_mib max_log_err max_log_radius'.split())
for (name,m),rows in sorted(buckets.items()):
    initial=[name,m,rows[0]['b']]
    if len(rows)!=3 or not all(z['passed'] for z in rows):
        out.writerow(initial+['','no']);continue
    warm=[x for z in rows for x in z['warm']]
    out.writerow(initial+[len(rows[0]['logs']),'yes']+[
        med(x[j] for x in warm)/1e6 for j in range(3)]+[med(z['first'][2] for z in rows)/1e6,
        max(z['peak_bytes'] for z in rows)/2**20,max(z['err'] for z in rows),max(z['rad'] for z in rows)])
