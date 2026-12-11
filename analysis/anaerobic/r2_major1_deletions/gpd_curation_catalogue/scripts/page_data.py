import csv, json, sys, os
d = sys.argv[1]
def read(n):
    with open(os.path.join(d, n), newline='', encoding='utf-8', errors='replace') as f:
        return list(csv.DictReader(f, delimiter='\t'))
FAM = [('E', {'r_1761','r_1762','r_2115'}), ('H', {'r_0546'}),
       ('P', {'r_0466','r_0091','r_0889','r_0984','r_1048','r_1049','r_1050'}),
       ('L', {'r_3529','r_3530','r_3535','r_3582','r_3583','r_3584'}),
       ('G', {'r_1040','r_1173','r_1810','r_4651','r_4652','r_4657','r_4659'})]
def fam(r):
    rx = {r['change1'].split(':')[0]} | ({r['change2'].split(':')[0]} if r['change2'] else set())
    for c, m in FAM:
        if (c == 'G' and rx <= m) or (c != 'G' and rx & m): return c
    return 'O'
VERB = {'block': 'block', 'noFwd': 'forbid forward', 'noRev': 'forbid reverse'}
out = []
for bg, fn in (('9.1.2', 'catalogue_base.tsv'), ('T', 'catalogue_T.tsv')):
    for r in read(fn):
        if bg == 'T' and r['works_on_912'] != '0': continue
        ch = []
        for k in (1, 2):
            c = r[f'change{k}']
            if not c: continue
            rid, t = c.split(':')
            ch.append([rid, VERB[t], r[f'name{k}'], r[f'category{k}'], r[f'genes{k}'] or 'no gene'])
        out.append({'bg': bg, 'f': fam(r), 'ch': ch, 'wt': round(float(r['wt_an']), 3), 'g2': round(float(r['gpd2_an']), 3),
                    'ad': round(max(0.0, float(r['dko_aer'])), 3), 'aw': round(float(r['wt_aer']), 3)})
print(json.dumps(out, separators=(',', ':')))
