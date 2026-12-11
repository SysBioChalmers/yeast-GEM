"""Write the gpd1 gpd2 curation catalogue (markdown) from the annotated screen tables."""
import csv, sys, os, collections
d = sys.argv[1]; out = sys.argv[2]

def read(name):
    p = os.path.join(d, name)
    if not os.path.exists(p): return []
    with open(p, newline='', encoding='utf-8', errors='replace') as f:
        return list(csv.DictReader(f, delimiter='\t'))

FAM = [
    ('E', 'Stop ethanol formation', {'r_1761', 'r_1762', 'r_2115'}),
    ('H', 'Remove Hom6-NADH (r_0546)', {'r_0546'}),
    ('P', 'Block the pentose phosphate pathway', {'r_0466', 'r_0091', 'r_0889', 'r_0984', 'r_1048', 'r_1049', 'r_1050'}),
    ('L', 'Stop NADPH, NADP+ or DHAP entering the ER-membrane and lipid-particle compartments', {'r_3529', 'r_3530', 'r_3535', 'r_3582', 'r_3583', 'r_3584'}),
    ('G', 'Close a glycine sink and a propanol sink', {'r_1040', 'r_1173', 'r_1810', 'r_4651', 'r_4652', 'r_4657', 'r_4659'}),
]
def family(row):
    rx = {row['change1'].split(':')[0]} | ({row['change2'].split(':')[0]} if row['change2'] else set())
    for code, _, members in FAM:
        if code == 'G':
            if rx <= members: return code
        elif rx & members: return code
    return 'O'
FAMNAME = {c: n for c, n, _ in FAM}; FAMNAME['O'] = 'Other'

def pct(x):
    try: return f"{100*float(x):.0f}%"
    except ValueError: return x
def ch(row, k):
    c = row[f'change{k}']
    if not c: return ''
    r, t = c.split(':')
    verb = {'block': 'block', 'noFwd': 'forbid forward', 'noRev': 'forbid reverse'}[t]
    g = row[f'genes{k}'] or 'no gene'
    return f"{r} {verb}: {row[f'name{k}']} ({row[f'category{k}'].split(',')[0]}; {g})"

lines = []
w = lines.append
for bg, title in (('base', 'yeast-GEM 9.1.2'), ('T', '9.1.2 plus the thermodynamic class curation T')):
    rows = read(f'catalogue_{bg}.tsv'); gpr = read(f'gpr_route_{bg}.tsv')
    if not rows: continue
    if bg == 'T':
        new = [r for r in rows if r['works_on_912'] == '0']
        w(f"## On {title}\n")
        w(f"{len(rows)} minimal change sets; {len(rows)-len(new)} of them also work on 9.1.2 alone and are listed above. "
          f"The {len(new)} below work only once T is applied.\n")
        rows = new
    else:
        w(f"## On {title}\n")
        w(f"{len(rows)} minimal change sets: {sum(r['n']=='1' for r in rows)} single changes and {sum(r['n']=='2' for r in rows)} pairs.\n")
    byfam = collections.defaultdict(list)
    for r in rows: byfam[family(r)].append(r)
    w("| Family | Sets | Wild type, anaerobic | Aerobic gpd1 gpd2 viable |")
    w("|---|---|---|---|")
    for code in [c for c, _, _ in FAM] + ['O']:
        rs = byfam.get(code, [])
        if not rs: continue
        wt = [float(r['wt_an']) for r in rs]
        av = sum(float(r['dko_aer']) >= 0.1 for r in rs)
        lo, hi = round(100*min(wt)), round(100*max(wt))
        rng = f"{lo}%" if lo == hi else f"{lo}–{hi}%"
        w(f"| {code}: {FAMNAME[code]} | {len(rs)} | {rng} | {av} of {len(rs)} |")
    w("")
    for code in [c for c, _, _ in FAM] + ['O']:
        rs = sorted(byfam.get(code, []), key=lambda r: -float(r['wt_an']))
        if not rs: continue
        w(f"### {code}: {FAMNAME[code]} ({len(rs)})\n")
        w("| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |")
        w("|---|---|---|---|---|")
        for r in rs:
            w(f"| {ch(r,1)} | {ch(r,2) or '–'} | {pct(r['wt_an'])} | {pct(r['gpd2_an'])} | {pct(r['dko_aer'])} |")
        w("")
    if gpr:
        disp = [g for g in gpr if float(g['wt_without_an']) >= 0.1]
        w(f"**GPR route ({title}).** {len(gpr)} reactions kill gpd1 gpd2 if their GPR is made to require GPD1 or GPD2; "
          f"{len(gpr)-len(disp)} of them are essential for the wild type, so the result is trivial. "
          f"The rest: " + (', '.join(f"{g['rxn']} ({g['name']})" for g in disp) or 'none') + ".\n")
with open(out, 'w', encoding='utf-8') as f:
    f.write('\n'.join(lines) + '\n')
print(f"wrote {out}: {len(lines)} lines")
