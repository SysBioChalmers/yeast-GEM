"""Anaerobic gpd1 gpd2 knockout in the enzyme-constrained yeast model.

Usage: python ecModelHom3.py <ecModels checkout> <classMods_T.txt> > ecmodel_hom3.txt

Model: ecYeastGEM 9.1.1 from CompMetEng/ecModels, loaded with geckopy, with the
anaerobic switch of ecYeastGEM/anaerobic.py and glucose uptake 20 mmol/gDW/h.
The knockout deletes YDL022W and YOL059W. Growth of the knockout is given as a
fraction of the wild type of the same variant.

Variants:
  T          the direction rules and the r_1997 block of classMods('T'); a ':fwd' rule
             closes the '_REV' half of a split reversible reaction.
  block      the reaction and its '_REV' half and enzyme-variant copies are closed.
  kcat       turnover number of Hom3 (r_0215) per 58.11 kDa subunit; the model value
             is 227 1/s.
  Hom3 cap   upper bound on the protein usage of Hom3 (usage_prot_P10869), mg/gDW.
             0.227 mg/gDW = 505 ug/g protein x 0.45 g protein/gDW (Sjoberg 2024).
"""
import sys
import warnings

warnings.filterwarnings("ignore")
root, tfile = sys.argv[1], sys.argv[2]
sys.path.insert(0, root + "/ecYeastGEM")
from cobra.flux_analysis import pfba
from geckopy import ModelAdapter, load_ec_model
from anaerobic import make_anaerobic

ad = ModelAdapter.from_folder(root + "/ecYeastGEM")
m = load_ec_model("ecYeastGEM.yml", adapter=ad)
bio = ad.params.bio_rxn
tmods = [l.strip() for l in open(tfile) if l.strip()]
hom3 = m.reactions.get_by_id("r_0215")
prot = m.metabolites.get_by_id("prot_P10869")
coef0 = -hom3.metabolites[prot]
MW = 58110.0
print("Hom3 protein coefficient %.5f mg per mmol/gDW/h, kcat %.1f 1/s" % (coef0, MW / (coef0 * 3600)))


def close(rid):
    for x in [rid, rid + "_REV"] + [r.id for r in m.reactions if r.id.startswith(rid + "_EXP")]:
        if x in m.reactions:
            m.reactions.get_by_id(x).bounds = (0, 0)


def apply_t():
    for t in tmods:
        rid, mod = (t.split(":") + ["block"])[:2]
        if mod == "fwd":
            if rid + "_REV" in m.reactions:
                m.reactions.get_by_id(rid + "_REV").bounds = (0, 0)
        else:
            close(rid)


def run(label, T=False, kcat=None, cap=None, block=()):
    with m:
        make_anaerobic(m)
        m.reactions.get_by_id("r_1714").lower_bound = -20
        if T:
            apply_t()
        for b in block:
            close(b)
        if kcat:
            hom3.subtract_metabolites({prot: -coef0})
            hom3.add_metabolites({prot: -(MW / (kcat * 3600))})
        if cap is not None:
            m.reactions.get_by_id("usage_prot_P10869").upper_bound = cap
        m.objective = bio
        w = m.optimize().objective_value
        with m:
            for g in ("YDL022W", "YOL059W"):
                m.genes.get_by_id(g).knock_out()
            s = m.optimize()
            k = s.objective_value if s.status == "optimal" else 0.0
            p = pfba(m).fluxes
            print("%-52s wt %.4f  dko %.4f  ratio %.3f | r_0215 %.2f  propanol %.2f  succinate %.2f  Hom3 usage %.3f"
                  % (label, w, k, k / w, p["r_0215"], p["r_4659"], p["r_2057_REV"], p["usage_prot_P10869"]))


run("as published")
run("T", T=True)
run("T + fumarate reductase route closed (r_0441)", T=True, block=("r_0441",))
run("Mdh2 closed in both directions (r_0714)", block=("r_0714",))
run("T + Mdh2 closed", T=True, block=("r_0714",))
for kc in (55, 47, 38):
    run("T + Mdh2 closed, Hom3 kcat %d" % kc, T=True, block=("r_0714",), kcat=kc)
for kc in (55, 47, 38):
    run("T + Mdh2 closed, Hom3 kcat %d, Hom3 cap 0.227" % kc, T=True, block=("r_0714",), kcat=kc, cap=0.227)
for cap in (0.14, 0.36):
    run("T + Mdh2 closed, Hom3 kcat 47, Hom3 cap %.2f" % cap, T=True, block=("r_0714",), kcat=47, cap=cap)
run("Mdh2 closed, Hom3 kcat 47, Hom3 cap 0.227, no T", block=("r_0714",), kcat=47, cap=0.227)
