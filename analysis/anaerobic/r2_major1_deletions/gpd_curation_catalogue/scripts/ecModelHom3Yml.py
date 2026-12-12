"""Anaerobic gpd1 gpd2 knockout in the enzyme-constrained model, with the yeast-GEM anaerobic environment file.

Usage: python ecModelHom3Yml.py <ecModels checkout> <classMods_T.txt> <anaerobic.yml> <raven-toolbox src> <yeast-GEM code/python> > ecmodel_hom3_yml.txt

Model: ecYeastGEM 9.1.1 from CompMetEng/ecModels, loaded with geckopy. The anaerobic
condition is data/conditions/anaerobic.yml of yeast-GEM, applied with raven-toolbox
apply_condition (branch with the `copies` key, which closes <id>_REV and <id>_EXP_<n>
copies of Mdh2 and Idp2) followed by yeastgem.conditions.change_amino_acid_ratio.
Glucose uptake is 20 mmol/gDW/h. The knockout deletes YDL022W and YOL059W; its growth
is a fraction of the wild type of the same variant. Variants as in ecModelHom3.py.
"""
import re
import sys
import warnings

warnings.filterwarnings("ignore")
root, tfile, yml, rt_src, yg_src = sys.argv[1:6]
sys.path[:0] = [rt_src, yg_src, root + "/ecYeastGEM"]
from cobra.flux_analysis import pfba
from geckopy import ModelAdapter, load_ec_model
from raven_toolbox.conditions import apply_condition
from yeastgem.conditions import change_amino_acid_ratio

ad = ModelAdapter.from_folder(root + "/ecYeastGEM")
m = load_ec_model("ecYeastGEM.yml", adapter=ad)
bio = ad.params.bio_rxn
tmods = [l.strip() for l in open(tfile) if l.strip()]
hom3 = m.reactions.get_by_id("r_0215")
prot = m.metabolites.get_by_id("prot_P10869")
coef0 = -hom3.metabolites[prot]
MW = 58110.0


def apply_t():
    for t in tmods:
        rid, mod = (t.split(":") + ["block"])[:2]
        if mod == "fwd":
            if rid + "_REV" in m.reactions:
                m.reactions.get_by_id(rid + "_REV").bounds = (0, 0)
        else:
            for r in m.reactions:
                if re.fullmatch(re.escape(rid) + r"(_REV)?(_EXP_\d+)?", r.id):
                    r.bounds = (0, 0)


def run(label, T=False, kcat=None, cap=None):
    with m:
        apply_condition(m, yml)
        change_amino_acid_ratio(m, aerobic=False)
        m.reactions.get_by_id("r_1714").lower_bound = -20
        if T:
            apply_t()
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
            print("%-46s wt %.4f  dko %.4f  ratio %.3f | r_0215 %.2f  propanol %.2f  succinate %.2f"
                  % (label, w, k, k / w, p["r_0215"], p["r_4659"], p["r_2057_REV"]))


run("anaerobic.yml")
run("anaerobic.yml + T", T=True)
for T in (False, True):
    for kc in (55, 47, 38):
        run("%s, Hom3 kcat %d, cap 0.227" % ("yml + T" if T else "yml", kc), T=T, kcat=kc, cap=0.227)
for cap in (0.14, 0.36):
    run("yml + T, Hom3 kcat 47, cap %.2f" % cap, T=True, kcat=47, cap=cap)
