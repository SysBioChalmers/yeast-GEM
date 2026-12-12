# TEMPLATE FOR A CURATION SCRIPT. COPY THIS FILE TO
# code/modelCuration/issue<number>_<short_name>.py, NAMED AFTER THE ISSUE (OR
# THE PULL REQUEST) THAT IT RESOLVES, REMOVE THIS CAPITALISED PARAGRAPH AND
# FILL IN THE PARTS IN <ANGLE BRACKETS>. SEE "Record the change" IN
# .github/CONTRIBUTING.md FOR WHEN A SCRIPT IS NEEDED.
"""<Issue #number>: <one-line description of the curation>

<What the script changes and why, with the references that support it.>

Run on model/yeast-GEM.yml of the branch that the pull request targets, this
script gives model/yeast-GEM.yml of the pull request. Data that only this
script reads are in data/modelCuration/<name of this script>/.
"""
from pathlib import Path

from yeastgem import load_yeast_yaml, save_yeast_yaml
from yeastgem.curation import curate_mets_rxns_genes_from_tsv

SCRIPT = Path(__file__).resolve()
DATA_DIR = SCRIPT.parents[2] / "data" / "modelCuration" / SCRIPT.stem

model = load_yeast_yaml()

# <First step of the curation>
# Example: add or update metabolites, reactions and genes from tables, in the
# same format as for curateModelFromTables in MATLAB: the four DBnewRxns*.tsv
# files in data/modelCuration/v8_7_0 show it. Leave out a table that is not
# needed. The model is changed in place.
curate_mets_rxns_genes_from_tsv(
    model,
    mets_tsv=DATA_DIR / "metsInfo.tsv",
    genes_tsv=DATA_DIR / "genesInfo.tsv",
    rxns_coeffs_tsv=DATA_DIR / "rxnsCoeffs.tsv",
    rxns_tsv=DATA_DIR / "rxnsInfo.tsv",
)

# <Next step>
# Example: change the bounds of reactions.
for reaction_id in ["r_0000", "r_0001"]:
    model.reactions.get_by_id(reaction_id).lower_bound = -1000

# Save the model
save_yeast_yaml(model)
