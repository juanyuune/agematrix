"""Fix the stale model_role column in the dataset files (run from Fibrosis/fasta).
Old values: 'compared' (Class A and B) and 'not used for training' (Overlap and Unlabeled).
That no longer matches the analysis: Class A, Class B and Overlap are all trained and tested on (three classes);
Unlabeled proteins are locked, never used as negatives, and have not been scored.
pipeline.py reads only the 'group' column, so this change does not affect any result.
Usage: python ../code/fix_model_role.py model_ready_dataset_v6.csv model_ready_dataset_v6_no_sequence.csv
Each input is backed up to <name>.bak_model_role before it is rewritten."""
import sys, shutil, pandas as pd

NEW = {'Class A': 'labeled: trained and tested (Class A)',
       'Class B': 'labeled: trained and tested (Class B)',
       'Overlap': 'labeled: trained and tested (Overlap)',
       'Unlabeled': 'unlabeled: locked, never used as negatives, not scored'}

for path in sys.argv[1:]:
    d = pd.read_csv(path, dtype=str, keep_default_na=False)  # keep every value as text; 'NA' or 'None' in names must not become empty
    assert set(d.group.unique()) == set(NEW), f'unexpected group values in {path}: {d.group.unique()}'
    shutil.copyfile(path, path + '.bak_model_role')
    d['model_role'] = d.group.map(NEW)
    d.to_csv(path, index=False)
    print(path, d.shape); print(pd.crosstab(d.group, d.model_role).to_string())
