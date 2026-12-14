"""Checks on data/model_ready_dataset_v6.csv that need no external resources."""
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def d():
    return pd.read_csv(ROOT / "data" / "model_ready_dataset_v6.csv", dtype=str, keep_default_na=False)


def test_shape_and_unique_accessions(d):
    assert d.shape == (2929, 26)
    assert d.uniprot_accession.is_unique


def test_group_counts(d):
    assert d.group.value_counts().to_dict() == {"Unlabeled": 2295, "Class A": 498, "Class B": 98, "Overlap": 38}


def test_flags_are_binary(d):
    flags = ["genage_human", "sig_overexp", "sig_underexp", "senmayo", "ecm_core", "ecm_extended", "sig_any",
             "cellage_induces", "cellage_inhibits", "cellage_unclear", "cellage_any", "aging_all"]
    for c in flags:
        assert set(d[c]) <= {"0", "1"}, c


def test_derived_flags_and_groups(d):
    n = d.drop(columns=[c for c in d.columns if not (c in ("group",) or d[c].isin(["0", "1"]).all())]).astype(str)
    i = lambda c: d[c].astype(int)  # noqa: E731
    assert (i("sig_any") == ((i("sig_overexp") + i("sig_underexp")) > 0)).all()
    assert (i("cellage_any") == ((i("cellage_induces") + i("cellage_inhibits") + i("cellage_unclear")) > 0)).all()
    aging = (i("genage_human") + i("sig_any") + i("senmayo") + i("cellage_any")) > 0
    assert (i("aging_all") == aging).all()
    expected = pd.Series("Unlabeled", index=d.index)
    expected[aging & (i("ecm_core") == 0)] = "Class A"
    expected[~aging & (i("ecm_core") == 1)] = "Class B"
    expected[aging & (i("ecm_core") == 1)] = "Overlap"
    assert (expected == d.group).all()
    assert n.shape[0] == 2929


def test_sequences(d):
    assert (d.sequence.str.len() == d.length_aa.astype(int)).all()
    assert d.sequence.str.fullmatch("[A-Z]+").all()


def test_model_role_matches_group(d):
    assert d.loc[d.group != "Unlabeled", "model_role"].str.startswith("labeled: trained and tested").all()
    assert d.loc[d.group == "Unlabeled", "model_role"].str.startswith("unlabeled: locked").all()
