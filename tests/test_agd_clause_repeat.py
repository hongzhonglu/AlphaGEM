"""Finite graph witnesses do not license other lengths or isomers."""
from rdkit import Chem

from src.agd_clause_repeat import _extend, match, paired


_MONO = "CC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]"
_DI = "CC(=O)N[C@@H](CCC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-])C(=O)[O-]"
_ALPHA = "CC(=O)N[C@@H](CCC(=O)[O-])C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]"


def _witness():
    slot = dict(mid="P", formula="base(unit)n", raw_charge="(-1)(-1)n", charge=None)
    compound = dict(graph=_DI, formula="C12H15N2O8", charge=-3)
    verified = dict(compound, graph=Chem.MolToSmiles(Chem.MolFromSmiles(_DI)), inchikey="key")
    inputs = {"P": dict(cid="chebi", charge=slot["raw_charge"], formula=slot["formula"],
                        forms={2: verified}, structure_id="sample", state="oxidized",
                        aromatic_nh_positions=[], independent_di_ion="di")}
    return inputs, slot, compound


def test_only_gamma_linkage_and_l_stereo():
    inputs, slot, compound = _witness()
    hit = match(inputs, slot, compound)
    assert hit["graph"] == _extend(_MONO)
    assert not _extend(_MONO.replace("@@", "@"))
    assert not match(inputs, slot, dict(compound, graph=_ALPHA))
    assert not match(inputs, slot, dict(compound, graph=_DI.replace("@@", "@", 1)))
    assert not match(inputs, slot, dict(compound, graph=_DI.replace("@@", "", 1)))


def test_ion_edits_need_the_target_composition_and_reversible_atom_maps():
    inputs, slot, compound = _witness()
    acid = dict(compound, graph=_DI.replace("[O-]", "O"), formula="C12H18N2O8", charge=0)
    proof = match(inputs, slot, acid)["evidence"]["form"]
    assert len(proof["forward"]) == len(proof["reverse"]) == 3
    assert not match(inputs, slot, dict(acid, charge=-1))
    assert not match(inputs, slot, dict(acid, formula="C12H17N2O8"))
    assert not match(inputs, dict(slot, charge="(-1)(-1)(n+1)"), acid)
    assert not match(inputs, dict(slot, formula="base(unit)(n+1)"), acid)


def test_counter_and_state_must_both_agree_with_the_pair():
    inputs, slot, compound = _witness()
    a = match(inputs, slot, compound)
    b = dict(a, state="reduced")
    assert paired(a, b) and paired(b, a)
    assert not paired(a, None)
    assert not paired(a, a)
    assert not paired(a, dict(b, n=1))
    assert not paired(a, dict(b, unit="CH2"))
