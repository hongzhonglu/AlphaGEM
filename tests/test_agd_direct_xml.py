"""Source recovery must survive graph, anchor, name and atom-level vetoes."""
from collections import defaultdict

from rdkit import Chem

from src.agd_direct_xml import _addresses, _decide, _label_conflict


def _example():
    graph = "CC(=O)[O-]"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph))
    packet = dict(name="Acetate", xml_formula="C2H3O2", xml_charge=-1,
                  inchikey=[], smiles="")
    primary = ("ChEBI", "CHEBI:1")
    mnx = ("MNX", "MNXM1")
    records = {}
    for tag in (primary, mnx):
        records[tag] = {graph: dict(source=tag[0], accession=tag[1], graph=graph, formula="C2H3O2",
                                    charge=-1, inchikey=key, names=["acetate"])}
    return packet, mnx, primary, (records, {key: {mnx, primary}}, {})


def test_old_address_needs_both_bigg_namespaces_on_the_same_branch():
    fields = {"metanetx.chemical": {"old"}}
    split = {"old": {"a", "b"}}
    back = {"biggM:x": {"a"}, "bigg.metabolite:x": {"b"}}
    assert _addresses("x_c", fields, (split, back, {}))[0] is None
    back["bigg.metabolite:x"] = {"a"}
    assert _addresses("x_c", fields, (split, back, {}))[0] == "a"


def test_a_keyless_projection_or_same_name_alone_is_insufficient():
    packet, mnx, primary, bank = _example()
    assert _decide(packet, mnx[1], {mnx}, bank)[0] == "no_non_mnx_original"
    assert _decide(packet, None, {mnx, primary}, bank)[0] == "unverified_mnx_branch"
    assert _decide(packet, mnx[1], {mnx, primary}, bank)[0] == "verified"
    packet["name"] = "Different isomer"
    assert _decide(packet, mnx[1], {mnx, primary}, bank)[0] == "no_original_name_match"


def test_full_key_does_not_override_charge_or_competing_drawings():
    packet, mnx, primary, bank = _example()
    packet["inchikey"] = list(bank[1])
    packet["xml_charge"] = 0
    assert _decide(packet, None, set(), bank)[0] != "verified"
    packet["xml_charge"] = -1
    bank[0][mnx]["alternative"] = next(iter(bank[0][mnx].values()))
    assert _decide(packet, None, set(), bank)[0] == "competing_graphs"


def test_an_opposite_series_or_conflicting_epimer_number_vetoes_a_key_match():
    assert _label_conflict("D-Xylulose 1-phosphate", [{"names": ["L-Xylulose 1-phosphate"]}])
    assert _label_conflict("15-epi-lipoxin A4", [{"names": ["6-epi-lipoxin A4(-)"]}])
    assert not _label_conflict("15-epi-lipoxin A4", [{"names": ["15 epi-lipoxin A4(-)"]}])


def test_internal_proton_transfer_needs_atom_level_replay_and_no_net_shift():
    graph = "[NH3+]CCOP(=O)([O-])OC[C@@H](O)CO"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph))
    tag = "ChEBI", "CHEBI:57952"
    packet = dict(name="Sn-Glycero-3-phosphoethanolamine", xml_formula="C5H14NO6P", xml_charge=0,
                  formula="C5H14NO6P", charge=0, inchikey=[key], smiles="NCCOP(=O)(O)OC[C@@H](O)CO")
    item = dict(source=tag[0], accession=tag[1], graph=graph, formula=packet["formula"], charge=0,
                inchikey=key, names=[])
    bank = {tag: {graph: item}}, {key: {tag}}, defaultdict(set)
    # A matching key on both drawings does not resolve the sn-3 name conflict.
    assert _decide(packet, None, {tag}, bank)[0] == "sn_glycerol_configuration_conflict"
    packet["name"] = "Glycerophosphoethanolamine"
    status, proof = _decide(packet, None, {tag}, bank)
    assert status == "verified" and proof["ionic_replay"]["delta"] == 0
    packet["smiles"] = packet["smiles"].replace("@@H", "@H")
    assert _decide(packet, None, {tag}, bank)[0] == "original_drawing_conflict"
