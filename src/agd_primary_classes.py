"""Compare registered whole columns to direct Rhea classes, without changing either."""
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import re

from rdkit import Chem, rdBase

from . import agd_class_edges as classes
from . import agd_direct_scope as direct
from . import agd_ec_substitution as substitution
from . import agd_parent_evidence as parent
from . import agd_carrier_edges, agd_group_conjugate, agd_group_slots, agd_shared_group
from .agd_clause_sources import _terms
from .agd_series_register import _existing


def _path(child, ancestor, parents):
    pending, seen = deque([[child]]), {child}
    while pending:
        path = pending.popleft()
        if path[-1] == ancestor:
            return path
        for node in sorted(parents.get(path[-1], set()) - seen):
            pending.append(path + [node])
            seen.add(node)


def _partition(db, outer, inner, sign):
    def entries(record, direction):
        if any(Fraction(t["signed_coefficient"]).denominator != 1 for t in record["participants"]):
            raise ValueError("Non-integral primary class")
        return [dict(direct._material(db, "Rhea", t["accession"]), mid=t["accession"],
                     q=int(direction * Fraction(t["signed_coefficient"])))
                for t in record["participants"]]
    left, right = entries(outer, 1), entries(inner, sign)
    fixed, variable, members = [], [], right[:]
    for a in left:
        hits = [b for b in members if a["mid"] == b["mid"] and a["q"] == b["q"]]
        if len(hits) == 1:
            members.remove(hits[0])
            fixed.append(a)
        else:
            variable.append(a)
    return fixed, variable, members


def _paths(variable, members, parents):
    """An unnamed parent drawing needs independent, explicit class links for every slot."""
    if len(variable) != len(members) or not variable or len(variable) > 5:
        return None
    choices = []
    for order in permutations(members):
        slots = []
        for a, b in zip(variable, order, strict=True):
            path = _path(b["mid"], a["mid"], parents)
            if not path or len(path) < 2 or a["q"] != b["q"]:
                break
            if a["formula"] and not re.search(r"[RX](?![a-z])", a["formula"]):
                if a["formula"] != b["formula"] or a["charge"] != b["charge"]:
                    break
            slots.append(dict(path=path, q=a["q"]))
        else:
            choices.append(slots)
    if len(choices) == 1:
        return dict(method="signed_ontology_members", slots=choices[0])


def _mol(s):
    return Chem.MolFromSmiles(s["smiles"])


def _canon(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def _peroxide_change(a, b):
    """Check an intact unbranched chain and the positions of its oxygen groups."""
    ca = Chem.MolFromSmarts("[CX3](=O)[O-]")
    oo = Chem.MolFromSmarts("[C;H1][O;H0][O;H1]")
    epoxide = Chem.MolFromSmarts("[C;H1]1[O;H0][C;H1]1")
    alcohol = Chem.MolFromSmarts("[C;H1][O;H1]")
    ketone = Chem.MolFromSmarts("[C;H0;X3](=[O;H0])[C]")
    def profile(row):
        mol = _mol(row)
        if (not mol or len(Chem.GetMolFrags(mol)) != 1 or len(mol.GetSubstructMatches(ca)) != 1 or any(
                t.GetAtomicNum() not in (6, 8) for t in mol.GetAtoms())):
            return
        carbon = [mol.GetSubstructMatch(ca)[0]]
        while True:
            nbrs = [v.GetIdx() for v in mol.GetAtomWithIdx(carbon[-1]).GetNeighbors()
                    if v.GetAtomicNum() == 6 and v.GetIdx() not in carbon]
            if not nbrs:
                break
            if len(nbrs) != 1:
                return
            carbon.extend(nbrs)
        cc = [t for t in mol.GetBonds() if t.GetBeginAtom().GetAtomicNum() == t.GetEndAtom().GetAtomicNum() == 6]
        if (len(carbon) != sum(t.GetAtomicNum() == 6 for t in mol.GetAtoms()) or len(cc) != len(carbon)-1
                or any(t.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE) for t in cc)):
            return
        def sites(pattern):
            return sorted({carbon.index(x[0])+1 for x in mol.GetSubstructMatches(pattern)})
        edges = {tuple(sorted((carbon.index(t[0])+1, carbon.index(t[2])+1)))
                 for t in mol.GetSubstructMatches(epoxide)}
        bonds = {i+1: str(mol.GetBondBetweenAtoms(u, v).GetStereo())
                 for i, (u, v) in enumerate(zip(carbon, carbon[1:]))
                 if mol.GetBondBetweenAtoms(u, v).GetBondType() == Chem.BondType.DOUBLE}
        return dict(length=len(carbon), oxygens=mol.GetNumAtoms()-len(carbon),
                    peroxide=sites(oo), alcohol=sites(alcohol), epoxy=sorted(edges),
                    ketone=sorted(set(sites(ketone)) - {1}), double_bonds=bonds)
    x, y = profile(a), profile(b)
    if (not x or not y or x["length"] != y["length"] or len(x["peroxide"]) != 1 or y["peroxide"]
            or x["oxygens"] != 4 or x["epoxy"] or x["alcohol"] or x["ketone"]):
        return
    site, = x["peroxide"]
    if y["ketone"] == [site] and x["double_bonds"] == y["double_bonds"] and y["oxygens"] == 3:
        return dict(method="peroxide_to_carbonyl", before=x, after=y)
    if y["oxygens"] != 4 or len(y["epoxy"]) != 1 or len(y["alcohol"]) != 1 or site not in y["epoxy"][0]:
        return
    adjacent = next(v for v in y["epoxy"][0] if v != site)
    shift = adjacent-site
    if abs(shift) != 1:
        return
    distance = (y["alcohol"][0] - site) * shift
    if distance < 2 or distance % 2:
        return
    # The OH can be at the far end of a conjugated run. Check every
    # bond position and preserve the geometry outside that run.
    changed = [min(site+i*shift, site+(i+1)*shift) for i in range(1, distance)]
    old, new = x["double_bonds"], y["double_bonds"]
    if (set(old)-set(new) == set(changed[::2]) and set(new)-set(old) == set(changed[1::2])
            and all(old[i] == new[i] for i in old.keys() & new.keys())):
        return dict(method="peroxide_to_hydroxy_epoxide", before=x, after=y, changed=changed)


def _two_site(template, actual):
    """Recover a two-substituent core, including a reversible phenolate proton if needed."""
    core, full = _mol(template), _mol(actual)
    matches = {}
    if (not core or not full or template["charge"] - actual["charge"] not in (0, 1)):
        return matches
    ranks = Chem.CanonicalRankAtoms(core, breakTies=False)
    positions = [ranks[t.GetIdx()] for t in core.GetAtoms() if not t.GetAtomicNum()]
    # Group order may be dropped only for symmetry-equivalent attachment sites.
    if len(positions) != 2 or positions[0] != positions[1]:
        return matches
    sites = [None] if template["charge"] == actual["charge"] else [
        i for i, _ in full.GetSubstructMatches(Chem.MolFromSmarts("[O-;D1]-[c]"))]
    for site in sites:
        mol = Chem.Mol(full)
        if site is not None:
            node = mol.GetAtomWithIdx(site)
            node.SetFormalCharge(0)
            node.SetNumExplicitHs(1)
            Chem.SanitizeMol(mol)
            back = Chem.Mol(mol)
            node = back.GetAtomWithIdx(site)
            node.SetFormalCharge(-1)
            node.SetNumExplicitHs(0)
            Chem.SanitizeMol(back)
            if _canon(back) != _canon(full):
                continue
        bonds = [e.GetIdx() for e in mol.GetBonds() if not e.IsInRing()
                 and e.GetBondType() == Chem.BondType.SINGLE
                 and (e.GetBeginAtom().GetIsAromatic() or e.GetEndAtom().GetIsAromatic())]
        for i, x in enumerate(bonds):
            for y in bonds[:i]:
                cut = Chem.FragmentOnBonds(mol, [x, y], dummyLabels=[(0, 0), (0, 0)])
                pieces = _canon(cut).split(".")
                if len(pieces) == 3 and pieces.count(_canon(core)) == 1:
                    pieces.remove(_canon(core))
                    matches[tuple(sorted(pieces))] = dict(site=site, cuts=[x, y], restored=_canon(mol))
    return matches


def _substituents(variable, members):
    group = [a for a in variable if a["smiles"] and a["smiles"].count("*") == 2]
    if len(group) != 2 or len(members) != 2 or {a["q"] for a in group} != {-1, 1}:
        return
    proton = [a for a in variable if a not in group]
    if any(a["smiles"] != "[H+]" for a in proton):
        return
    if {a["q"] for a in members} != {-1, 1}:
        return
    pairs = list(zip(sorted(group, key=lambda a: a["q"]), sorted(members, key=lambda a: a["q"]), strict=True))
    if sum(a["q"] * (a["charge"]-b["charge"]) for a, b in pairs) + sum(a["q"] for a in proton):
        return
    x, y = [_two_site(a, b) for a, b in pairs]
    common = x.keys() & y.keys()
    if len(common) == 1:
        groups, = common
        return dict(method="two_conserved_groups", groups=list(groups), left=x[groups], right=y[groups],
                    formal_protons=[v["q"] for v in proton])


def _carbonyls(fixed, variable, members):
    """Repeated two-carbon-neighbour alcohol sites with the same signed cofactors."""
    if fixed or len(variable) != 5 or len(members) != 5:
        return
    groups = sorted((v for v in variable if "*" in (v["smiles"] or "")), key=lambda v:v["q"])
    if len(groups) != 2 or [_canon(_mol(v)) for v in groups] != ["*C(*)O", "*C(*)=O"]:
        return
    if [v["q"] for v in groups] != [-1, 1]:
        return
    amounts = {v["mid"]: v["q"] for v in variable if v not in groups}
    rest = sorted([v for v in members if v["mid"] not in amounts], key=lambda v:v["q"])
    if len(amounts) != 3 or len(rest) != 2 or [v["q"] for v in rest] != [-1, 1]:
        return
    if {v["mid"] for v in members if v not in rest} != amounts.keys():
        return
    scale = {Fraction(v["q"], amounts[v["mid"]]) for v in members if v not in rest}
    if len(scale) != 1:
        return
    n, = scale
    full = _mol(rest[0])
    sites = full.GetSubstructMatches(Chem.MolFromSmarts("[C;H1;X4](-[O;H1;D1])(-[#6])-[#6]"))
    if len(sites) != n or n <= 1 or len({s[0] for s in sites}) != n:
        return
    # Every original stereocentre outside the identified carbonyl sites is retained.
    altered = Chem.Mol(full)
    for carbon, oxygen, _, _ in sites:
        atom = altered.GetAtomWithIdx(carbon)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        altered.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.DOUBLE)
    if Chem.SanitizeMol(altered, catchErrors=True) or _canon(altered) != _canon(_mol(rest[1])):
        return
    return dict(method="signed_multiple_centres", multiplicity=str(n), sites=sites, graph=_canon(altered))


def _carrier(variable, members, parents):
    if ({v["smiles"] for v in variable} != {"*", "*([H])[H]"} or len(members) != 3
            or len(variable) != 2):
        return
    slots = []
    for group in variable:
        hits = [m for m in members if m["q"] == group["q"] and m["smiles"] != "[H+]"]
        if len(hits) != 1:
            return
        path = _path(hits[0]["mid"], group["mid"], parents)
        if not path:
            return
        slots.append(dict(path=path, q=group["q"], species=hits[0]))
    protons = [m["q"] for m in members if m["smiles"] == "[H+]"]
    if (len(protons) != 1 or sum(m["q"] * m["charge"] for m in members)
            or sum(m["q"] for m in variable)):
        return
    delta = Counter()
    for m in members:
        delta.update({k: m["q"]*v for k,v in direct._composition(m["formula"]).items()})
    needed = next(v["q"] for v in variable if v["smiles"] == "*([H])[H]")
    if delta == Counter(H=2*needed):
        return dict(method="paired_carrier_classes", slots=slots, proton=protons[0], delta=dict(delta))


def _aryl(variable, members):
    if (len(variable) != 4 or len(members) != 4 or any(abs(m["q"]) != 1 for m in variable + members)
            or Counter(m["mid"] for m in variable).most_common()[-1][1] != 2):
        return
    expected = {"*c1c(*)c(*)c(OS(=O)(=O)[O-])c(*)c1*", "*c1c(*)c(*)c(O)c(*)c1*"}
    if {_canon(_mol(x)) for x in variable} != {_canon(Chem.MolFromSmiles(g)) for g in expected}:
        return
    sulfate = Chem.MolFromSmarts("[c]-[O;D2]-[S](=[O])(=[O])-[O-]")
    free = Chem.MolFromSmarts("[c]-[OH]")
    pairs = []
    for row in members:
        mol = _mol(row)
        sites = mol.GetSubstructMatches(sulfate)
        if not sites:
            continue
        if len(sites) != 1:
            return
        _, oxygen, sulfur, *rest = sites[0]
        copy = Chem.RWMol(mol)
        for idx in sorted([sulfur, *rest], reverse=True):
            copy.RemoveAtom(idx)
        result = copy.GetMol()
        if Chem.SanitizeMol(result, catchErrors=True) or not result.HasSubstructMatch(free):
            return
        matches = [v for v in members if v["q"] == -row["q"] and _canon(_mol(v)) == _canon(result)]
        if len(matches) != 1:
            return
        pairs.append([row["mid"], matches[0]["mid"], row["q"], oxygen])
    if len(pairs) == 2 and {t[2] for t in pairs} == {-1, 1} and len({m for t in pairs for m in t[:2]}) == 4:
        return dict(method="reciprocal_aryl_sulfates", pairs=pairs)


def _chemistry(db, outer, inner, sign, parents):
    for verifier in (agd_shared_group, agd_group_slots, agd_group_conjugate):
        if result := verifier.check(db, outer, inner, sign):
            return dict(result, method=verifier.__name__.rsplit(".", 1)[-1])
    fixed, variable, members = _partition(db, outer, inner, sign)
    if proof := _carbonyls(fixed, variable, members) or _substituents(variable, members):
        return proof
    if proof := _carrier(variable, members, parents) or _aryl(variable, members):
        return proof
    if (len(variable) == len(members) == 2 and all(not t["smiles"] for t in variable)
            and {m["q"] for m in members} == {-1, 1} and {m["q"] for m in variable} == {-1, 1}):
        a, b = sorted(members, key=lambda m:m["q"])
        x, y = sorted(variable, key=lambda m:m["q"])
        if (all((m["formula"], m["charge"]) == (n["formula"], n["charge"]) for m,n in ((a,x),(b,y)))
                and _path(a["mid"], x["mid"], parents) and "hydroperoxy" in x["name"]):
            proof = _peroxide_change(a, b)
            if proof and ((proof["method"] == "peroxide_to_carbonyl" and "oxo" in y["name"])
                          or (proof["method"] == "peroxide_to_hydroxy_epoxide" and "hydroxy-epoxy" in y["name"])):
                return proof
    return _paths(variable, members, parents)


def _carrier_exclusion(block, proof):
    """Resolve only explicit exclusions of a different acceptor or configuration."""
    if proof["method"] != "dual_direct_carrier_edge":
        return
    ledger = proof["ledger"]
    if ledger["pair"] not in ("FAD", "FMN") or proof["terminal_acceptor_inferred"]:
        return
    if (re.fullmatch(r"The enzyme from the [^.]+ cannot utilize NAD\(\+\), cytochrome C, "
                     r"methylene blue or dimethylnaphthoquinone as acceptors\.", block)
            or block == "The enzyme has no activity with NAD(+) or NADP(+), and was assayed in vitro "
                        "using artificial electron acceptors."):
        return "different_named_acceptors"
    if re.fullmatch(r"It has lower activity with [^.,]+, [^.,]+ and [^.,]+, "
                    r"and no activity with the \(S\) isomers\.", block):
        # Check the sole centre in the exact non-flavin substrate, not a name prefix.
        slots = [proof["child_terms"][k] for k in ledger["fixed"]]
        substrates = [m for m in slots if m["q"] == proof["child_terms"][ledger["oxidized"]]["q"]]
        if len(substrates) == 1:
            mol = Chem.MolFromSmiles(substrates[0]["graph"])
            if [c for _, c in Chem.FindMolChiralCenters(mol, includeUnassigned=True)] == ["R"]:
                return "opposite_configuration_excluded"


def _comment(notes, row, proof):
    cleared = []
    for block in map(str.strip, notes.split("-!-")):
        if not direct._negative_scope(block):
            continue
        if proof["method"] == "dual_direct_carrier_edge":
            reason = _carrier_exclusion(block, proof)
            if not reason:
                return None
        elif ("cannot be processed further by the regular enzymes" in block
                and proof["method"] == "agd_shared_group" and "acyl" not in block.split("cannot")[1]):
            reason = "other_enzymes"
        elif block == "Not active toward free acids." and proof.get("pair") and all(
                "-CoA" in t["name"] and _mol({"smiles": r["graph"]}).HasSubstructMatch(
                    Chem.MolFromSmarts("C(=O)S[#6]"))
                for t, r in zip(row["participants"], proof.get("pair", ()), strict=True)):
            reason = "bound_thioesters"
        elif ("Does not catalyze glucosylation of the 5-position" in block
              and proof["method"] == "two_conserved_groups" and " 3-O-beta-D-glucoside" in row["equation"]
              and not re.search(r"quercetin|kaempferol|flavanol", row["equation"], re.I)):
            reason = "different_attachment_position"
        elif ("Does not act on 3'-phosphoadenylyl sulfate" in block
              and proof["method"] == "reciprocal_aryl_sulfates"
              and all("P" not in t["formula"] for t in row["participants"])):
            reason = "excluded_phosphate_absent"
        else:
            return None
        cleared.append(dict(block=block, reason=reason))
    return cleared


def _selection(root, db, clauses, counts):
    missing = {code:rid for code,rid in db.execute("""SELECT s.accession,s.equation_id FROM annotation_source s
        JOIN acid_outcome o ON s.equation_id=o.id
        WHERE s.source='Rhea' AND o.strict_structure AND o.ec=''""")}
    for outer, inner, sign in parent._edges(root):
        counts["all_edges"] += 1
        code = inner["master_id"]
        if code not in missing:
            continue
        counts["strict_unlabelled_edges"] += 1
        current = sorted(e for e in outer["ec"] if outer["equation"] in clauses.get(e, ()))
        if current:
            yield outer, inner, sign, missing[code], current


def _mismatch(db, outer, inner, sign):
    """Describe the signed differences, never relax them to qualify a row."""
    _, variable, members = _partition(db, outer, inner, sign)
    left = {m["mid"]: m["q"] for m in variable if m["inchikey"]}
    right = {m["mid"]: m["q"] for m in members}
    delta = {mid: dict(required=q, observed=right.get(mid, 0)) for mid, q in left.items()}
    if left:
        ratios = {Fraction(right.get(mid, 0), q) for mid, q in left.items()}
        if len(ratios) == 1 and min(ratios) > 1:
            return "repeated_fixed_terms", delta
        if any(m["name"] == "H2O" and m["mid"] not in right for m in variable):
            return "missing_water_or_coupled_change", delta
        return "fixed_participant_conflict", delta
    if (variable and members and all("[NH3+]" in (v["smiles"] or "") for v in variable)
            and all(_mol(m).HasSubstructMatch(Chem.MolFromSmarts("C(=O)[NH]"))
                    and not _mol(m).HasSubstructMatch(Chem.MolFromSmarts("[NH3+]")) for m in members)):
        return "amide_instead_of_free_amine", delta
    return "unverified_variable_positions", delta


def _reason(outer, inner, sign, chemistry):
    if chemistry:
        return "verified"
    def inventory(row, direction):
        return Counter((t["accession"], direction*Fraction(t["signed_coefficient"]))
                       for t in row["participants"] if t["inchikey"] and t["name"] != "H(+)")
    fixed = inventory(outer, 1)
    if fixed and not fixed <= inventory(inner, sign):
        if fixed <= inventory(inner, -sign):
            return "direction_conflict"
        return "different_fixed_or_repeated_terms"
    if "AH2" in outer["equation"]:
        return "carrier_class_unverified"
    if not fixed:
        return "unverified_variable_positions"
    return "unverified_joint_change"


def collect(root, db):
    root = Path(root)
    direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    text = direct._check(root / direct._ENZYME, classes._PINS[direct._ENZYME]).read_text()
    clauses, notes, definitions = direct._clauses(text), dict(direct._notes(text)), direct._definitions(text)
    counts, evidence, targets = Counter(), {}, {}
    carriers = agd_carrier_edges.collect(root, db)
    selected = list(_selection(root, db, clauses, counts))
    ids = {t["accession"] for p,c,*_ in selected for row in (p,c) for t in row["participants"]}
    owl = classes._ontology(root, ids)
    parents, _ = substitution._ontology(root / direct._CHEBI, ids)
    labels, eligible, ancestors, blocks = _existing(db)
    with rdBase.BlockLogs():
        for outer, inner, sign, rid, current in selected:
            code, ancestor = inner["master_id"], outer["master_id"]
            master = parent._packet(db, ancestor, outer)
            child = parent._packet(db, code, inner)
            for row, packet in ((outer, master), (inner, child)):
                if packet != direct._rhea_record(row, packet["raw_refs"]) or packet["replacements"]:
                    raise ValueError("Changed Rhea source: " + packet["id"])
            terms, issue = _terms(db, inner, owl, {})
            if issue or not inner["complete_structure"]:
                raise ValueError("Missing verified child structure: " + code)
            targets[rid] = target = direct._cols(db, rid)
            sense, identity = classes._identity(terms, target, owl, db)
            aliases = (0, 1, 2, 3) if sign == 1 else (0, 2, 1, 3)
            links = [[child["direction_aliases"][i], master["direction_aliases"][j]] for i,j in enumerate(aliases)]
            proof = _chemistry(db, outer, inner, sign, parents)
            if extra := carriers.get((code, ancestor)):
                if proof or extra["direction_links"] != links or extra["sign"] != sign:
                    raise ValueError("Nonunique or inconsistent flavin witness: " + code)
                proof = dict(extra, method=extra["mode"])
            state = _reason(outer, inner, sign, proof)
            # Check the inverse only for diagnosis. A reversed RDF link
            # cannot license either assignment on its own.
            if not proof and state == "unverified_variable_positions":
                if agd_shared_group.check(db, outer, inner, -sign):
                    state = "direction_conflict"
                else:
                    _, variable, members = _partition(db, outer, inner, -sign)
                    if _paths(variable, members, parents):
                        state = "direction_conflict"
            differences = {}
            if state in ("different_fixed_or_repeated_terms", "unverified_variable_positions"):
                state, differences = _mismatch(db, outer, inner, sign)
            info = dict(chemical_check=state, fixed_differences=differences, proof=proof,
                        source_ec=sorted(set(child["classification"])|set(child["ec"])),
                        identity=identity, source=code, parent=ancestor, equation=inner["equation"],
                        parent_equation=outer["equation"], registered_sign=sense, sign=sign, direction_links=links,
                        current_clauses=current, chemical_key=target["chemical_key"], scope="chemical_class_only",
                        target_protein_assigned=False, specific_activity_inferred=False, flux_transfer=False,
                        assay_direction=None, source_synonym=False, direct_child_ec=False)
            for ec in current:
                reason = direct._eligibility("Rhea", ancestor, master, ec, definitions, {}, {})
                note = notes.get(ec, "")
                review = _comment(note, inner, proof) if proof else None
                if reason:
                    verdict = reason
                elif info["source_ec"]:
                    verdict = "explicit_child_ec"
                elif state != "verified":
                    verdict = state
                elif review is None:
                    verdict = "unresolved_negative_clause"
                else:
                    verdict = "verified"
                key = rid, code, ancestor, ec
                if key in evidence:
                    raise ValueError("Nonunique source edge")
                evidence[key] = verdict, dict(info, note_review=review, parent_notes=note)
        peers = classes._peers(db, targets)
    decisions = {}
    for key, (verdict, info) in evidence.items():
        rid, code, ancestor, ec = key
        adverse = {p:sorted(blocks[p,ec]) for p in sorted({rid}|peers[rid]|ancestors[rid]) if blocks.get((p,ec))}
        reps = sorted(peers[rid] & eligible[ec])
        info.update(adverse=adverse, represented_by=reps, related_by=sorted(peers[rid]))
        if verdict == "verified":
            if adverse or (rid,ec) in labels:
                verdict = "prior_counterevidence"
            elif reps:
                verdict = "represented_ion"
        decisions[key] = verdict, info
    return decisions, dict(counts, sources=len(targets), parents=len({p for r,c,p,e in decisions}),
                           trials=len(decisions), decisions=dict(Counter(s for s,_ in decisions.values())),
                           sha256=classes._PINS)
