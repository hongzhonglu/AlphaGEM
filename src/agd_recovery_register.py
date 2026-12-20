"""Register verified primary equations without changing original models or labels."""
from collections import Counter
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_ionic_assignments import _signature
from .agd_reconcile_columns import SourceColumns
from .agd_replay_ec import _ENZYME, _PINS, _clauses, _definitions, _eligibility, _notes, _read, _scope_check
from .agd_replay_forms import _screen
from .agd_union_prepare import dump


class RecoveryCatalogue(SourceColumns):
    prefix = "V13"

    def add(self, parent, detail):
        """A repaired atom does not license any other term or stoichiometric edit."""
        original, = self.db.execute("SELECT terms FROM annotation_equation WHERE id=?", (parent,)).fetchone()
        terms = json.loads(original)
        changes = detail["substitutions"]
        if (terms != detail["terms"] or not changes or detail["remaining"]
                or not changes.keys() <= {m for m, _, _ in terms}):
            raise ValueError("Changed or incomplete original terms: " + parent)
        resolved, signed = [], []
        for m, k, q in terms:
            spec = self.compounds[m]
            g = changes.get(m, spec[-1])
            if m in changes and not self.db.execute(
                    "SELECT 1 FROM recovery_missing_member WHERE mid=? AND graph=?", (m, g)).fetchone():
                raise ValueError("Missing primary molecule: " + m)
            if _screen(spec, g, True):
                raise ValueError("Incomplete source graph: " + m)
            signed.append([m, k, q, g])
            target = self._member(m, g) if m in changes else m
            resolved.append((target, k, Fraction(q)))
        sig = _signature(signed)
        if not sig or sig[1] != detail["chemical_key"] or json.loads(sig[2]) != detail["proof"]["signature"]:
            raise ValueError("Changed primary signature: " + parent)
        return self._resolve(resolved, False, detail["proof"]["equation"])


def register(root, db):
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    db.execute("""CREATE TABLE recovery_registration(parent TEXT PRIMARY KEY REFERENCES recovery_missing_parent,
        child TEXT REFERENCES annotation_equation, decision TEXT NOT NULL, source TEXT NOT NULL,
        accession TEXT NOT NULL, substitutions TEXT NOT NULL, detail TEXT NOT NULL,
        UNIQUE(source,accession)) WITHOUT ROWID""")
    db.execute("""CREATE TABLE recovery_ec(equation_id TEXT REFERENCES annotation_equation,
        ec TEXT,source_id TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL,
        PRIMARY KEY(equation_id,ec,source_id)) WITHOUT ROWID""")
    events, labels = Counter(), Counter()
    with rdBase.BlockLogs():
        catalogue = RecoveryCatalogue(db, modes)
        for parent, raw in db.execute("""SELECT parent,detail FROM recovery_missing_parent
                WHERE decision='source_verified' ORDER BY parent"""):
            item = json.loads(raw)
            code, source = item["source_id"], item["source"]
            packet, = db.execute("""SELECT packet FROM annotation_source WHERE source=? AND accession=?""",
                                 (source, code)).fetchone()
            data = json.loads(packet)
            if source != "Rhea" or item["proof"]["equation"] != data["equation"]:
                raise ValueError("Missing publisher clause: " + parent)
            reason, child, equivalence = catalogue.add(parent, item)
            events[reason] += 1
            db.execute("INSERT INTO recovery_registration VALUES(?,?,?,?,?,?,?)", (
                parent, child, reason, source, code, dump(item["substitutions"]),
                dump(dict(equivalence=equivalence, proof=item["proof"]))))
            if not child:
                continue
            sid = source + ":" + code
            for ec in sorted(set(data["ec"])):
                issue = (_eligibility(source, code, data, ec, definitions, {}, {})
                         or _scope_check(source, data, ec, clauses, notes, {}))
                if reason != "new_instance":
                    issue = "existing_equation_requires_separate_scope"
                status = issue or "r13_current"
                labels[status] += 1
                proof = dict(equation=data["equation"], parent=parent, clauses=sorted(clauses.get(ec, ())))
                db.execute("INSERT INTO recovery_ec VALUES(?,?,?,?,?)", (child, ec, sid, status, dump(proof)))
                if not issue:
                    db.execute("INSERT INTO annotation_ec VALUES(?,?,?,?,?,?)",
                               (child, ec, status, sid, ec, "current"))
    return dict(registration=dict(events), ec=dict(labels), enzyme_sha256=_PINS["enzyme.dat"])
