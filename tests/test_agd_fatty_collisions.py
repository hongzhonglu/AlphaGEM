"""Real acid/base forms, with negative controls for stereo and H+ coupling."""
import json
import sqlite3

from src.agd_fatty_collisions import collision_audit


def _audit(tmp_path, proposed, native):
    db = sqlite3.connect(":memory:")
    db.executescript("""
        PRAGMA foreign_keys=ON;
        CREATE TABLE reaction(id TEXT PRIMARY KEY);
        CREATE TABLE reaction_term(reaction_id,slot,metabolite_id,role,coefficient);
        CREATE TABLE retention(reaction_id,decision);
        CREATE TABLE metabolite(id TEXT PRIMARY KEY,formula,charge);
        CREATE TABLE fatty_compound(id TEXT PRIMARY KEY,smiles,formula,charge);
        CREATE TABLE fatty_equation(id TEXT PRIMARY KEY,native_id,terms);
    """)
    molecules = [
        ("acid", "C/C=C/C(=O)O", "C4H6O2", 0),
        ("anion", "C/C=C/C(=O)[O-]", "C4H5O2", -1),
        ("cis", r"C/C=C\C(=O)[O-]", "C4H5O2", -1),
        ("ester", "C/C=C/C(=O)OC", "C5H8O2", 0),
        ("water", "O", "H2O", 0),
        ("alcohol", "CO", "CH4O", 0),
        ("proton", "[H+]", "H", 1),
    ]
    (tmp_path / "molecules.tsv").write_text("metabolite_id\tstatus\tsmiles\n" + "".join(
        f"{m}\tok\t{g}\n" for m, g, f, z in molecules if m != "acid"))
    db.executemany("INSERT INTO metabolite VALUES(?,?,?)",
                   [(m, f, z) for m, _, f, z in molecules if m != "acid"])
    db.executemany("INSERT INTO fatty_compound VALUES(?,?,?,?)", molecules)
    db.execute("INSERT INTO fatty_equation VALUES('new',NULL,?)", (json.dumps(proposed),))
    for rid, terms in native.items():
        db.execute("INSERT INTO reaction VALUES(?)", (rid,))
        db.execute("INSERT INTO retention VALUES(?,'closed')", (rid,))
        db.executemany("INSERT INTO reaction_term VALUES(?,?,?,?,?)",
                       [(rid, i, *row) for i, row in enumerate(terms)])
    db.commit()
    db.execute("BEGIN")
    report = collision_audit(db, tmp_path)
    pairs = {r: json.loads(p) for r, p in db.execute("SELECT native_id,proof FROM fatty_collision")}
    db.rollback()
    assert not db.execute("SELECT 1 FROM sqlite_master WHERE name='fatty_collision'").fetchall()
    db.close()
    return report, pairs


def test_find_unlisted_reverse_scaled_equation_without_merging_cis_isomer(tmp_path):
    proposed = [("ester", 0, -1), ("water", 0, -1), ("alcohol", 0, 1), ("acid", 0, 1)]
    reverse = [("ester", 0, "1/2"), ("water", 0, "1/2"), ("alcohol", 0, "-1/2"),
               ("proton", 0, "-1/2")]
    report, pairs = _audit(tmp_path, proposed, {
        "trans": reverse + [("anion", 0, "-1/2")],
        "cis": reverse + [("cis", 0, "-1/2")],
    })
    assert report["by_native_status"] == {"closed": 1}
    assert set(pairs) == {"trans"}
    assert pairs["trans"]["native_scale"] == "-1/2"
    assert pairs["trans"]["local_protons"] == {"0": "1"}
    assert pairs["trans"]["changes"][0]["replay"]["reverse"]


def test_transport_protons_cannot_be_netted_across_sides(tmp_path):
    proposed = [("acid", 0, -1), ("acid", 1, 1)]
    base = [("anion", 1, -1), ("anion", 0, 1)]
    report, pairs = _audit(tmp_path, proposed, {
        "different_charge": base,
        "proton_symport": base + [("proton", 1, -1), ("proton", 0, 1)],
        "proton_antiport": base + [("proton", 1, 1), ("proton", 0, -1)],
    })
    assert not pairs and not report["equations"]
