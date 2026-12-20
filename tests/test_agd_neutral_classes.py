"""No EC subtype or direction from a shared bilateral template alone."""
from src import agd_neutral_classes as neutral


def test_one_go_term_disambiguates_only_the_supported_type():
    proof = dict(method="opposite_c3_steroid", stereo="3alpha")
    token = "http://purl.obolibrary.org/obo/GO_0000101"
    child = dict(id="a", raw_refs={"a": [token]})
    broad = dict(id="b", raw_refs={"b": [token]})
    types = ["1.1.1.1", "1.1.1.2"]
    main, template = neutral._templates(proof)
    source = {"GO_0000101.json": (dict(id="GO:0000101", definition=dict(
        xrefs=[dict(dbCode="EC", dbId=types[1])])), {}), "R10000.txt": (dict(definition=template, ec=types), {})}
    for ec in types:
        source["iubmb-" + ec + ".html"] = (dict(reaction=main + " Comments:"), {})
    assert neutral._classify(source, child, broad, proof, types[0], types)[0] != "verified"
    assert neutral._classify(source, child, broad, proof, types[1], types)[0] == "verified"
    source["R10000.txt"][0]["definition"] = template.replace("alpha", "beta")
    assert neutral._classify(source, child, broad, proof, types[1], types)[0] != "verified"


def test_one_authority_cannot_license_a_different_chain_type():
    proof = dict(method="opposite_enoyl_coa")
    token = "http://purl.obolibrary.org/obo/GO_0000101"
    row = dict(id="a", raw_refs={"a": [token]})
    ec = "5.3.3.1"
    src = {"GO_0000101.json": (dict(id="GO:0000101", definition=dict(xrefs=[])), {}),
           "iubmb-" + ec + ".html": (dict(reaction="(1) a (3E)-alk-3-enoyl-CoA = a (2E)-alk-2-enoyl-CoA "), {})}
    assert neutral._classify(src, row, row, proof, ec, [ec])[0] == "different_official_class"
