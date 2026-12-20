"""Negative controls for statement-local and independent chemical validation."""
from hashlib import sha256

from src.agd_alternative_literature import _chemical_roles, _ec, _roles, _span


def _location(text, phrase):
    start = text.index(phrase)
    return dict(path="/resultList/result/0/abstractText", start=start, end=start + len(phrase),
                sha256=sha256(phrase.encode()).hexdigest(), indexing="unicode_codepoint_0_based_end_exclusive")


def test_a_substring_cannot_erase_negation_or_an_exception():
    phrase = "Kinase phosphorylated A."
    text = "It was not true that " + phrase
    assert not _span(text, _location(text, phrase), phrase, sentence=True)
    for entire in ("Kinase did not phosphorylate A.", "Kinase phosphorylated amines except A.",
                   "A inhibited kinase.", "Kinase may phosphorylate A."):
        assert not _span(entire, _location(entire, entire), entire, sentence=True)
    # Inhibition elsewhere in the same abstract is not a reaction-specific veto.
    text = "B inhibited another enzyme. " + phrase
    loc = _location(text, phrase)
    assert _span(text, loc, phrase, sentence=True)
    assert not _span(text, dict(loc, start=0), phrase, sentence=True)
    assert not _span(text, dict(loc, sha256="0" * 64), phrase, sentence=True)


def test_indexed_ec_must_be_unique_and_at_the_attested_path():
    enzyme = dict(registryNumber="EC 1.2.3.4", name="Transferase")
    evidence = dict(basis="MEDLINE_assigned_enzyme_index",
                    path="/resultList/result/0/chemicalList/chemical/0", value=enzyme)
    row = dict(ec="1.2.3.4", ec_evidence=evidence, location={}, context_quote="Transferase.")
    article = {"chemicalList": {"chemical": [enzyme]}}
    assert _ec(row, article, "transferase")
    assert not _ec(row, article, "kinase")
    assert not _ec(dict(row, ec="1.2.3.5"), article, "transferase")
    article["chemicalList"]["chemical"].append(dict(registryNumber="EC 2.1.2.1", name="Kinase"))
    assert not _ec(row, article, "transferase")


def test_explicit_ec_must_be_in_the_same_sentence():
    claim = "Kinase (EC 1.2.3.4) acted on B."
    article = dict(abstractText="Kinase acted on A. " + claim)
    proof = dict(_location(article["abstractText"], "EC 1.2.3.4"),
                 basis="EC_explicit_in_quoted_sentence", value="EC 1.2.3.4")
    row = dict(ec="1.2.3.4", ec_evidence=proof, catalyst_in_abstract="Kinase",
               location=_location(article["abstractText"], claim))
    assert _ec(row, article, "kinase")
    wrong = _location(article["abstractText"], "Kinase acted on A.")
    assert not _ec(dict(row, location=wrong), article, "kinase")


def test_named_amine_must_be_a_substrate_not_an_inhibitor_or_a_substring():
    claim = ("Enzyme exhibited glucuronidation activity toward tertiary amine substrates, "
             "such as A, B, and C, which form quaternary ammonium-linked glucuronides.")
    row = dict(quote=claim, statement_polarity="positive", catalyst_in_abstract="Enzyme",
               transformation="quaternary_ammonium_N_glucuronidation",
               published_product="quaternary ammonium-linked glucuronides", published_reactant="B",
               context_quote="Production of quaternary ammonium-linked glucuronides "
                             "catalyzed by UDP-glucuronosyltransferase.")
    entry = dict(name="B")
    assert _roles(row, {}, entry)
    for text in (claim.replace(", B,", ", BB,"), claim.replace("substrates", "inhibitors"),
                 claim.replace("and C", "and C but not B"), claim.replace("form", "prevent")):
        assert not _roles(dict(row, quote=text), {}, entry)
    assert not _roles(row, {}, dict(name="C"))


def test_one_sided_substitution_cannot_prove_a_monophosphate():
    a = dict(graph="C[C@H](F)N=[N+]=[N-]")
    b = dict(graph="C[C@H](F)O")
    changed = {-1: dict(graph=b["graph"]), 1: dict(graph=b["graph"])}
    assert not _chemical_roles("5_prime_monophosphorylation", a, b, changed, {})
