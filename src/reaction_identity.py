"""Conservative reaction identity checks used at the draft insertion boundary.

EC, reaction names and reaction cross references are never identity keys. A
signature contains every participant, its compartment and stoichiometric ratio.
Chemical aliases require unique curated identity plus complete formula/charge;
otherwise only the exact model metabolite ID can establish identity.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
import math
import re

from cobra.core.formula import elements_and_molecular_weights


def chemical_identity(metabolite):
    annotation = metabolite.annotation or {}
    values = annotation.get("metanetx.chemical", [])
    if isinstance(values, str):
        values = [values]
    identities = {
        str(value).strip().lower() for value in values
        if re.fullmatch(r"MNXM\d+|WATER", str(value).strip(), re.IGNORECASE)
    }
    match = re.fullmatch(r"(mnxm\d+|water)(?:_[a-z][a-z0-9]*)?", metabolite.id.lower())
    if match:
        identities.add(match.group(1))
    return next(iter(identities)) if len(identities) == 1 else ""


def composition_key(metabolite):
    """Reject incomplete or symbolic formulae, including pseudo-element R."""
    formula = metabolite.formula or ""
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*(?:\.\d+)?)+", formula):
        return None
    elements = metabolite.elements
    if not elements or set(elements) - set(elements_and_molecular_weights):
        return None
    if metabolite.charge is None or not math.isfinite(float(metabolite.charge)):
        return None
    return tuple(sorted(elements.items())), float(metabolite.charge)


def structure_conflict(left, right):
    """A shared alias does not override contradictory full molecular structures."""
    for key in ("inchikey", "inchi_key", "InChIKey", "inchi", "InChI"):
        left_values = (left.annotation or {}).get(key, [])
        right_values = (right.annotation or {}).get(key, [])
        left_values = {left_values} if isinstance(left_values, str) else set(left_values)
        right_values = {right_values} if isinstance(right_values, str) else set(right_values)
        if left_values and right_values and left_values.isdisjoint(right_values):
            return True
    return False


def normalized_stoichiometry(stoichiometry, key=None):
    """Return undirected ratio, orientation and participant lookup.

    Normalizing scale never changes the original coefficients or flux bounds.
    Collapsing distinct participants to one chemical key is rejected: such an
    equation could otherwise silently lose a transport/cycle participant.
    """
    key = key or (lambda metabolite: ("id", metabolite.id, metabolite.compartment or ""))
    terms = {}
    participants = {}
    for metabolite, coefficient in stoichiometry.items():
        if not math.isfinite(float(coefficient)):
            return None
        value = Fraction(str(coefficient))
        if value == 0:
            continue
        identity = key(metabolite)
        if identity in terms:
            return None
        terms[identity] = value
        participants[identity] = metabolite
    if not terms:
        return None
    ordered = sorted(terms)
    pivot = terms[ordered[0]]
    orientation = 1 if pivot > 0 else -1
    signature = tuple((identity, terms[identity] / pivot) for identity in ordered)
    return signature, orientation, participants


def _directions(reaction, orientation):
    directions = set()
    if reaction.upper_bound > 0:
        directions.add(orientation)
    if reaction.lower_bound < 0:
        directions.add(-orientation)
    return directions


@dataclass
class IdentityMatch:
    status: str
    reaction: object = None
    existing_ids: tuple = ()
    reason: str = ""


class ReactionIdentityIndex:
    """Index original homolog reactions and every successful insertion.

    A duplicate with conflicting direction/structure is blocked, never inserted
    as a second reaction. Existing flux bounds and stoichiometry stay untouched.
    """

    def __init__(self, model, identity_index=None):
        self.identities = defaultdict(set)
        for identity, metabolite_ids in (identity_index or {}).items():
            for metabolite_id in metabolite_ids:
                self.identities[metabolite_id].add(identity)
        self.entries = defaultdict(list)
        for reaction in model.reactions:
            self.add(reaction)

    def metabolite_key(self, metabolite):
        identities = set(self.identities.get(metabolite.id, set()))
        native = chemical_identity(metabolite)
        if native and not identities:
            identities.add(native)
        composition = composition_key(metabolite)
        if len(identities) == 1 and composition is not None:
            return "chemical", next(iter(identities)), metabolite.compartment or "", composition
        return "id", metabolite.id, metabolite.compartment or ""

    def add(self, reaction):
        normalized = normalized_stoichiometry(reaction.metabolites, self.metabolite_key)
        if normalized is not None:
            signature, orientation, participants = normalized
            self.entries[signature].append((reaction, orientation, participants))

    def match(self, candidate):
        normalized = normalized_stoichiometry(candidate.metabolites, self.metabolite_key)
        if normalized is None:
            return IdentityMatch("invalid", reason="empty_or_collapsed_stoichiometry")
        signature, orientation, participants = normalized
        matches = self.entries.get(signature, [])
        if not matches:
            return IdentityMatch("none")
        identifiers = tuple(sorted(reaction.id for reaction, _, _ in matches))
        if len(matches) > 1:
            return IdentityMatch("ambiguous", existing_ids=identifiers,
                                 reason="multiple_existing_equivalent_reactions")
        existing, existing_orientation, existing_participants = matches[0]
        if any(structure_conflict(metabolite, existing_participants[key])
               for key, metabolite in participants.items()):
            return IdentityMatch("conflict", existing_ids=identifiers,
                                 reason="chemical_structure_conflict")
        candidate_directions = _directions(candidate, orientation)
        if not candidate_directions or not candidate_directions <= _directions(existing, existing_orientation):
            return IdentityMatch("conflict", existing_ids=identifiers,
                                 reason="equivalent_stoichiometry_direction_conflict")
        return IdentityMatch("matched", reaction=existing, existing_ids=identifiers,
                             reason="verified_chemical_stoichiometric_identity")
