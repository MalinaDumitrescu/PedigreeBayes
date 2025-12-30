from __future__ import annotations
from dataclasses import dataclass
from typing import Optional, Dict, List, Tuple, Literal
import itertools
import math

GENOTYPES = ("AA", "Aa", "aa")
Phenotype = Literal["unknown", "unaffected", "suspected_affected", "confirmed_affected"]
CarrierTest = Literal["unknown", "negative", "positive"]
PriorMode = Literal["prevalence", "carrier_freq"]


@dataclass(frozen=True)
class Person:
    id: str
    phenotype: Phenotype = "unknown"
    carrier_test: CarrierTest = "unknown"
    mother: Optional[str] = None
    father: Optional[str] = None


def mendelian_child_probs(gm: str, gf: str) -> Dict[str, float]:
    """
    P(child_genotype | mother_genotype, father_genotype)
    Autosomal Mendelian transmission, 4 equally likely allele combinations.
    """
    def alleles(g: str) -> Tuple[str, str]:
        # "Aa" -> ("A", "a")
        return g[0], g[1]

    am = alleles(gm)
    af = alleles(gf)

    counts = {"AA": 0, "Aa": 0, "aa": 0}
    combos = [(m, f) for m in am for f in af]  # 4 combos

    for m, f in combos:
        if m == "A" and f == "A":
            child = "AA"
        elif m == "a" and f == "a":
            child = "aa"
        else:
            child = "Aa"
        counts[child] += 1

    total = len(combos)
    return {k: v / total for k, v in counts.items()}


def hardy_weinberg_from_prevalence(prevalence_aa: float) -> Dict[str, float]:
    """
    Input: prevalence_aa = P(aa)
    HW: q^2 = prevalence -> q = sqrt(prevalence), p = 1-q
    """
    q = math.sqrt(prevalence_aa)
    q = min(max(q, 0.0), 1.0)
    p = 1.0 - q
    return {
        "AA": p * p,
        "Aa": 2.0 * p * q,
        "aa": q * q,
    }


def hardy_weinberg_from_carrier_freq(carrier_freq: float) -> Dict[str, float]:
    """
    Input: carrier_freq = P(Aa) under Hardy–Weinberg.
    HW: P(Aa) = 2pq, where p = 1-q.

    Solve 2q(1-q) = c:
      2q - 2q^2 = c  ->  2q^2 - 2q + c = 0
      q = (1 - sqrt(1 - 2c)) / 2   (choose the small-q solution)

    Note: under HW with two alleles, max 2pq is 0.5.
    So carrier_freq must be in (0, 0.5).
    """
    c = carrier_freq
    if not (0.0 < c < 0.5):
        raise ValueError("carrier_freq must be in (0, 0.5) under Hardy–Weinberg (max 2pq is 0.5).")

    disc = 1.0 - 2.0 * c
    disc = max(disc, 0.0)  # numerical safety
    q = (1.0 - math.sqrt(disc)) / 2.0
    p = 1.0 - q

    return {
        "AA": p * p,
        "Aa": 2.0 * p * q,
        "aa": q * q,
    }


def build_base_prior(mode: PriorMode, value: float) -> Dict[str, float]:
    if mode == "prevalence":
        prior = hardy_weinberg_from_prevalence(value)
    else:
        prior = hardy_weinberg_from_carrier_freq(value)

    s = sum(prior.values())
    if s <= 0:
        raise ValueError("Invalid prior (sum <= 0).")
    return {k: v / s for k, v in prior.items()}


def phenotype_likelihood(phenotype: Phenotype, geno: str) -> float:
    """
    Soft evidence mapping.
    These are tunable knobs.
    """
    if phenotype == "unknown":
        return 1.0

    if phenotype == "confirmed_affected":
        return 0.999 if geno == "aa" else 0.001

    if phenotype == "suspected_affected":
        if geno == "aa":
            return 0.80
        return 0.20

    # phenotype == "unaffected"
    return 0.001 if geno == "aa" else 0.999


def carrier_test_likelihood(test: CarrierTest, geno: str) -> float:
    """
    Soft evidence for a carrier test.
    """
    if test == "unknown":
        return 1.0

    if test == "positive":
        if geno == "Aa":
            return 0.97
        if geno == "aa":
            return 0.02
        return 0.01  # AA

    # test == "negative"
    if geno == "AA":
        return 0.97
    if geno == "Aa":
        return 0.02
    return 0.01  # aa


def topological_order(people: Dict[str, Person]) -> List[str]:
    """
    Ensures parents appear before children. Detects cycles.
    """
    remaining = set(people.keys())
    order: List[str] = []
    while remaining:
        progressed = False
        for pid in list(remaining):
            p = people[pid]
            if (p.mother is None or p.mother in order) and (p.father is None or p.father in order):
                order.append(pid)
                remaining.remove(pid)
                progressed = True
        if not progressed:
            raise ValueError("Pedigree graph has a cycle or missing parent references.")
    return order


def assignment_weight(
    people: Dict[str, Person],
    assignment: Dict[str, str],
    prior_by_person: Dict[str, Dict[str, float]],
) -> float:
    """
    Computes weight of a full genotype assignment:
      ∏ P(g_i) * P(phen_i | g_i) * P(test_i | g_i) * ∏ P(child | parents)
    """
    w = 1.0

    # Prior + soft evidence
    for pid, geno in assignment.items():
        person = people[pid]

        w *= prior_by_person[pid][geno]
        if w == 0.0:
            return 0.0

        w *= phenotype_likelihood(person.phenotype, geno)
        if w == 0.0:
            return 0.0

        w *= carrier_test_likelihood(person.carrier_test, geno)
        if w == 0.0:
            return 0.0

    # Mendelian transmission
    for pid, person in people.items():
        if person.mother and person.father:
            gm = assignment[person.mother]
            gf = assignment[person.father]
            probs = mendelian_child_probs(gm, gf)
            w *= probs[assignment[pid]]
            if w == 0.0:
                return 0.0

    return w


def infer_posteriors(
    people_list: List[Person],
    prior_mode: PriorMode,
    prior_value: float
) -> Dict[str, Dict[str, float]]:
    """
    Exact inference by enumerating all genotype combinations (3^N).
    Returns posterior genotype distribution for each person.
    """
    people = {p.id: p for p in people_list}
    order = topological_order(people)

    base_prior = build_base_prior(prior_mode, prior_value)
    prior_by_person = {pid: dict(base_prior) for pid in people.keys()}

    domains = [(pid, GENOTYPES) for pid in order]

    post = {pid: {g: 0.0 for g in GENOTYPES} for pid in people.keys()}
    total = 0.0

    dom_lists = [dom for _, dom in domains]
    for combo in itertools.product(*dom_lists):
        assignment = {pid: g for (pid, _), g in zip(domains, combo)}
        w = assignment_weight(people, assignment, prior_by_person)
        if w == 0.0:
            continue

        total += w
        for pid, g in assignment.items():
            post[pid][g] += w

    if total == 0.0:
        raise ValueError("No consistent genotype assignments found for this pedigree.")

    # Normalize with global total (cleaner/explicit)
    for pid in post:
        for g in post[pid]:
            post[pid][g] /= total

    return post


def child_distribution(parent_m_post: Dict[str, float], parent_f_post: Dict[str, float]) -> Dict[str, float]:
    """
    Mix Mendelian transmission over parent posterior genotype distributions.
    """
    child = {g: 0.0 for g in GENOTYPES}
    for gm, pm in parent_m_post.items():
        for gf, pf in parent_f_post.items():
            mend = mendelian_child_probs(gm, gf)
            weight = pm * pf
            for gc, p_gc in mend.items():
                child[gc] += weight * p_gc

    s = sum(child.values())
    if s > 0:
        for g in child:
            child[g] /= s
    return child
