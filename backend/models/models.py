from __future__ import annotations
from typing import Optional, List, Literal, Dict
from pydantic import BaseModel, Field, model_validator

Genotype = Literal["AA", "Aa", "aa"]

Phenotype = Literal["unknown", "unaffected", "suspected_affected", "confirmed_affected"]
CarrierTest = Literal["unknown", "negative", "positive"]


class PersonIn(BaseModel):
    id: str = Field(min_length=1)
    sex: Optional[Literal["M", "F"]] = None
    phenotype: Phenotype = "unknown"
    carrier_test: CarrierTest = "unknown"
    mother: Optional[str] = None
    father: Optional[str] = None


class DiseasePriorIn(BaseModel):
    """
    Choose one:
      - mode="prevalence": value = P(aa)  (disease prevalence)
      - mode="carrier_freq": value = P(Aa) (carrier frequency, under Hardy–Weinberg)
    """
    mode: Literal["prevalence", "carrier_freq"] = "carrier_freq"
    value: float = Field(gt=0.0, lt=1.0)

    @model_validator(mode="after")
    def validate_mode_value(self) -> "DiseasePriorIn":
        # Under Hardy–Weinberg with two alleles: max(2pq) = 0.5
        if self.mode == "carrier_freq" and not (0.0 < self.value < 0.5):
            raise ValueError("carrier_freq must be in (0, 0.5) under Hardy–Weinberg (max 2pq is 0.5).")

        # prevalence should be < 1 and > 0 already; you may optionally enforce smaller upper bound
        # for realism, but keep it flexible for now.
        return self


class PedigreeIn(BaseModel):
    prior: DiseasePriorIn
    people: List[PersonIn]

    @model_validator(mode="after")
    def validate_graph(self) -> "PedigreeIn":
        ids = {p.id for p in self.people}
        if len(ids) != len(self.people):
            raise ValueError("Duplicate person IDs found.")

        people_by_id = {p.id: p for p in self.people}

        for p in self.people:
            if p.mother:
                if p.mother not in ids:
                    raise ValueError(f"Unknown mother id '{p.mother}' for person '{p.id}'.")
                # Optional but recommended: sex consistency
                m = people_by_id[p.mother]
                if m.sex == "M":
                    raise ValueError(f"Person '{p.mother}' is male but used as mother of '{p.id}'.")

            if p.father:
                if p.father not in ids:
                    raise ValueError(f"Unknown father id '{p.father}' for person '{p.id}'.")
                # Optional but recommended: sex consistency
                f = people_by_id[p.father]
                if f.sex == "F":
                    raise ValueError(f"Person '{p.father}' is female but used as father of '{p.id}'.")

            if p.mother == p.id or p.father == p.id:
                raise ValueError(f"Person '{p.id}' cannot be their own parent.")

        return self


class ComputeRequest(BaseModel):
    pedigree: PedigreeIn
    mother_id: str
    father_id: str
    target_label: Optional[str] = "child"


class PosteriorOut(BaseModel):
    AA: float
    Aa: float
    aa: float


class PersonEvidenceOut(BaseModel):
    phenotype: Phenotype
    carrier_test: CarrierTest


class ComputeResponse(BaseModel):
    child_distribution: PosteriorOut
    p_child_affected: float
    p_child_carrier: float
    p_child_unaffected: float
    mother_posterior: PosteriorOut
    father_posterior: PosteriorOut
    posteriors: Dict[str, PosteriorOut]
