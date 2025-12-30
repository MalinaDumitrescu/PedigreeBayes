from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware

from models.models import ComputeRequest, ComputeResponse, PosteriorOut
from engine.engine import Person, infer_posteriors, child_distribution

app = FastAPI(title="PedigreeRisk – Autosomal Recessive (Soft Evidence + HW Prior)")

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],  # e.g. ["http://localhost:5173"]
    allow_credentials=False,
    allow_methods=["*"],
    allow_headers=["*"],
)

def to_posterior_out(d: dict) -> PosteriorOut:
    return PosteriorOut(AA=d["AA"], Aa=d["Aa"], aa=d["aa"])

@app.post("/api/compute", response_model=ComputeResponse)
def compute(req: ComputeRequest) -> ComputeResponse:
    pedigree = req.pedigree

    people_list = [
        Person(
            id=p.id,
            phenotype=p.phenotype,
            carrier_test=p.carrier_test,
            mother=p.mother,
            father=p.father
        )
        for p in pedigree.people
    ]

    try:
        post = infer_posteriors(
            people_list=people_list,
            prior_mode=pedigree.prior.mode,
            prior_value=pedigree.prior.value,
        )
    except ValueError as e:
        # e.g. invalid carrier_freq for HW, cycle in pedigree, no consistent assignments
        raise HTTPException(status_code=400, detail=str(e))

    if req.mother_id not in post or req.father_id not in post:
        raise HTTPException(
            status_code=400,
            detail="mother_id or father_id not found in pedigree people list."
        )

    child = child_distribution(post[req.mother_id], post[req.father_id])

    return ComputeResponse(
        child_distribution=to_posterior_out(child),
        p_child_affected=child["aa"],
        p_child_carrier=child["Aa"],
        p_child_unaffected=child["AA"],
        mother_posterior=to_posterior_out(post[req.mother_id]),
        father_posterior=to_posterior_out(post[req.father_id]),
        posteriors={pid: to_posterior_out(p) for pid, p in post.items()},
    )
