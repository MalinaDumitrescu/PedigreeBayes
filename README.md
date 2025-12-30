# PedigreeBayes

### Autosomal Recessive Genetic Risk Calculator

PedigreeRisk is a small experimental project that estimates the genetic risk of an autosomal recessive disease in a family, based on pedigree structure, population assumptions, and incomplete or uncertain evidence.

The project is **educational and exploratory**.
It is **not a medical diagnostic tool**.

---

## What it does

Given:

* a family tree (parents, grandparents, siblings, uncles, cousins)
* phenotype information (unaffected, suspected affected, confirmed affected)
* optional carrier test results
* a population prior (carrier frequency or disease prevalence)

the system computes:

* posterior genotype probabilities (`AA`, `Aa`, `aa`) for each person
* the probability that a child of two selected parents is:

  * affected (`aa`)
  * a carrier (`Aa`)
  * unaffected (`AA`)

Inference is exact (no simulation), by enumerating all genotype combinations consistent with the pedigree.

---

## Genetic model

Assumptions:

* single-gene **autosomal recessive** inheritance
* two alleles: `A` (normal), `a` (disease)
* genotypes:

  * `AA` → unaffected
  * `Aa` → carrier
  * `aa` → affected
* Mendelian transmission
* no de novo mutations or population stratification

Country or ethnicity (e.g. Germany) does not change the math directly — it only affects which population prior is reasonable.

For more understanding on this topic check this:https://en.wikipedia.org/wiki/Genetic_disorder#Autosomal_dominant
<img width="1600" height="1418" alt="image" src="https://github.com/user-attachments/assets/5863f7b3-7f7e-426f-bce3-c3b5058e2791" />

---

## Population prior (Hardy–Weinberg)

The user must choose one of the following:

### Carrier frequency (P(Aa)) (recommended)

You specify how common carriers are in the population (e.g. `0.02 = 2%`).

The engine derives the full genotype distribution using Hardy–Weinberg equilibrium.

Valid range: `0 < P(Aa) < 0.5`

### Disease prevalence (P(aa))

You specify how common affected individuals are (e.g `0.0001 = 0.01%`).

The engine derives allele frequencies via:

* `q² = P(aa)`
* `q = sqrt(P(aa))`
* `p = 1 − q`

For more understanding on this topic check this: https://en.wikipedia.org/wiki/Hardy%E2%80%93Weinberg_principle
<img width="1600" height="1513" alt="image" src="https://github.com/user-attachments/assets/36be70f1-b426-4bf1-925c-7c4c64fd00cc" />
<img width="1024" height="536" alt="image" src="https://github.com/user-attachments/assets/88ec8666-9457-403a-8233-4e991587cb9b" />
<img width="1280" height="720" alt="image" src="https://github.com/user-attachments/assets/ca43e61a-2f38-4843-8fd2-47a8f30b889e" />

---

## Soft evidence (design choice)

Phenotypes and tests are treated as **probabilistic evidence**, not hard constraints:

* “confirmed affected” strongly favors `aa`, but does not force it
* “unaffected” strongly disfavors `aa`, but allows rare exceptions
* carrier tests are imperfect

This keeps the model realistic, numerically stable, and extensible.

---

## How inference works

1. Validate the pedigree graph (no cycles, parents must exist)
2. Assign population priors to all individuals
3. Enumerate all genotype combinations (`3^N`)
4. Weight each assignment using:

   * genotype priors
   * phenotype likelihoods
   * carrier test likelihoods
   * Mendelian transmission
5. Normalize to obtain posterior probabilities

Exact Bayesian inference.

---

## Architecture

### Backend

* Python + FastAPI
* Pydantic input validation
* Deterministic inference engine (no ML)

Endpoint:

```
POST /api/compute
```

Returns posterior genotype distributions for all individuals and the computed child risk.

### Frontend

* Single `index.html`
* Plain JavaScript
* Preset buttons for building pedigrees
* Live JSON preview (debug)
* Language support (EN / DE)

(a bit crowded and not best practice, but for a MVP it should be ok... I hope :')

---

## Example scenario

Typical use case:

* family from Germany
* maternal uncle confirmed affected
* parents unaffected
* no carrier tests available
* population carrier frequency assumed (e.g. 2%)
* 
<img width="1903" height="974" alt="Screenshot 2025-12-30 173638" src="https://github.com/user-attachments/assets/c3954612-4967-4abb-bbdf-10b32d608e8b" />
<img width="1916" height="975" alt="Screenshot 2025-12-30 173737" src="https://github.com/user-attachments/assets/f3e2e6c5-866a-4a48-b0c5-e22e9a0f7d36" />
<img width="1913" height="971" alt="Screenshot 2025-12-30 173831" src="https://github.com/user-attachments/assets/99270383-dc0f-456f-9b20-a6b95093fd1b" />


The system correctly increases the mother’s carrier probability due to family history and computes the resulting child risk.

---

## Limitations

* autosomal recessive only
* single-gene model
* no X-linked, dominant, or mitochondrial diseases
* no age-of-onset modeling
* exact inference becomes slow for large pedigrees (> ~15 people)

(These limitations are intentional for now)

---

## Disclaimer

This project is for **educational purposes only**.
It is **not** a medical device and must not be used for clinical decision-making.
PedigreeRisk was built to explore how classical genetics, Hardy–Weinberg equilibrium, and Bayesian inference interact in realistic family scenarios.

No AI, no machine learning, just explicit probability theory.

