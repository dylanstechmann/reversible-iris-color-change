"""Drive the local regen-workbench research desk over its same-origin JSON API."""
import json, sys, time, urllib.request

BASE = "http://127.0.0.1:8092"


def call(path, data=None):
    req = urllib.request.Request(
        BASE + path,
        data=None if data is None else json.dumps(data).encode(),
        headers={"Content-Type": "application/json", "Origin": BASE},
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read())


def submit(payload):
    import urllib.error
    for _ in range(120):
        try:
            return call("/api/jobs", payload)
        except urllib.error.HTTPError as e:
            body = e.read().decode()
            if "Queue is full" in body:
                time.sleep(3)
                continue
            raise RuntimeError(body)
    raise RuntimeError("queue stuck")


def wait(run_id, timeout=240):
    t = time.time()
    while time.time() - t < timeout:
        r = call(f"/api/run/{run_id}")
        if r.get("status") not in ("queued", "running"):
            return r
        time.sleep(2)
    return {"status": "timeout", "id": run_id}


BLUEPRINT = {
    "title": "Reversible iris pigment suppression: local vs systemic melanin inhibition",
    "area": "Reversible cosmetic iris pigmentation",
    "query": "iris melanocyte melanin synthesis inhibition tyrosinase MC1R reversible",
    "question": "Which molecular targets and chemotypes could lower stromal-iris melanin content reversibly, by (a) iris-local delivery (eyedrop, oral, gene-targeting, or an iris-selective subcutaneous peptide) or (b) systemic 'anti-melanotan' inhibition that incidentally reaches the iris?",
    "who": "Human iridial stromal melanocytes first; cultured human melanocytes (MNT-1, primary donors) and 3D pigmented tissue as proxies; pigmented animal models kept separate.",
    "what": "Tyrosinase/TYRP1/DCT catalysis, MC1R-cAMP-PKA-CREB-MITF signalling (agonist vs antagonist/inverse agonist), OCA2/TPC2/SLC45A2 melanosome ion homeostasis, HERC2-OCA2 enhancer, melanosome maturation/PMEL, and melanin-binding pharmacokinetics.",
    "where": "Iris stroma and anterior border layer (not iris pigment epithelium); compare skin/hair/choroid for off-target and safety.",
    "when": "Months-to-years suppression of new pigment plus slow melanin turnover; separate rates of synthesis suppression, melanosome retention and repigmentation after withdrawal.",
    "why": "Iris colour tracks stromal melanin amount; production-down strategies that spare melanocyte survival are the only plausible reversible class. Cytotoxic (melanocytotoxic) or permanently editing routes defeat reversibility.",
    "how": "Rank chemotypes by mechanism, reversibility, ocular delivery route and systemic safety liabilities; compute RDKit descriptors for permeability, enumerate analog neighbourhoods, and audit source evidence; no dosing, no clinical use.",
    "falsifier": "Free, active compound at iris melanocytes cannot be reached at inhibitory concentrations without intraocular toxicity; or melanin loss is not reversible; or suppression of new synthesis cannot measurably change a pre-formed melanosome pool within a plausible time.",
    "desired_changes": "Theoretical hypothesis generation only. Preserve melanocyte viability and UV photoprotection, avoid permanent genomic change as a default, and keep every claim tagged by evidence tier.",
}

SEARCHES = [
    ("mc1r_antagonist", "melanocortin 1 receptor antagonist inverse agonist agouti signaling protein pigmentation inhibition"),
    ("tyrosinase_thiamidol", "thiamidol human tyrosinase inhibitor clinical hyperpigmentation reversible"),
    ("iris_melanocyte", "iris melanocyte melanogenesis eye colour latanoprost iris pigmentation mechanism"),
    ("oca2_herc2", "HERC2 OCA2 enhancer rs12913913 blue eye colour CRISPR melanocyte expression"),
    ("melanin_binding_pk", "melanin binding drug uveal tract accumulation ocular pharmacokinetics iris ciliary body"),
    ("mitf_inhibitor", "MITF inhibitor depigmenting small molecule melanocyte"),
    ("cbd103_defensin", "beta-defensin 3 CBD103 melanocortin 1 receptor antagonist black coat"),
    ("tranexamic_oral", "oral tranexamic acid melasma randomized trial pigmentation"),
    ("sustained_release_eye", "intracameral sustained release implant anterior chamber drug delivery iris"),
    ("crispri_tyr", "CRISPR interference TYR MITF knockdown melanocyte reversible pigment"),
    ("agrp_selective_mc1r", "selective MC1R antagonist peptide AgRP fragment SHU9119 MC1R antagonism"),
    ("tpc2_oca2", "TPC2 melanin pigmentation OCA2 lysosomal channel melanosome pH eye colour"),
]

COMPOUNDS = [
    "thiamidol", "4-butylresorcinol", "hydroquinone", "phenylthiourea", "tranexamic acid",
    "kojic acid", "deoxyarbutin", "afamelanotide", "melanotan II", "SHU9119",
    "azelaic acid", "cysteamine", "isobutylamido thiazolyl resorcinol", "monobenzone",
]

if __name__ == "__main__":
    out = {}
    bp = call("/api/blueprints", BLUEPRINT)
    out["blueprint"] = bp
    bid = bp["id"]
    print("blueprint", bid)
    runs = {}
    for key, q in SEARCHES:
        r = submit({"kind": "search", "blueprint_id": bid, "query": q,
                               "providers": ["pubmed", "europepmc", "openalex"], "limit": 8})
        runs[key] = r["id"]
    for name in COMPOUNDS:
        r = submit({"kind": "compound", "blueprint_id": bid, "name": name})
        runs["compound:" + name] = r["id"]
    out["runs"] = runs
    json.dump(out, open(sys.argv[1], "w"), indent=1)
