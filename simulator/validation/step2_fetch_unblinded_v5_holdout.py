"""
STEP 2 OF V5 EXTERNAL VALIDATION: SINGLE-SHOT UNBLINDING (POST-LOCK ONLY!)
==========================================================================
1. Cryptographically verifies `V5_EXTERNAL_HOLDOUT_LOCK.json` BEFORE making any
   ClinicalTrials.gov v2 `resultsSection` API call (fails if lock missing or tampered).
2. Fetches complete official ClinicalTrials.gov v2 baseline characteristics and
   outcome measures for all 5 locked untouched Phase 3 RA trials.
3. Saves the raw official unblinded extract to `v5_unblinded_ctgov_official.json`
   and prints a clean summary of every DAS28, Erosion, JSN, mTSS, and Remission table.
"""

import json
import os
import sys
import requests

V5_DIR = r"E:\workFolder6\research6_first_principles_ra\v5_mechanistic_validation"
LOCK_JSON = os.path.join(V5_DIR, "V5_EXTERNAL_HOLDOUT_LOCK.json")
OUT_JSON = os.path.join(V5_DIR, "v5_unblinded_ctgov_official.json")
sys.path.insert(0, V5_DIR)

from v5_governance_guard import verify_v5_lock_integrity


def main():
    # HARD GATE: Must verify untampered pre-unblinding SHA-256 lock first!
    lock = verify_v5_lock_integrity(LOCK_JSON)
    print(f"PRE-UNBLINDING LOCK VERIFIED ({lock['created_utc']})")
    print(f"  Simulator SHA-256:   {lock['simulator_sha256']}")
    print(f"  Predictions SHA-256: {lock['predictions_sha256']}\n")

    extracted = {}
    for spec in lock["holdout_trials_spec"]:
        nct = spec["nct_id"]
        url = f"https://clinicaltrials.gov/api/v2/studies/{nct}"
        r = requests.get(url, timeout=30)
        r.raise_for_status()
        data = r.json()
        ps = data.get("protocolSection", {})
        ident = ps.get("identificationModule", {})
        rs = data.get("resultsSection", {})
        refs = ps.get("referencesModule", {}).get("references", [])

        # Extract baseline DAS28 / Sharp
        bc = rs.get("baselineCharacteristicsModule", {})
        bl_groups = {g["id"]: g.get("title", "") for g in bc.get("groups", [])}
        bl_measures = []
        for m in bc.get("measures", []):
            title = m.get("title", "")
            tl = title.lower()
            if any(k in tl for k in ("das28", "das-28", "das 28", "sharp", "mtss", "erosion", "narrow", "jsn")):
                vals = {}
                for cls in m.get("classes", []):
                    for cat in cls.get("categories", []):
                        for meas in cat.get("measurements", []):
                            gt = bl_groups.get(meas.get("groupId", ""), meas.get("groupId", ""))
                            key = " / ".join(x for x in [cls.get("title", ""), cat.get("title", ""), gt] if x)
                            vals[key] = f"{meas.get('value', '')} (sp:{meas.get('spread', '')})"
                bl_measures.append({"title": title, "unit": m.get("unitOfMeasure", ""), "values": vals})

        # Extract all relevant clinical outcomes
        om = rs.get("outcomeMeasuresModule", {})
        outcomes = []
        for m in om.get("outcomeMeasures", []):
            title = m.get("title", "")
            tl = title.lower()
            if any(k in tl for k in ("das28", "das-28", "das 28", "sharp", "mtss", "erosion", "narrow", "jsn", "remission", "acr50")):
                og = {g["id"]: g.get("title", "") for g in m.get("groups", [])}
                denoms = {}
                for d in m.get("denoms", []):
                    for c in d.get("counts", []):
                        denoms[og.get(c["groupId"], c["groupId"])] = c.get("value", "")
                rows = []
                for cls in m.get("classes", []):
                    for cat in cls.get("categories", []):
                        for meas in cat.get("measurements", []):
                            rows.append({
                                "class": cls.get("title", ""),
                                "cat": cat.get("title", ""),
                                "group": og.get(meas.get("groupId", ""), meas.get("groupId", "")),
                                "val": meas.get("value", ""),
                                "spread": meas.get("spread", ""),
                            })
                outcomes.append({
                    "type": m.get("type", ""),
                    "title": title,
                    "timeFrame": m.get("timeFrame", ""),
                    "unit": m.get("unitOfMeasure", ""),
                    "denoms": denoms,
                    "rows": rows,
                })

        extracted[nct] = {
            "trial_name_locked": spec["trial_name"],
            "acronym": ident.get("acronym", ""),
            "orgStudyId": ident.get("orgStudyIdInfo", {}).get("id", ""),
            "pmids": [ref.get("pmid") for ref in refs if ref.get("pmid")],
            "baseline_measures": bl_measures,
            "outcomes": outcomes,
        }
        print(f"=== {nct} | {ident.get('acronym','')} ({ident.get('orgStudyIdInfo',{}).get('id','')}) ===")
        for b in bl_measures:
            print(f"  BL: {b['title']}: {b['values']}")
        for o in outcomes:
            print(f"  [{o['type']}] {o['title']} | TF: {o['timeFrame']} | Unit: {o['unit']}")
            print(f"     Denoms: {o['denoms']}")
            for row in o["rows"][:18]:
                lbl = " / ".join(x for x in [row["class"], row["cat"], row["group"]] if x)
                print(f"     {lbl}: {row['val']} (sp:{row['spread']})")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(extracted, f, indent=2)
    print(f"\nSaved full official unblinded extract to {OUT_JSON}")


if __name__ == "__main__":
    main()
