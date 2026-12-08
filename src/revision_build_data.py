"""Assemble data/queries_2019_2025.json from the per-year extraction records.

Each file data/raw_v2/<year>.txt holds one line per query, as read from the
DatenBrowser Info register, followed by the register lines of the primary cohort
query (A02):

    id|n|age_n x16|male %|LOS mean|LOS SD|PCCL 0-6 %|extracted at|filters
    id|S|extracted at|filters                      (below the display threshold)
    SDX code:episodes:mentions ... | PROC code:episodes:mentions ...
    PDX code:episodes:mentions ...                 (principal diagnoses, optional)

The filter field records the form state asserted before each query was run:
number of principal-diagnosis codes; secondary diagnoses; procedures; further
procedures; discharge reasons.
"""
import json
import os

from revision_common import DATA, NATIVE, YEARS

DATASET = {y: "DRG" + y for y in YEARS}
DATASET["2025"] = "DRG2026"  # Datenlieferung DRG 2025, grouped with the 2026 grouper


def parse_reg(s):
    out = []
    for tok in s.split():
        parts = tok.split(":")
        code, f = parts[0], int(parts[1])
        n = int(parts[2]) if len(parts) > 2 and parts[2] else None
        out.append([code, f, n] if n is not None else [code, f])
    return out


def parse_year(path):
    recs, reg = {}, {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith("SDX"):
                sdx, proc = line[3:].split("| PROC")
                reg["sdx"], reg["proc"] = parse_reg(sdx), parse_reg(proc)
                continue
            if line.startswith("PDX"):
                reg["pdx"] = parse_reg(line[3:])
                continue
            p = line.split("|")
            qid = p[0]
            if p[1] == "S":
                filt = p[3].split(";")
                recs[qid] = {"n": None, "suppressed": True, "extracted_at": p[2],
                             "filters": dict(zip(["pdx_codes", "sdx", "proc", "fproc", "discharge"], filt))}
                continue
            n = int(p[1])
            age_n = [int(x) for x in p[2].split(",")]
            assert len(age_n) == len(NATIVE) and sum(age_n) == n, (path, qid)
            filt = p[8].split(";")
            recs[qid] = {"n": n, "suppressed": False, "age_n": age_n,
                         "male_pct": float(p[3]), "los_mean": float(p[4]), "los_sd": float(p[5]),
                         "pccl_pct": [float(x) for x in p[6].split(",")], "extracted_at": p[7],
                         "filters": dict(zip(["pdx_codes", "sdx", "proc", "fproc", "discharge"], filt))}
    if reg:
        recs["A02_registers"] = reg
    return recs


def main():
    out = {"_meta": {
        "source": "InEK DatenBrowser, data publication under section 21 KHEntgG",
        "datasets": DATASET,
        "unit": "discharge episode (no linkage between episodes)",
        "selection_logic": "fields combined with AND; codes within a field combined with OR",
        "suppression": "queries with fewer than four episodes return no table and are stored as suppressed",
        "age_bands": NATIVE,
        "age_counts": "exact integers, from the unrounded age shares delivered to the browser",
        "registers": "secondary-diagnosis, procedure and principal-diagnosis registers of query A02; "
                     "[code, episodes, mentions]; codes with fewer than five episodes are not listed; "
                     "only codes relevant to the analysis are retained",
        "query_definitions": "metadata/query_manifest_v2.csv",
        "notes": ["Discharge reason 29 (regular end of treatment, transferred while ventilated) is not part "
                  "of the 2019 catalogue; the 2019 transfer queries (A04, E04, PSTR, PGTR, PGSTR, HTR) "
                  "therefore use reasons 06 and 08 only. The filters field of each record gives the "
                  "selection actually applied."]},
        "years": {}}
    for y in YEARS:
        path = os.path.join(DATA, "raw_v2", y + ".txt")
        out["years"][y] = parse_year(path)
    with open(os.path.join(DATA, "queries_2019_2025.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print("written", {y: len(v) for y, v in out["years"].items()})


if __name__ == "__main__":
    main()
