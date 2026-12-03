"""Parse fastVEP JSON output into the benchmark's standard formats.

fastVEP emits SO terms, not MAF classes, so `so_to_maf` maps them to
Variant_Classification exactly as the vep-rs parser does -- the same mapping for
both engines, so a class difference between them is an engine difference. That
mapping needs the VCF-shaped alleles (`ATGG`/`A`), not the MAF-shaped ones the
var_key carries (`TGG`/`-`), because an in-frame indel is decided on their
length difference; `--vcf` supplies them.

fastVEP (github.com/Huang-lab/fastVEP) is run twice on the same VCF:
  pick.json  --pick  -> one chosen transcript per variant (Benchmark 2: pick)
  all.json   (none)  -> every overlapping transcript (Benchmark 1: completeness)

This script converts:
  pick.json -> data/tools/fastvep/annotations.parquet   (STD_FIELDS, one/variant)
  all.json  -> data/tools/fastvep/all_transcripts.parquet (long: var_key,transcript,...)

The VCF ID column carries the var_key, echoed back as JSON `id`, so output joins
straight to truth with no coordinate re-derivation.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import (  # noqa: E402
    STD_FIELDS,
    STD_FIELDS_OPTIONAL,
    hgvsp_to_short,
    strip_protein_prefix,
    strip_transcript_version,
)
from so_to_maf import to_maf_class  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent.parent
DIR = ROOT / "data" / "tools" / "fastvep"


def protein_position(tc: dict) -> str:
    s, e = tc.get("protein_start"), tc.get("protein_end")
    if s is None:
        return ""
    if e is not None and e != s:
        return f"{s}-{e}"
    return str(s)


def vcf_alleles(path: Path) -> dict[str, tuple[str, str]]:
    """var_key -> (REF, ALT) from the input VCF, whose ID column is the var_key."""
    out: dict[str, tuple[str, str]] = {}
    with path.open() as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) > 4:
                out[f[2]] = (f[3], f[4])
    return out


def tc_to_std(var_key: str, tc: dict, alleles: dict[str, tuple[str, str]]) -> dict:
    ref, alt = alleles.get(var_key, ("", ""))
    consequence = "&".join(tc.get("consequence_terms", []) or [])
    return {
        "var_key": var_key,
        "hugo_symbol": tc.get("gene_symbol", "") or "",
        "transcript_id": strip_transcript_version(tc.get("transcript_id", "") or ""),
        "transcript_id_versioned": tc.get("transcript_id", "") or "",
        "consequence": consequence,
        "variant_classification": to_maf_class(
            consequence, ref, alt, tc.get("biotype", "") or ""
        ),
        "hgvsc": strip_protein_prefix(tc.get("hgvsc", "") or ""),
        "hgvsp": strip_protein_prefix(tc.get("hgvsp", "") or ""),
        "hgvsp_short": hgvsp_to_short(tc.get("hgvsp", "") or ""),
        "protein_position": protein_position(tc),
        "codons": tc.get("codons", "") or "",
    }


def load_json(path: Path) -> list[dict]:
    txt = path.read_text().strip()
    if not txt:
        return []
    try:
        d = json.loads(txt)
        return d if isinstance(d, list) else [d]
    except json.JSONDecodeError:
        return [json.loads(ln) for ln in txt.splitlines() if ln.strip()]


def build_pick(pick_json: Path, alleles: dict[str, tuple[str, str]]) -> pd.DataFrame:
    rows = []
    for r in load_json(pick_json):
        key = r.get("id", "")
        tcs = r.get("transcript_consequences") or []
        if tcs:
            rows.append(tc_to_std(key, tcs[0], alleles))
        else:
            # No transcript overlap: record the variant as annotated-but-no-tx,
            # keeping the most-severe consequence for the consequence metric.
            rows.append(
                {
                    **{f: "" for f in STD_FIELDS + STD_FIELDS_OPTIONAL},
                    "var_key": key,
                    "consequence": r.get("most_severe_consequence", "") or "",
                }
            )
    return pd.DataFrame(rows)[STD_FIELDS + STD_FIELDS_OPTIONAL]


def build_all(all_json: Path, alleles: dict[str, tuple[str, str]]) -> pd.DataFrame:
    rows = []
    for r in load_json(all_json):
        key = r.get("id", "")
        for tc in r.get("transcript_consequences") or []:
            rows.append(tc_to_std(key, tc, alleles))
    return pd.DataFrame(rows)[STD_FIELDS + STD_FIELDS_OPTIONAL]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pick", default=str(DIR / "pick.json"))
    ap.add_argument("--all", default=str(DIR / "all.json"))
    ap.add_argument("--outdir", default=str(DIR))
    ap.add_argument(
        "--vcf",
        default=str(DIR.parent / "vep_rs" / "input.vcf"),
        help="the VCF fastVEP was run on; its ID column is the var_key and its "
        "REF/ALT give the alleles the MAF class mapping needs",
    )
    args = ap.parse_args()
    alleles = vcf_alleles(Path(args.vcf))
    if not alleles:
        sys.exit(f"no variants read from {args.vcf}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    pick = build_pick(Path(args.pick), alleles)
    pick.to_parquet(outdir / "annotations.parquet", index=False)
    print(f"wrote {outdir/'annotations.parquet'}  ({len(pick):,} variants)")

    allt = build_all(Path(args.all), alleles)
    allt.to_parquet(outdir / "all_transcripts.parquet", index=False)
    n_var = allt["var_key"].nunique()
    print(
        f"wrote {outdir/'all_transcripts.parquet'}  "
        f"({len(allt):,} transcript rows across {n_var:,} variants)"
    )


if __name__ == "__main__":
    main()
