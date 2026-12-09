"""Command-line entry point for the CSV bridge and report writer."""

import argparse
import json
from pathlib import Path

import pandas as pd

from .audit import audit
from .bridge import command_predictor, read_expression


def main(argv=None):
    parser = argparse.ArgumentParser(description="Audit single-sample prediction invariance.")
    parser.add_argument("--expression",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--anchor",action="append")
    parser.add_argument("--peer-count",type=int,help="Default is 30 peers, capped at one less than the sample count.")
    parser.add_argument("--bootstrap",type=int,default=2000)
    parser.add_argument("--seed",type=int,default=261204)
    parser.add_argument("--metadata",type=Path,help="CSV with sample_id and optional group and patient_id fields.")
    parser.add_argument("--composition-repeats",type=int,default=20)
    parser.add_argument("--feature-probe")
    parser.add_argument("--timeout",type=float,default=60)
    parser.add_argument("--predictor",nargs=argparse.REMAINDER,required=True,
                        help="Place last. Supply executable and arguments, including {input} and {output}.")
    args = parser.parse_args(argv)
    report = args.out/"n1_audit_report.json"
    summary = args.out/"n1_audit_summary.csv"
    if report.exists() or summary.exists():
        parser.error("Output files already exist. Use another output directory.")
    try:
        x = read_expression(args.expression)
        meta = (pd.read_csv(args.metadata,dtype=str,keep_default_na=False).replace("",pd.NA).set_index("sample_id")
                if args.metadata else pd.DataFrame())
        args.out.mkdir(parents=True,exist_ok=True)
        predict = command_predictor(args.predictor,timeout=args.timeout,work_dir=args.out)
        result = audit(x,predict,anchors=args.anchor,peer_count=args.peer_count,
                       groups=meta.get("group"),patients=meta.get("patient_id"),bootstrap=args.bootstrap,
                       seed=args.seed,composition_repeats=args.composition_repeats,feature_probe=args.feature_probe)
    except (ValueError,TypeError,OSError,RuntimeError,KeyError) as err:
        parser.exit(2,f"n1-audit: {err}\n")
    data = dict(verdict=result.verdict,coverage_status=result.coverage_status,parameters=result.parameters,
                summary=json.loads(result.summary.to_json(orient="records",double_precision=15)))
    with summary.open("x",encoding="utf-8",newline="") as h:
        result.summary.to_csv(h,index=False)
    with report.open("x",encoding="utf-8",newline="\n") as h:
        json.dump(data,h,ensure_ascii=False,indent=2,allow_nan=False)
        h.write("\n")
    return 0
