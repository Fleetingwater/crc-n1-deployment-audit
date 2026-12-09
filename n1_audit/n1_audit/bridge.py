"""CSV bridge for user-supplied R and Python predictors."""

from __future__ import annotations

import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import pandas as pd


def read_expression(path: Path) -> pd.DataFrame:
    with path.open(encoding="utf-8-sig",newline="") as handle:
        header = next(csv.reader(handle),None)
    if header is None or len(header)<2 or "" in header[1:] or len(set(header[1:]))!=len(header[1:]):
        raise ValueError("Expression CSV requires unique, nonempty sample IDs.")
    gene = "__n1_gene_id__"
    while gene in header[1:]:
        gene += "_"
    df = pd.read_csv(path,header=0,names=[gene,*header[1:]],keep_default_na=False,dtype={gene:str}).set_index(gene)
    df.index.name = header[0] or None
    if (df.index=="").any():
        raise ValueError("Expression CSV requires nonempty gene IDs.")
    return df


def command_predictor(command, *, timeout=60, work_dir: Path | None = None):
    """Run an argument vector; substitute {input} and {output} with CSV paths."""
    if isinstance(command,str):
        raise ValueError("Pass a command argument vector, not a string.")
    tokens = list(command)
    if not tokens or not any("{input}" in t for t in tokens) or not any("{output}" in t for t in tokens):
        raise ValueError("The command must include both {input} and {output}.")
    if timeout<=0:
        raise ValueError("timeout must be positive.")
    if work_dir is not None:
        work_dir = Path(work_dir).resolve()

    def predict(frame):
        with TemporaryDirectory(prefix="n1-audit-",dir=work_dir) as temp:
            source, output = Path(temp)/"expression.csv", Path(temp)/"predictions.csv"
            frame.to_csv(source,index_label="gene")
            cwd = Path.cwd()
            # Relative paths within the caller's directory also work with R
            # launchers that cannot decode non-ASCII absolute path arguments.
            paths = [p.relative_to(cwd) if p.is_relative_to(cwd) else p for p in (source,output)]
            args = [t.replace("{input}",str(paths[0])).replace("{output}",str(paths[1])) for t in tokens]
            try:
                subprocess.run(args,check=True,shell=False,capture_output=True,timeout=timeout)
            except subprocess.CalledProcessError as err:
                detail = err.stderr.decode(errors="replace").strip()[-1200:]
                raise RuntimeError(f"Predictor exited with code {err.returncode}. {detail}") from err
            except subprocess.TimeoutExpired as err:
                raise RuntimeError(f"Predictor exceeded {timeout} seconds.") from err
            if not output.is_file():
                raise ValueError("Predictor did not create its output CSV.")
            labels = pd.read_csv(output,dtype=str,keep_default_na=False,na_values={"label":[""]})
            if list(labels.columns)!=["sample_id","label"]:
                raise ValueError("Predictor CSV must contain sample_id,label in that order.")
            return labels.set_index("sample_id").label

    return predict
