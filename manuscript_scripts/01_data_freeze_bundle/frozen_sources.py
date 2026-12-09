"""Exact text, version and row provenance for the four frozen input directories."""
from collections import OrderedDict
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]
PROJECT=ROOT.parent
P1=os.environ.get("CRC_AUDIT_STAGE1_DIR","data/stage1_audit")
P1B=os.environ.get("CRC_AUDIT_PATCH_DIR","data/patch_audit")
P2=os.environ.get("CRC_AUDIT_PREP_DIR","data/protocol_prep")
QC=os.environ.get("CRC_AUDIT_QC_DIR","data/qc_summary")
ALLOWED={P1,P1B,P2,QC}
PROV=("source_file","source_row_or_key")
IDENTITY=("record_set","record_id")
RETIRED=re.compile("|".join([
    "para"+"dox","col"+"lapse","misclassification[ _-]+cost","real[ _-]+world","silent[ _-]+failure",
]),re.I)
NUMBER=re.compile(r"[+-]?(?:0|[1-9]\d*)(?:\.\d+)?(?:[Ee][+-]?\d+)?\Z")


class Sources:
    def __init__(self):
        self.cache={}
        self.fingerprints={}

    def raw(self,source):
        source=str(source).replace("\\","/")
        path=PROJECT/source
        assert source.split("/",1)[0] in ALLOWED and path.resolve().is_relative_to(PROJECT)
        if source not in self.cache:
            self.cache[source]=path.read_bytes()
            b=self.cache[source]
            self.fingerprints[source]=(len(b),hashlib.sha256(b).hexdigest())
        return self.cache[source]

    def text(self,source):
        b=self.raw(source)
        if b.startswith((b"\xff\xfe",b"\xfe\xff")):
            return b.decode("utf-16")
        return b.decode("utf-8-sig")

    def json(self,source):
        return json.loads(self.text(source))

    def table(self,source,record_set):
        sep="\t" if source.endswith(".tsv") else ","
        h=io.StringIO(self.text(source),newline="")
        it=csv.DictReader(h,delimiter=sep)
        assert it.fieldnames and len(it.fieldnames)==len(set(it.fieldnames))
        rows=[]
        for i,row in enumerate(it,1):
            assert None not in row and None not in row.values(), (source,i)
            assert all(RETIRED.search(key) is None for key in row),source
            if "record_set" in row or "record_id" in row:
                raise ValueError(f"Unexpected reserved header in {source}")
            rows.append({"record_set":record_set,"record_id":f"{record_set}:{i:04}",
                         **row,"source_file":source,"source_row_or_key":f"record:{i}"})
        return rows

    def keyed(self,source,record_set,key,**values):
        self.raw(source)
        assert not RETIRED.search(key)
        return {"record_set":record_set,"record_id":f"{record_set}:{key}",**values,
                "source_file":source,"source_row_or_key":key}

    def line(self,source,needle):
        txt=self.text(source).splitlines()
        for lineno,line in enumerate(txt,1):
            if needle in line:
                return lineno,line
        raise LookupError((source,needle))

    def inventory(self):
        return [{"source_file":f,"bytes":size,"sha256":digest}
                for f,(size,digest) in sorted(self.fingerprints.items())]


def key(rows,*fields):
    result={}
    for r in rows:
        k=tuple(r[f] for f in fields)
        assert k not in result,(fields,k)
        result[k]=r
    return result


def transform(r,**fields):
    return dict(r,**fields)


def cite(r,*others):
    refs=OrderedDict()
    for z in (r,*others):
        if z is None:
            continue
        files=z["source_file"].split(" | ")
        indices=z["source_row_or_key"].split(" | ")
        assert len(files)==len(indices)
        for f,i in zip(files,indices):
            refs[f,i]=None
    return dict(r,source_file=" | ".join(f for f,_ in refs),source_row_or_key=" | ".join(i for _,i in refs))


def source_fields(row,exclude=()):
    return [f for f in row if f not in (*IDENTITY,*PROV,*exclude)]


def columns(rows):
    order=OrderedDict()
    for r in rows:
        for k in r:
            if k not in PROV:
                order[k]=None
    for k in PROV:
        if any(k in r for r in rows):
            order[k]=None
    return list(order)


def write_csv_text(rows,sep):
    fields=columns(rows)
    out=io.StringIO(newline="")
    w=csv.DictWriter(out,fields,delimiter=sep,lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def write_new(path,text,encoding="utf-8"):
    with path.open("x",encoding=encoding,newline="\n") as out:
        out.write(text)


def validate_terms(rows):
    for r in rows:
        for k,v in r.items():
            if RETIRED.search(k) or (v is not None and RETIRED.search(str(v))):
                raise ValueError(f"Noncurrent wording in {r.get('record_id','data')} field {k!r}.")


def select(rows,**fields):
    return [r for r in rows if all(r.get(k)==v for k,v in fields.items())]
