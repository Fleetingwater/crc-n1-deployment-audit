import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

_PKG_ROOT = Path(__file__).resolve().parents[1]
if str(_PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(_PKG_ROOT))

from n1_audit import audit


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.frame = pd.DataFrame([[0.0,1,2,3,4,5],[1.0,2,1,4,5,0]],
                                  index=["g","h"],columns=list("abcdef"))

    def test_anchor_preserved_and_peer_variance_doubled(self):
        inputs = []

        def remember(frame):
            inputs.append(frame)
            return frame.loc["g"].gt(frame.loc["h"])

        result = audit(self.frame,remember,peer_sets={"a":["b","c","d"]},bootstrap=10)
        normal, singleton, shifted, scaled, reordered = inputs
        self.assertTrue(all(f["a"].equals(normal["a"]) for f in inputs))
        self.assertTrue(singleton.columns.equals(pd.Index(["a"])))
        np.testing.assert_allclose(shifted.iloc[:,1:],normal.iloc[:,1:]+2)
        np.testing.assert_allclose(scaled.iloc[:,1:].mean(1),normal.iloc[:,1:].mean(1))
        np.testing.assert_allclose(scaled.iloc[:,1:].var(1),normal.iloc[:,1:].var(1)*2)
        self.assertEqual(reordered.columns.tolist(),normal.columns[::-1].tolist())
        self.assertEqual(result.verdict,"PASS_TRUE_N1")

    def test_composition_bootstrap_clusters_anchors(self):
        groups = pd.Series(["first"]*3+["second"]*3,index=self.frame.columns)
        patients = pd.Series(["P1","P1","P2","P3","P4","P5"],index=self.frame.columns)

        def biased(frame):
            return frame.loc["g"]>frame.loc["g"].mean()

        result = audit(self.frame,biased,anchors=["a","b","d"],peer_count=2,groups=groups,
                       patients=patients,composition_repeats=4,bootstrap=30)
        row = result.summary.set_index("test").loc["composition_drift"]
        self.assertEqual((row.comparisons,row.patients),(12,2))
        self.assertEqual(result.verdict,"FAIL_BATCH_DEPENDENT")

    def test_fragility_and_uninformative_no_calls(self):
        batch_peers = {"a":["b","c"]}

        def fragile(frame):
            ready = frame.shape[1]==1 or frame.loc["g"].nunique()>1
            return pd.Series("call" if ready else pd.NA,index=frame.columns)

        result = audit(self.frame,fragile,peer_sets=batch_peers,feature_probe="g",bootstrap=10)
        self.assertEqual(result.verdict,"FAIL_SINGLE_FEATURE_FRAGILITY")
        result = audit(self.frame,lambda f:pd.Series(pd.NA,index=f.columns),
                       peer_sets=batch_peers,bootstrap=10)
        self.assertIsNone(result.verdict)
        self.assertTrue(result.summary.hard_flip.isna().all())
        with self.assertRaisesRegex(ValueError,"IDs must match"):
            audit(self.frame,lambda f:pd.Series([],dtype=float),peer_sets=batch_peers,bootstrap=10)

    def test_cli_python_bridge(self):
        with TemporaryDirectory(prefix="n1-cli-test-",dir=os.environ.get("N1_AUDIT_TEST_TMP")) as temp:
            root = Path(temp)
            x, command, output = root/"x.csv",root/"predict.py",root/"result"
            self.frame.to_csv(x,index_label="gene")
            command.write_text(
                "import csv, sys\n"
                "with open(sys.argv[1], newline='') as f: ids=next(csv.reader(f))[1:]\n"
                "with open(sys.argv[2], 'w', newline='') as f:\n"
                "    w=csv.writer(f); w.writerow(['sample_id','label'])\n"
                "    w.writerows((i,'01') for i in reversed(ids))\n",
                encoding="utf-8",
            )
            args = [sys.executable,"-B","-m","n1_audit","--expression",str(x),"--out",str(output),
                    "--peer-count","2","--anchor","a","--bootstrap","10","--predictor",
                    sys.executable,"-B",str(command),"{input}","{output}"]
            env = os.environ.copy()
            env["PYTHONPATH"] = str(_PKG_ROOT) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
            subprocess.run(args,check=True,capture_output=True,text=True,env=env)
            result = json.loads((output/"n1_audit_report.json").read_text(encoding="utf-8"))
            self.assertEqual(result["verdict"],"PASS_TRUE_N1")
            self.assertEqual(len(pd.read_csv(output/"n1_audit_summary.csv")),4)

    @unittest.skipUnless(os.environ.get("N1_AUDIT_MVP"),"frozen U-CAN integration input is optional")
    def test_ucan_frozen_20_anchors(self):
        project = Path(os.environ["N1_AUDIT_MVP"]).resolve()
        sys.path.insert(0,str(project/"scripts"))
        from stress_common import EX, GPS, fit_cut, get_data, score_fixed_pairs, votes

        x, _ = get_data("UCAN")
        plans = pd.read_csv(project/"data_manifest/work/unit_plan_r.csv")
        assert plans.anchor.nunique()==20 and len(plans)==60 and x.shape[1]==639
        out = []
        for name in ["3-GPS","ColoGuideEx"]:
            if name=="3-GPS":
                genes = list(dict.fromkeys(g for a,b,_ in GPS for g in (a,b)))

                def predict(frame):
                    labels, _ = score_fixed_pairs("3-GPS",frame)
                    return pd.Series(np.where(labels<0,np.nan,labels),index=frame.columns)
            else:
                genes = EX["high"]+EX["low"]
                upper = np.array([g in EX["high"] for g in genes])

                def predict(frame):
                    if frame.shape[1]<2:
                        return pd.Series(np.nan,index=frame.columns)
                    values = frame.loc[genes].T.to_numpy()
                    labels, _ = votes(values,fit_cut(values,upper),upper,EX["votes"])
                    return pd.Series(np.where(labels<0,np.nan,labels),index=frame.columns)

            for count, definitions in plans.groupby("peer_n"):
                sets = {x.columns[row.column-1]:[x.columns[int(i)-1] for i in row.peers.split("|")]
                        for row in definitions.itertuples()}
                result = audit(x.loc[genes],predict,peer_sets=sets,peer_count=int(count))
                expected = "PASS_TRUE_N1" if name=="3-GPS" else "FAIL_BATCH_DEPENDENT"
                self.assertEqual(result.verdict,expected)
                self.assertEqual(len(result.comparisons),80)
                if name=="3-GPS":
                    self.assertEqual(result.summary.hard_flip_events.sum(),0)
                out.append(result.summary.assign(model=name,peer_n=count,verdict=result.verdict))

        summary = pd.concat(out,ignore_index=True)
        cols = ["model","peer_n","test","comparisons","jointly_called","hard_flip_events","status_transition_events","verdict"]
        print("\n"+summary[cols].to_string(index=False))
        if dest := os.environ.get("N1_AUDIT_OUT"):
            path = Path(dest)
            content = summary.loc[:,cols+[c for c in summary if c not in cols]].to_csv(index=False)
            if path.exists():
                self.assertEqual(path.read_text(encoding="utf-8"),content.replace("\r\n","\n"))
            else:
                with path.open("x",encoding="utf-8",newline="") as h:
                    h.write(content)


if __name__=="__main__":
    unittest.main()
