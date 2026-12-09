from pathlib import Path
import sys

_PKG_ROOT = Path(__file__).resolve().parents[1]
if str(_PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(_PKG_ROOT))

import numpy as np
import pandas as pd

from n1_audit import audit


def predict(frame):
    return frame.loc["gene_a"].gt(frame.loc["gene_b"]).map({True:"high",False:"low"})


if __name__ == "__main__":
    matrix = pd.DataFrame(np.random.default_rng(5).normal(size=(2,12)),
                          index=["gene_a","gene_b"],columns=[f"S{i:02}" for i in range(12)])
    result = audit(matrix,predict,peer_count=5)
    print(result.verdict)
    print(result.summary[["test","comparisons","hard_flip","status_transition"]].to_string(index=False))
