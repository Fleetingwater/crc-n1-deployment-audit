# N1-Audit

N1-Audit measures changes in a frozen predictor's calls when the other samples in its input batch change. The package takes a numeric gene-by-sample matrix and a predictor that returns one label per sample ID. Use the expression units and feature preprocessing expected by the model.

## Installation and quickstart

```sh
python -m pip install .
python examples/quickstart_demo.py
```

The runtime uses NumPy and pandas. The demo uses synthetic values.

```python
from n1_audit import audit

result = audit(expression, predict_fn, peer_count=10, seed=261204)
print(result.verdict)
print(result.summary)
```

`predict_fn(frame)` returns a pandas Series indexed by the input sample IDs. Represent an explicit no-call as a missing value such as `pd.NA`. Preserve every ID in the result. Set the predictor's random seed and freeze its parameters before auditing.

## CLI for R and Python predictors

```sh
n1-audit --expression expression.csv --out audit_out --peer-count 10 --predictor python predictor.py "{input}" "{output}"
n1-audit --expression expression.csv --out audit_r --peer-count 10 --predictor Rscript predictor.R "{input}" "{output}"
```

Place `--predictor` last. Supply an executable and an argument list. Your script reads the input CSV with gene IDs in its first column, then writes a CSV with columns `sample_id,label`. Use a blank label for a no-call. The command uses the calling user's environment. Run commands you trust. `--timeout` sets the limit for each invocation.

On Windows with an R launcher that cannot decode Unicode absolute path arguments, run from the project directory and use relative predictor and output paths. The bridge supplies relative CSV paths when its scratch files are under the current directory.

The CLI writes `n1_audit_report.json` and `n1_audit_summary.csv`. To inspect a particular sample, pass `--anchor SAMPLE_ID` one or more times. The Python API also accepts a frozen `peer_sets` mapping from anchor to peer IDs.

## Tests and outputs

- `singleton_vs_batch` compares the singleton and the unperturbed batch.
- `peer_shift` adds 2 to each peer value. `peer_scale` multiplies each gene's peer variance by 2 around its peer mean. `column_permutation` reverses the batch columns. These three tests use the same unperturbed batch as the comparator.
- `--metadata` accepts a CSV keyed by `sample_id`. An optional `group` field with two levels runs repeated comparisons of batches drawn from each group. Supply `patient_id` to cluster multiple anchors from one patient. With no mapping, each anchor acts as one patient. Bootstrap intervals resample patient-level rates after within-patient averaging.
- `--feature-probe` sets one measured gene's peer values to the anchor's value. A called-to-uncalled transition under this isolated test is evidence of single-feature fragility.

Hard flips are defined among jointly called pairs. State transitions and any change use all comparisons. When a direction has no evaluable pairs, its interval is missing.

| Verdict | Meaning |
|---|---|
| `PASS_TRUE_N1` | All tested standard comparisons have calls on both sides and preserve the label. |
| `FAIL_BATCH_DEPENDENT` | At least one standard comparison changes the label or call state. |
| `FAIL_SINGLE_FEATURE_FRAGILITY` | The standard comparisons are stable, and the explicit feature probe causes a call to disappear. |
| JSON `null` | The standard comparisons have incomplete call coverage and no demonstrated change. Inspect coverage before interpreting this result. |

A pass applies to the tested matrix, peer sets and perturbations. This audit evaluates deployment behavior and takes no clinical outcomes as input.

Use `python -m unittest discover -s tests -v` for synthetic tests. The optional U-CAN integration test requires read-only access to the frozen Phase 1 project via `N1_AUDIT_MVP`. Its quantitative output contains aggregate counts only.
