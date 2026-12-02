from pathlib import Path
import argparse
import gzip
import shlex
import pandas as pd
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--root",type=Path,default=Path.cwd())
p.add_argument("--output",type=Path,required=True)
args = p.parse_args()

source = args.root/(
    "data/literature/session44/geo/GSE157240/"
    "GSE157240_sbst1_norm_RVI_Tsalik_020420.txt.gz"
)

with gzip.open(source,"rt") as f:
    header = shlex.split(next(f))
    rows = []
    for line in f:
        if not line.strip():
            continue
        row = shlex.split(line)
        assert len(row)==len(header)+1
        rows.append(row)

d = pd.DataFrame(
    rows,columns=["source_row"]+header
)

assert d.shape==(19203,196)

for c in d.columns[9:]:
    d[c] = pd.to_numeric(d[c],errors="raise")

assert np.isfinite(
    d.iloc[:,9:].to_numpy(dtype=float)
).all()

args.output.parent.mkdir(
    parents=True,exist_ok=True
)

d.to_csv(
    args.output,sep=chr(9),
    index=False,compression="gzip"
)
