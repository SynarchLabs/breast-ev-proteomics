"""Comparación directa de CFL2 entre subtipos en los valores suministrados."""
from itertools import product
from collections import Counter
import pandas as pd
from common import DATA, read, check, write


def compare(df, restrict=False):
    valid = df.dropna(subset=["CFL2"])
    a = valid[valid.subtype=="TNBC"]
    b = valid[valid.subtype!="TNBC"]
    pairs = Counter((x.CFL2>y.CFL2)-(x.CFL2<y.CFL2)
                    for x,y in product(a.itertuples(),b.itertuples())
                    if not restrict or x.batch==y.batch)
    n = sum(pairs.values())
    check(n>0, "Sin pares comparables")
    return dict(tnbc=len(a),other=len(b),distinct=valid.CFL2.nunique(),
                greater=pairs[1], tied=pairs[0], lower=pairs[-1], pairs=n,
                concordance=(pairs[1]+.5*pairs[0])/n)


def main():
    x = read(DATA/"xu.csv")[["sample","subtype","CFL2"]].assign(batch="Xu")
    h = read(DATA/"hyon.csv").query("subtype!='Normal'")[["sample","subtype","CFL2","batch"]]
    check(len(x)==114 and len(h)==100,"Tamaños diferentes al manuscrito")
    rows = [dict(cohort=label,**compare(df,restricted)) for label,df,restricted in
            [("Xu",x,False),("Hyon",h,False),("Hyon_within_set",h,True)]]
    table = pd.DataFrame(rows)
    write(table,"06_cfl2_pairs")
    samples = pd.concat([x.assign(cohort="Xu"),h.assign(cohort="Hyon")])
    write(samples,"06_cfl2_values")
    valid = h.dropna(subset=["CFL2"]).copy()
    valid["equals_mode"] = valid.CFL2.eq(valid.CFL2.mode().item())
    summary = valid.groupby(["batch","subtype"]).agg(
        n=("CFL2","size"),at_mode=("equals_mode","sum"),unique=("CFL2","nunique"))
    write(summary.reset_index(),"06_hyon_sets")
    print(table.to_string(index=False))


if __name__=="__main__":
    main()
