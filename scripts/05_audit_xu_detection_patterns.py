"""Auditoría post hoc de la tabla ya procesada de Xu. No hay ajuste de modelo."""
import numpy as np
import pandas as pd
from common import DATA, PANEL_A, read, write, check


def minimum_counts(values):
    # Los empates se definen sobre los valores completos antes de redondear.
    m = values.min(axis=1)
    return m, values.eq(m,axis=0).sum(axis=1), (values < .001).sum(axis=1)


def main():
    source = read(DATA/"xu.csv")
    info = source[["sample","subtype"]].copy()
    x = source.drop(columns=info.columns)
    check(x.shape==(114,356) and np.isfinite(x.to_numpy()).all(), "Matriz Xu incompleta")
    tnbc = info.subtype.eq("TNBC")
    profiles, rows = [], []
    for tag, values in [("all",x),("without_A",x.drop(columns=PANEL_A))]:
        m, exact, small = minimum_counts(values)
        profiles.append(info.assign(scope=tag,minimum=m,at_min=exact,below_001=small))
        for key, col in [("at_min",exact),("below_001",small)]:
            a,b = col[tnbc].to_numpy(),col[~tnbc].to_numpy()
            d = b[None,:] - a[:,None]
            rows.append([tag,key,len(values.columns),a.min(),np.median(a),a.max(),
                         b.min(),np.median(b),b.max(),(d>0).sum(),(d==0).sum(),
                         (d<0).sum(),d.size,((d>0).sum()+.5*(d==0).sum())/d.size])
    table = pd.DataFrame(rows,columns=["scope","rule","proteins","tnbc_min","tnbc_median",
                         "tnbc_max","other_min","other_median","other_max","ordered","tied",
                         "reversed","pairs","apparent_auc"])
    write(table,"05_xu_pairs")
    write(pd.concat(profiles),"05_xu_samples")
    m = x.min(axis=1)
    complete = x[PANEL_A].gt(m,axis=0).all(axis=1)
    write(complete.groupby(info.subtype).agg(["sum","count"]).reset_index(),"05_panel_coverage")
    coverage = pd.concat([x.ge(.001).groupby(info.subtype).mean().T.add_prefix("threshold_"),
                          x.gt(m,axis=0).groupby(info.subtype).mean().T.add_prefix("above_min_")],axis=1)
    write(coverage.rename_axis("gene").reset_index(),"05_coverage")
    print(table.to_string(index=False))


if __name__=="__main__":
    main()
