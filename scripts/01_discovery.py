"""Seis contrastes de Welch, BH por contraste y comparación con Shen S4 y S7."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, f_oneway, false_discovery_control
from common import GROUPS, DATA, check, read, write


def main():
    df = read(DATA/"mouse.csv")
    check(len(df) == df.protein_ac.nunique() == 2135, "Accesiones murinas incorrectas")
    blocks = {g:df[[f"{g}_{k}" for k in range(1,5)]].to_numpy(float) for g in GROUPS}
    ids = df[["protein_ac","protein_id","gene_name"]].copy()
    tests, summary = [], []
    contrasts = [(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)]
    union = set()
    for i, j in contrasts:
        ref, group = GROUPS[i], GROUPS[j]
        x, y = blocks[ref], blocks[group]
        p = ttest_ind(x,y,axis=1,equal_var=False,nan_policy="omit").pvalue
        q = false_discovery_control(p,method="bh")
        fc = np.nanmean(y,axis=1)-np.nanmean(x,axis=1)
        keep = (q < .05) & (np.abs(fc) >= 1)
        tests.append(ids.assign(reference=ref, group=group, log2FC=fc, p=p, q=q, strict=keep))
        summary.append((ref,group,keep.sum(),(keep & (fc>0)).sum(),(keep & (fc<0)).sum()))
        if i == 0:
            union.update(ids.loc[keep,"protein_ac"])
    check(len(union)==123, "Revisar la unión contra control")
    write(pd.concat(tests), "01_welch")
    counts = pd.DataFrame(summary,columns=["reference","group","strict","higher","lower"])
    write(counts,"01_counts")
    control = pd.concat(tests[:4]).query("strict").pivot(index="protein_ac",columns="group",values="strict")
    write(control.notna().reset_index(), "01_union")
    p = f_oneway(*blocks.values(),axis=1,nan_policy="omit").pvalue
    lin = np.array([np.nanmean(np.exp2(x),axis=1) for x in blocks.values()])

    def passes(i,j):
        ratio = lin[j]/lin[i]
        return (ratio>1.5) | (ratio<.67)

    s4 = (p<.05) & np.any([passes(0,j) for j in range(1,5)],axis=0)
    extra = (p<.05) & np.any([passes(i,j) for i,j in combinations(range(5),2)],axis=0)
    rule = s4 & np.any([passes(1,j) for j in range(2,5)],axis=0)
    check(set(ids.loc[s4,"protein_ac"])==set(read(DATA/"shen_s4.csv").protein_ac),"S4 difiere de la fuente")
    shen = ids.assign(anova_p=p, s4=s4, ten_pairs=extra, s7_rule=rule,
                      short_id=ids.protein_id.str.replace("_MOUSE","",regex=False))
    for i,g in enumerate(GROUPS[1:],1):
        shen["ratio_"+g] = lin[i]/lin[0]
    published = read(DATA/"shen_s7.csv")
    overlap = published.merge(shen[rule],on="short_id",validate="1:1")
    check(len(overlap)==94 and rule.sum()==223 and extra.sum()==409, "Revisar S7 o extensión")
    for g in GROUPS[1:]:
        np.testing.assert_allclose(np.log2(overlap["ratio_"+g]),overlap["log2_"+g],rtol=0,atol=1e-8)
    shen["s7_published"] = shen.short_id.isin(published.short_id) & s4
    write(shen,"01_shen")
    write(overlap,"01_s7")
    print(counts.to_string(index=False))
    print("Unión de cuatro contrastes: 123. S4: 348. Regla S7: 223. S7 publicada: 94.")


if __name__ == "__main__":
    main()
