"""Comparar reglas y conservar por separado símbolos, secuencias y cobertura."""
import numpy as np
import pandas as pd
from common import DATA, TABLES, PANEL_A, RULES, read, write, check

ALIASES = {"H1-0":["H1F0","H10"], "H1-3":["H1F3","HIST1H1D"],
           "H1-5":["H1F5","HIST1H1B"], "H2AZ2":["H2AFV"], "CARMIL1":["LRRC16A"],
           "PTGFRN":["FPRP"], "GPR87":["GPR95"], "ARAP3":["CENTD3"]}


def main():
    x = read(DATA/"xu.csv").drop(columns=["sample","subtype"])
    h, c = read(DATA/"hyon.csv"), read(DATA/"cptac.csv")
    m = read(TABLES/"01_welch.csv").query("reference=='control' and group=='tumor'").copy()
    m["intermediate"] = (m.q < .05) & (m.log2FC.abs() >= np.log2(1.5))
    m["fdr"] = m.q < .05
    m["shen"] = m.protein_ac.isin(read(DATA/"shen_s4.csv").protein_ac)
    m["all"] = m.q.notna()
    m["gene"] = m.gene_name.str.split().str[0].str.upper()
    m["xu"] = [next((v for v in [g]+ALIASES.get(g,[]) if v in x), None) for g in m.gene]
    strict = read(DATA/"blast_strict.csv")
    check(set(m[m.strict].protein_ac)==set(strict.protein_ac) and strict.human_accession.count()==42,
          "Correspondencias estrictas inconsistentes")
    write(m[m.strict].merge(strict,on="protein_ac",validate="1:1"), "02_strict_hits")
    b = read(DATA/"blast_focused.csv")
    accepted = b.query("status=='hit' and verification=='verified' and taxon_id==9606 and evalue<=0.001")
    verified = set(accepted.expected_human_gene)
    check(len(verified)==17 and set(PANEL_A)<=verified, "Revisar BLAST focalizado")
    m["verified"] = m.protein_ac.isin(accepted.mouse_accession) & m.xu.isin(verified)
    counts, pools = [], []
    for rule in RULES:
        subset = m[m[rule]]
        genes = sorted(set(subset.xu.dropna()))
        counts.append([rule,len(subset),len(genes)])
        pools.extend([("A",rule,g) for g in genes])
        if rule != "all":
            keep = sorted(set(subset[subset.verified].xu))
            pools.extend([("B",rule,g) for g in keep])
    shen = sorted(set(m[m.shen & m.verified].xu))
    common = [g for g in shen if g in h and g in c and c[g].notna().any()
              and all(h.loc[h.subtype==s,g].notna().any() for s in ["Normal","TNBC"])]
    pools.extend([("B","common",g) for g in common])
    check(len(common)==8, "Revisar la cobertura entre cohortes")
    counts = pd.DataFrame(counts, columns=["rule","murine","xu"])
    write(counts,"02_counts")
    write(m,"02_membership")
    write(pd.DataFrame(pools,columns=["experiment","route","gene"]),"02_pools")
    print(counts.to_string(index=False))


if __name__ == "__main__":
    main()
