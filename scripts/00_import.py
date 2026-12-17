"""Opcional. Convierte las fuentes de Ruta_computacional_V7 a tablas sin códigos clínicos."""
import argparse
import hashlib
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook
from common import GROUPS, PANEL_B, check, read


def samples(values, labels, prefix, batches=None):
    df = pd.DataFrame(values)
    df.insert(0, "subtype", list(labels))
    df.insert(0, "sample", [f"{prefix}{i:03}" for i in range(1, len(df)+1)])
    if batches is not None:
        df.insert(2, "batch", batches)
    return df


def main(src, dest):
    dest.mkdir(parents=True, exist_ok=True)
    hashes = []

    def source(pattern):
        files = list(src.glob(pattern))
        check(len(files) == 1, f"Se esperaba una entrada para {pattern}: {len(files)}")
        path = files[0]
        hashes.append((path.name, hashlib.sha256(path.read_bytes()).hexdigest()))
        return path

    def save(frame, name):
        frame.to_csv(dest / (name + ".csv"), index=False, lineterminator="\n")
        print(name, frame.shape)

    m = pd.read_excel(source("mouse_exosomes_quantification_cleaned.xlsx"))
    save(m.drop(columns="protein_name"), "mouse")
    s4 = pd.read_excel(source("shen et al*/Table S4*.xlsx"), header=None)
    save(s4.iloc[3:, [0]].dropna().set_axis(["protein_ac"], axis=1), "shen_s4")
    s7 = pd.read_excel(source("shen et al*/Table S7*.xlsx"), header=None)
    s7 = s7.iloc[3:, [0, 1, 4, 5, 6, 7]].copy()
    s7.columns = ["published_class", "short_id"] + ["log2_" + g for g in GROUPS[1:]]
    s7.short_id = s7.short_id.str.strip()
    save(s7, "shen_s7")
    strict = read(source("results/blast/blast_results.csv"))
    save(strict[["protein_ac", "mouse_gene", "human_accession", "pct_identity", "evalue"]], "blast_strict")
    folder = "analisis_multifiltros_2026/"
    hits = read(source(folder + "blast_focalizado/resumen_blast_focalizado.csv"))
    verified = read(source(folder + "blast_focalizado/verificacion_hits_humanos.csv"))
    hits = hits.iloc[:, :8].drop(columns="source")
    hits = hits.merge(verified[["human_accession","expected_human_gene","taxon_id","status"]]
                      .rename(columns={"status":"verification"}),
                      on=["human_accession","expected_human_gene"], how="left", validate="1:1")
    save(hits, "blast_focused")
    x = pd.read_excel(source("TESIS_PACKAGE/data/xu*/Xu*S3.xlsx"), sheet_name="S3").set_index("Protein_name")
    mapping = {"Luminal A":"LumA", "Luminal B":"LumB", "HER2-enriched":"HER2","TNBC":"TNBC"}
    labels = [mapping[c.split(".")[0]] for c in x.columns]
    save(samples(x.astype(float).T.reset_index(drop=True), labels, "X"), "xu")
    hy = pd.read_excel(source("TESIS_PACKAGE/data/hyon*/Hyon*S2.xlsx"), sheet_name="Protein ID")
    cols = list(hy.columns[:130])
    tags = {"LA":"LumA", "LB":"LumB", "H":"HER2", "TNBC":"TNBC","Normal":"Normal"}
    labels = [tags[c.strip().split("_")[0]] for c in cols]
    genes = dict(zip(hits.expected_human_gene, hits.human_accession))
    genes.update(PANEL_B)
    vectors, provenance = {}, []
    for gene, acc in genes.items():
        if pd.isna(acc):
            continue
        rows = hy[hy["Protein.IDs"].fillna("").map(lambda v: acc in str(v).split(";"))]
        if len(rows) == 1:
            r = rows.iloc[0]
            vectors[gene] = pd.to_numeric(r[cols], errors="coerce").to_numpy(float)
            provenance.append(("Hyon",gene,acc,r["Unique.peptides"]))
        elif gene in PANEL_B or gene in ("CFL2","FN1","RPN1","YARS1","UGP2"):
            raise ValueError(f"Correspondencia ambigua en Hyon: {gene}")
    save(samples(vectors, labels, "H", [c.split()[-1] for c in cols]), "hyon")
    book = load_workbook(source("TESIS_PACKAGE/data/cptac*/SupplementaryTable03.xlsx"),
                         read_only=True, data_only=True)
    it = iter(book["Global-Proteome-G3"].values)
    header = next(it)
    positions = [i for i, v in enumerate(header) if "TCGA" in str(v)]
    pam = pd.read_csv(source(folder+"cptac_pam50_xena.tsv"), sep="\t")
    pam = pam[pam.sampleID.str.endswith("-01")]
    check(pam.groupby("sampleID").PAM50Call_RNAseq.nunique().max() == 1, "PAM50 ambiguo")
    by_id = dict(zip(pam.sampleID, pam.PAM50Call_RNAseq))
    labels = [by_id["TCGA-"+header[i].split(".")[0]+"-01"] for i in positions]
    alias = {"YARS1":"YARS","H2AZ2":"H2AFV"}
    lookup = {alias.get(g,g):g for g in genes}
    best = {}
    for row in it:
        gene = lookup.get(str(row[header.index("geneName")]).upper())
        if gene:
            score = float(row[header.index("scoreUnique")])
            if gene not in best or score > best[gene][0]:
                best[gene] = (score, row[header.index("accession_number")], [row[i] for i in positions])
    book.close()
    for g, (_, accession, _) in best.items():
        provenance.append(("CPTAC",g,accession,None))
    save(samples({g:v[2] for g,v in best.items()}, ["HER2" if y=="Her2" else y for y in labels], "C"), "cptac")
    save(pd.DataFrame(provenance, columns=["cohort","gene","accession","unique_peptides_hyon"]), "accessions")
    save(pd.DataFrame(hashes, columns=["source","sha256"]), "sources")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    a = parser.parse_args()
    main(a.source, a.destination)
