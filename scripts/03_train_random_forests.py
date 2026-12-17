"""Reentrenamiento opcional. Mantiene A, B, C y controles en grupos separados."""
from collections import Counter
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
from common import DATA, TABLES, SEEDS, LABELS, PANEL_A, PANEL_B, read, write, check


def select(x, y, candidates, require_coverage):
    """x e y sólo contienen las muestras del pliegue de entrenamiento."""
    scores = []
    for name in candidates:
        v = x[name].to_numpy(float)
        if require_coverage and any(np.isfinite(v[y == cls]).mean() < .25 for cls in np.unique(y)):
            continue
        if np.isfinite(v).sum() < 3:
            continue
        v = np.where(np.isfinite(v), v, np.nanmedian(v))
        if np.unique(v).size > 1:
            scores.append((abs(roc_auc_score(y == "TNBC", v) - .5), name))
    return [g for _,g in sorted(scores, key=lambda s: (-s[0],s[1]))[:5]]


def fit_route(data, cohort, experiment, route, genes, predictions, folds, detection=False):
    print(cohort, experiment, route, flush=True)
    y = data.subtype.to_numpy()
    x = data[genes]
    binary = "Normal" in y
    classes = ["Normal","TNBC"] if binary else LABELS[:3]+["Basal" if cohort=="CPTAC" else "TNBC"]
    check(set(classes)==set(y), "Etiquetas inesperadas")
    counts = Counter()
    for seed in SEEDS:
        splitter = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        for fold, (train, test) in enumerate(splitter.split(x,y),1):
            chosen = (select(x.iloc[train],y[train],genes,experiment=="B")
                      if experiment in ("A","B") and route!="panel_a" else genes)
            check(bool(chosen), "Pliegue sin candidatas")
            counts.update(chosen)
            for mode in (["abundance","detection"] if detection else ["abundance"]):
                features = x[chosen] if mode=="abundance" else x[chosen].notna().astype(int)
                model = make_pipeline(
                    SimpleImputer(strategy="median",keep_empty_features=True),
                    RandomForestClassifier(n_estimators=500 if route=="panel_b" else 300,
                                           random_state=seed*10+fold,class_weight="balanced",n_jobs=1))
                model.fit(features.iloc[train], y[train])
                proba = model.predict_proba(features.iloc[test])
                check(np.allclose(proba.sum(axis=1),1), "Probabilidades incompletas")
                key = dict(cohort=cohort,experiment=experiment,route=route,mode=mode,seed=seed,fold=fold)
                folds.append(dict(**key, genes=";".join(chosen)))
                for i, probs in zip(test,proba):
                    by_class = dict(zip(model.classes_,probs))
                    label = classes[np.argmax([by_class[c] for c in classes])]
                    if binary:
                        label = "TNBC" if by_class["TNBC"]>=.5 else "Normal"
                    predictions.append(dict(**key,sample=data["sample"].iloc[i],truth=y[i],
                                            prediction=label,**by_class))
    return sorted(counts,key=lambda g:(-counts[g],g))[:5]


def main():
    pools = read(TABLES/"02_pools.csv")
    x = read(DATA/"xu.csv").set_index(["sample","subtype"])
    xu = np.log2(x.where(x>=.001)).reset_index()
    h = read(DATA/"hyon.csv")
    ht = h[h.subtype!="Normal"].copy()
    hn = h[h.subtype.isin(["TNBC","Normal"])].copy()
    c = read(DATA/"cptac.csv")
    predictions, folds, consensus = [], [], {}

    def run(data,cohort,exp,route,genes,detect=False):
        return fit_route(data,cohort,exp,route,genes,predictions,folds,detect)

    for (exp,route), group in pools.groupby(["experiment","route"],sort=False):
        genes = run(xu,"Xu",exp,route,group.gene.tolist(),exp=="A")
        if exp=="B":
            consensus[route] = genes
    # Panel A es una referencia fija, con el mismo ajuste en las tres columnas.
    consensus["panel_a"] = PANEL_A
    write(pd.DataFrame([(r,";".join(g)) for r,g in consensus.items()],columns=["route","genes"]),
          "03_consensus")
    for route, genes in consensus.items():
        run(xu,"Xu","C",route,genes,route=="panel_a")
    run(ht,"Hyon","C","common",consensus["common"])
    run(c,"CPTAC","C","common",consensus["common"])
    run(hn,"Hyon","binary","common",consensus["common"])
    run(hn,"Hyon","binary","panel_b",list(PANEL_B))
    for gene in PANEL_A:
        run(xu,"Xu","ablation","without_"+gene,[g for g in PANEL_A if g!=gene])
    tri = ["COL4A2","YARS1","HTT"]
    lum = ["BSG","RPS25","SDCBP"]
    for route,extra in [("tnbc",tri),("luma",lum),("six",tri+lum)]:
        run(xu,"Xu","extension",route,PANEL_A+extra,True)
    hits = read(DATA/"blast_focused.csv")
    for gene in sorted(hits.loc[hits.verification=="verified","expected_human_gene"]):
        run(xu,"Xu","single",gene,[gene])
    write(pd.DataFrame(predictions),"03_oof")
    write(pd.DataFrame(folds),"03_folds")


if __name__=="__main__":
    main()
