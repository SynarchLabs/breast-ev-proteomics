"""Métricas de predicciones fuera de muestra, por repetición y por clase."""
from common import REF, TABLES, SEEDS, check, read, write
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

KEY = ["cohort","experiment","route","mode"]


def score(oof):
    rows = []
    for group, run in oof.groupby(KEY, sort=False):
        check(set(run.seed)==set(SEEDS), "Semillas incompletas")
        expected = run[["sample","truth"]].drop_duplicates()
        check(expected["sample"].is_unique, "Etiqueta inestable")
        for seed, frame in run.groupby("seed"):
            check(set(frame.fold)==set(range(1,6)), "Faltan pliegues")
            check(frame["sample"].is_unique and len(frame)==len(expected), "OOF duplicado o incompleto")
            labels = sorted(frame.truth.unique())
            proba = frame[labels].to_numpy()
            check(np.isfinite(proba).all() and (proba>=0).all() and
                  np.allclose(proba.sum(axis=1),1), "Probabilidades inconsistentes")
            for label in labels:
                y = (frame.truth==label).to_numpy()
                pred = (frame.prediction==label).to_numpy()
                rows.append(dict(**dict(zip(KEY,group)), seed=seed, target=label,
                                 n=len(y), positives=y.sum(), auc=roc_auc_score(y,frame[label]),
                                 sensitivity=pred[y].mean(), specificity=(~pred[~y]).mean()))
    return pd.DataFrame(rows)


def main():
    oof = read(TABLES/"03_oof.csv")
    scores = score(oof)
    write(scores,"04_repeats")
    summary = scores.groupby(KEY+["target"],as_index=False).agg(
        n=("n","first"),positive=("positives","first"),auc=("auc","mean"),
        minimum=("auc","min"),maximum=("auc","max"),
        sensitivity=("sensitivity","mean"),specificity=("specificity","mean"))
    overall = summary.groupby(KEY,as_index=False).agg(
        balanced_accuracy=("sensitivity","mean"),macro_auc=("auc","mean"))
    summary = summary.merge(overall,on=KEY,validate="m:1")
    write(summary,"04_metrics")
    focus = summary[summary.target.isin(["TNBC","Basal"])].copy()
    published = read(REF/"v8_auc.csv")
    aligned = published.merge(focus,how="left",on=KEY+["target"],validate="1:1")
    check(aligned.auc.notna().all(),"Faltan resultados principales")
    aligned["delta"] = aligned.auc-aligned.reference_auc
    write(aligned,"04_comparison")
    print(aligned[KEY+["auc","delta"]].round(5).to_string(index=False))
    folds = read(TABLES/"03_folds.csv").query("mode=='abundance'").copy()
    folds["gene"] = folds.genes.str.split(";")
    freq = folds.explode("gene").groupby(KEY+["gene"]).size().reset_index(name="selected")
    write(freq,"04_selection")
    removals = focus.query("experiment=='ablation'").copy()
    removals["delta_full_minus_without"] = (focus.query(
        "route=='panel_a' and mode=='abundance'").auc.item()-removals.auc)
    write(removals,"04_ablation")


if __name__=="__main__":
    main()
