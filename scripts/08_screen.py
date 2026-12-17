"""Cribado exploratorio opcional. No evalúa el panel ganador en datos independientes."""
from argparse import ArgumentParser
from itertools import combinations, islice
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from common import DATA, read, write


def screen(x, target, seed, limit):
    folds = []
    for train, test in StratifiedKFold(5, shuffle=True, random_state=seed).split(x,target):
        median = np.nan_to_num(np.nanmedian(x[train],axis=0))
        filled = np.where(np.isnan(x),median,x)
        mu, sd = filled[train].mean(axis=0), filled[train].std(axis=0)
        folds.append((train,test,(filled-mu)/np.where(sd<1e-9,1,sd)))
    for size in (2,3,4,5):
        for subset in islice(combinations(range(x.shape[1]),size),limit):
            prob = np.zeros(len(target))
            for tr,te,z in folds:
                model = LogisticRegression(class_weight="balanced",max_iter=200)
                model.fit(z[np.ix_(tr,subset)],target[tr])
                prob[te] = model.predict_proba(z[np.ix_(te,subset)])[:,1]
            yield subset, roc_auc_score(target,prob)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target",choices=["TNBC","LumA"],default="TNBC")
    parser.add_argument("--limit",type=int,help="Máximo por tamaño para probar la instalación")
    parser.add_argument("--permutations",type=int,default=0)
    args = parser.parse_args()
    if args.limit is not None and args.limit<1 or args.permutations<0:
        parser.error("Límite positivo y permutaciones no negativas")
    hits = read(DATA/"blast_focused.csv").query("verification=='verified'")
    genes = sorted(hits.expected_human_gene)
    xu = read(DATA/"xu.csv")
    x = np.log2(xu[genes].where(xu[genes]>=.001)).to_numpy()
    y = (xu.subtype==args.target).astype(int).to_numpy()
    label = args.target+("_sample" if args.limit else "")
    rows = [(";".join(genes[j] for j in ix),len(ix),auc)
            for ix,auc in screen(x,y,42,args.limit)]
    write(pd.DataFrame(rows,columns=["genes","size","auc"]),"08_"+label)
    print(label,len(rows),flush=True)
    rng = np.random.default_rng(7 if args.target=="TNBC" else 11)
    null = []
    for p in range(args.permutations):
        best = dict.fromkeys(range(2,6),0.)
        for ix,auc in screen(x,rng.permutation(y),(100 if args.target=="TNBC" else 200)+p,args.limit):
            best[len(ix)] = max(best[len(ix)],auc)
        null.extend((p,k,v) for k,v in best.items())
    if null:
        write(pd.DataFrame(null,columns=["permutation","size","best_auc"]),"08_null_"+label)


if __name__=="__main__":
    main()
