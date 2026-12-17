"""Gráficas regenerables para el README y para el cuaderno."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from common import FIG, TABLES, read

INK, VIOLET, TEAL, GRAY = "#28243C", "#67499B", "#227F83", "#D9D4E4"
plt.rcParams.update({"font.size":10, "text.color":INK, "axes.labelcolor":INK,
                     "xtick.color":INK, "ytick.color":INK, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.spines.left":False,
                     "axes.edgecolor":GRAY, "axes.titleweight":"bold"})


def axes():
    fig, ax = plt.subplots(1,2,figsize=(11,3.85),layout="constrained")
    for a in ax:
        a.tick_params(length=0, pad=6)
        a.set_axisbelow(True)
        a.grid(axis="x",color="#ECEAF1")
    return fig, ax


def discovery():
    fig,(a,b) = axes()
    d = read(TABLES/"02_counts.csv")
    y = np.arange(len(d))
    labels = ["Estricta","Intermedia","Solo FDR","Shen S4","Sin filtro"]
    a.barh(y,d.xu,.54,color=VIOLET)
    for i,r in d.iterrows():
        a.text(r.xu+2,i,str(r.xu),va="center")
    a.set_yticks(y,[f"{k} ({n:,})" for k,n in zip(labels,d.murine)])
    a.set(xlim=(0,165),xlabel="Símbolos en Xu  (proteínas murinas entre paréntesis)")
    a.invert_yaxis()
    a.set_title("A   Del modelo murino a Xu",loc="left",pad=15)
    values = read(TABLES/"04_comparison.csv").query("experiment=='A'")
    wide = values.pivot(index="route",columns="mode",values="auc").loc[d.rule]
    b.hlines(y,wide.min(axis=1),wide.max(axis=1),color=GRAY,lw=3)
    for k,c,t in [("abundance",VIOLET,"Abundancia"),("detection",TEAL,"Solo detección")]:
        b.scatter(wide[k],y,color=c,s=54,label=t,zorder=3)
    b.set_yticks(y,labels)
    b.set(xlim=(.69,1.015),ylim=(5.35,-.5),xlabel="AUC media de TNBC frente al resto")
    b.legend(frameon=False,ncol=2,loc="lower left",fontsize=9)
    b.set_title("B   Selección dentro de cada pliegue en Xu",loc="left",pad=15)
    fig.savefig(FIG/"discovery.png",dpi=175)
    plt.close(fig)


def audit():
    fig,(a,b) = axes()
    d = read(TABLES/"05_xu_samples.csv").query("scope=='all'")
    rng = np.random.default_rng(42)
    groups = ["TNBC","LumA","LumB","HER2"]
    for i,g in enumerate(groups):
        v = d.loc[d.subtype==g,"at_min"]
        a.scatter(v,i+rng.uniform(-.18,.18,len(v)),s=27,alpha=.78,color=VIOLET if i==0 else TEAL)
    a.set_yticks(range(4),groups)
    a.set(xlabel="Proteínas en el mínimo de cada muestra (de 356)",ylim=(3.6,-.6))
    a.set_title("C   Patrón de mínimos en Xu",loc="left",pad=15)
    p = read(TABLES/"06_cfl2_pairs.csv")
    y = np.arange(3)
    left = np.zeros(3)
    for col,c,title in [("greater",VIOLET,"Mayor"),("tied",GRAY,"Igual"),("lower",TEAL,"Menor")]:
        w = 100*p[col]/p.pairs
        b.barh(y,w,.55,left=left,color=c,label=title)
        for i,v in enumerate(w):
            if v>15:
                b.text(left[i]+v/2,i,f"{v:.1f}%",ha="center",va="center",color=INK if col=="tied" else "white")
        left += w.to_numpy()
    b.set_yticks(y,["Xu","Hyon","Hyon\nmismo set"])
    b.set(xlim=(0,100),ylim=(3.1,-.55),xlabel="Pares TNBC frente a otro subtipo (%)")
    b.set_title("D   CFL2 en la muestra TNBC de cada par",loc="left",pad=15)
    b.legend(loc="lower center",ncol=3,frameon=False,fontsize=9)
    fig.savefig(FIG/"audit.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    FIG.mkdir(parents=True, exist_ok=True)
    discovery()
    audit()
