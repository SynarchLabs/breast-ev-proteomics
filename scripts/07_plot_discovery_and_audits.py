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


def overview():
    """Portada del repositorio. Los tres paneles usan los recuentos del proyecto."""
    from matplotlib.lines import Line2D
    from common import DATA

    x = read(TABLES/"01_welch.csv").query("reference == 'control' and group == 'tumor'")
    filters = read(TABLES/"02_counts.csv").set_index("rule")
    cohorts = [(label, material, len(read(DATA/f"{code}.csv"))) for label, material, code in [
        ("Xu", "VE de suero", "xu"), ("Hyon", "VE de plasma", "hyon"),
        ("CPTAC", "Tejido tumoral", "cptac"),
    ]]
    fig = plt.figure(figsize=(14.4, 5.15), facecolor="#f7f7fb")
    muted, pale = "#58586f", "#dcdcea"
    def label(x, y, s, size=14, color=INK, bold=False, align="left"):
        fig.text(x, y, s, fontsize=size, color=color, fontweight="bold" if bold else "normal",
                 ha=align, va="center")
    def line(x, y, x1, y1, color=pale, width=1):
        fig.add_artist(Line2D([x, x1], [y, y1], transform=fig.transFigure,
                              color=color, lw=width, solid_capstyle="round"))
    for left, number, title in [(.031,"01","Modelo murino"), (.36,"02","Cruce con Xu"), (.703,"03","Cohortes humanas")]:
        label(left,.902,number,15,TEAL,True)
        label(left+.042,.902,title,18,INK,True)
    for cut in [.333,.677]:
        line(cut,.106,cut,.935)
    label(.031,.79,f"{len(x):,} proteínas en 20 muestras",14,muted)
    ax = fig.add_axes([.08,.262,.219,.427], facecolor="none")
    ax.axhline(-np.log10(.05),lw=1,ls="--",color="#928ca7",zorder=0)
    for cutoff in (-1,1):
        ax.axvline(cutoff,lw=1,ls="--",color="#928ca7",zorder=0)
    for sel,col,sz in [(~x.strict,"#c2c3d5",10), (x.strict & (x.log2FC<0),VIOLET,30),
                       (x.strict & (x.log2FC>0),TEAL,30)]:
        ax.scatter(x.loc[sel,"log2FC"],-np.log10(x.loc[sel,"q"]),s=sz,color=col,
                   linewidths=0,alpha=.85)
    ax.set(xlim=(-10,8),ylim=(-.05,2.38),xticks=[-8,-4,0,4,8],yticks=[0,1,2])
    ax.tick_params(labelsize=12,length=0,pad=5)
    ax.spines["left"].set_visible(True)
    ax.set_ylabel("−log₁₀(q)",fontsize=13)
    label(.186,.1,"log₂FC · Tumor frente a control",13,INK,False,"center")

    label(.36,.79,"Coincidencias por símbolo génico",14,muted)
    for xpos, word, anchor in [(.36,"Filtro","left"),(.546,"Ratón","center"),(.631,"Xu","center")]:
        label(xpos,.657,word,13,muted,True,anchor)
    line(.36,.60,.65,.60)
    for i,(key,title) in enumerate([("strict","Estricto"),("intermediate","Intermedio"),
                                    ("fdr","Solo FDR"),("shen","Shen S4"),("all","Sin filtro")]):
        y = .539-.109*i
        label(.36,y,title,14)
        label(.546,y,f"{filters.at[key,'murine']:,}",15,VIOLET,True,"center")
        label(.631,y,str(filters.at[key,"xu"]),15,TEAL,True,"center")
    label(.703,.79,"Muestras por matriz de origen",14,muted)
    for i,(label_name, material, n) in enumerate(cohorts):
        y = .635-.221*i
        label(.703,y,label_name,14,INK,True)
        label(.788,y,material,13,muted)
        label(.967,y,str(n),15,INK,True,"right")
        line(.706,y-.082,.964,y-.082,"#e5e5ee",9)
        line(.706,y-.082,.706+.258*n/max(c[2] for c in cohorts),y-.082,
             VIOLET if i==2 else TEAL,9)
    fig.savefig(FIG/"study_overview.png",dpi=145)
    plt.close(fig)


if __name__=="__main__":
    FIG.mkdir(parents=True, exist_ok=True)
    overview()
    discovery()
    audit()
