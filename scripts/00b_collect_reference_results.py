"""Opcional. Reúne las salidas históricas y normaliza las claves de comparación."""
from pathlib import Path
import pandas as pd,shutil
import argparse


def main():
    p=argparse.ArgumentParser(description='Reunir tablas de referencia de la ruta V7')
    p.add_argument('source',type=Path)
    p.add_argument('destination',type=Path)
    args=p.parse_args()
    v=args.source
    a=v/'analisis_multifiltros_2026'
    d=args.destination
    d.mkdir(parents=True,exist_ok=True)
    mapping={'Estricta_FDR05_FC2':'strict','Intermedia_FDR05_FC1_5':'intermediate','FDR05_sin_corte_FC':'fdr','Shen_S4_348':'shen','Sin_filtro_diferencial':'all','Shen_tres_cohortes':'common','Panel_A_actual':'panel_a'}
    rows=[]
    for exp,f,metric in [('A','resumen_versiones.csv','auc_mean'), ('B','paneles_blast_rendimiento.csv','tnbc_auc_oof'), ('A','diagnostico_deteccion.csv','auc_detection_only')]:
     for name,x in pd.read_csv(a/f).groupby('version')[metric].mean().items():
      if name=='Panel_A_actual' and metric!='auc_detection_only':continue
      rows.append(('Xu',exp if name!='Panel_A_actual' else 'C',mapping[name],'detection' if metric=='auc_detection_only' else 'abundance','TNBC',x))
    z=pd.read_csv(a/'auditoria_codex_2026_11_10/metricas_por_clase_resumen.csv')
    for _,r in z.iterrows():
     if r['class'] not in ['TNBC','Basal']:continue
     if r['name'] in mapping:
      rows.append((r.cohort,'C',mapping[r['name']],'abundance',r['class'],r.auc_mean))
    for route,auc in [('panel_b',pd.read_csv(next(v.glob('research/*morado*/panel_B_fold_imputed_metrics.csv'))).auc.mean()),('common',pd.read_csv(a/'panel_comun_resumen.csv').query("cohort=='Hyon'").auc_mean.item())]:
     rows.append(('Hyon','binary',route,'abundance','TNBC',auc))
    pd.DataFrame(rows,columns=['cohort','experiment','route','mode','target','reference_auc']).to_csv(d/'v8_auc.csv',index=False)
    for f in ['ablacion_panel_A','panel_a_mas_nuevas','panel_comun_resumen','paneles_blast_provisionales','diagnostico_deteccion','diagnostico_univariado','cruce_combinaciones_cribado_completo','cruce_combinaciones_nulo','cruce_combinaciones_top','luminal_a_cribado_completo','luminal_a_nulo','luminal_a_top','importancia_por_pliegue','paneles_blast_seleccion_por_pliegue','rendimiento_por_pliegue','auditoria_codex_2026_11_10/metricas_por_clase_resumen','auditoria_codex_2026_11_10/metricas_globales_resumen']:
     shutil.copyfile(a/(f+'.csv'),d/(Path(f).name+'.csv'))
    shutil.copyfile(v/'results/overlap_analysis.csv',d/'overlap_analysis.csv')


if __name__=="__main__":
    main()
