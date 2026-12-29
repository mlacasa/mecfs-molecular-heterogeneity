"""Produce editable numeric tables for the article; needs openpyxl."""
from pathlib import Path
import csv,re
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Alignment,Font,PatternFill
from openpyxl.utils import get_column_letter
root=Path(__file__).resolve().parents[1];out=root/'outputs/tables';data=root/'aggregates'
wb=Workbook();idx=wb.active;idx.title="Contenido";idx.append(["Hoja","Contenido","Unidad"])
cfg=[
 ("T1",out/'T1_design.csv',"Design and denominators","Donors"),
 ("T2",out/'T2_sensitivity.csv',"Dispersion sensitivity","Within-group RMS ratio"),
 ("T3",out/'T3_function.csv',"Functional sensitivity","Partial rank correlation or % error reduction"),
 ("S1_Metabolitos",data/'metabolites_projected.csv',"41 contribuciones en coordenadas químicas proyectadas","Varianzas, diferencia cuadrática y fracciones"),
 ("S2_Componentes",data/'pc.csv',"16 componentes retenidos en energía y cofactores","Varianzas y fracciones del contraste"),
 ("S3_Radial_angular",data/'radial_angular.csv',"Dos términos de distancia cuadrática, por centro","Distancia cuadrática y fracción angular"),
 ("S4_Oxigeno",data/'oxygen_by_radius.csv',"Todos los radios y sensibilidades por sede","Correlaciones de rangos"),
 ("S5_Oxigeno_intervalos",data/'oxygen_current_bins.csv',"Pico liberado en intervalos","Correlaciones de rangos"),
 ("S6_Modalidades",data/'todas_modalidades.csv',"Intersección común y paneles por pareja","Correlaciones y fracción de vecinos compartidos"),
 ("S6B_Radii_by_visit",data/"cofactor_inflammation_visits.csv","Matched donors at two visits: QC957 cofactor/vitamin and Quest inflammation radii","Spearman rank correlation across donors within diagnosis and visit"),
 ("S7_Clinica",data/'prediccion_clinica.csv',"Ganancia de predicción al añadir función física","Porcentaje de reducción del error")]
cfg.extend([
 ('S8_Ejes_VO2',data/'peak_axes.csv','Todas las asociaciones individuales, incluidas omisiones y bandas','Correlaciones de rangos simples y parciales'),
 ('S9_Pares_VO2',data/'peak_distances.csv','Diferencias de pico frente a distancia y ángulo','Correlaciones de rangos entre pares dependientes'),
 ('S10_Cargas',data/'axis_loadings.csv','Todos los pesos y anclajes de signo','Carga y fracción de varianza basal'),
 ('S11_RNA',data/'geometria_RNA.csv','Sistemas y representaciones de ARN','Dispersión P/C y conservación de distancias'),
 ('S12_Metabolitos',data/'familias_y_subfamilias.csv','Familias y representaciones metabólicas','Dispersión P/C y conservación de distancias'),
])
cfg.extend([
 ('S13_PC1_asociaciones',data/'pc1_associations.csv','Todas las vías, omisiones, representaciones, sedes y estratos','Correlaciones de rangos simples y parciales'),
 ('S14_PC1_remuestreo',data/'pc1_bootstrap.csv','300 remuestreos por grupo con referencia fija','Percentiles de sensibilidad'),
 ('S15_PC1_cargas',data/'pc1_loadings.csv','Siete cargas metabólicas y sus cuadrados','Carga orientada y cuadrado'),
 ('S16_PC1_bandas',data/'pc1_peak_bands.csv','Dirección por bandas de VO₂peak en ambos grupos','n, mediana y cuartiles')
])
cfg.extend([('S17_cells',data/'source_T3_cell_populations.csv','All cell populations across exercise','RMS ratio, same-group follow-up proximity and median rotation'),
 ('S17B_B_omission',data/'B_combined_control_omission.csv','Vu baseline B cells, all domains at fixed projection, full sample and after omitting the most influential control','Within-group RMS ratio (ME/CFS divided by controls)'),
 ('S18_sites',data/'source_T4_peak_availability.csv','Peak coverage by site','Donors')])
cfg.extend([("S19_weights",out/"S19_weights.csv","Ten families and the decomposition of total dispersion","Squared RMS, control weight and signed contribution"),
            ("S20_inputs",out/"S20_inputs.csv","Baseline inputs, preprocessing, sample sizes and dimensions","One row per fitted context")])

cfg.extend([("S21_retention",data/"family_retention.csv","Two metabolic families in three representations: original space and three PCA thresholds","Within-group RMS, PCA dimension and P/C ratio"),
            ("S22_followup",out/"S22_followup.csv","Absolute within- and between-donor follow-up distances","Medians in retained score units, ordered comparisons, RMS ratio, rotation and radial correlation")])

def number(x):
 if x=="":return None
 if re.fullmatch(r'-?\d+',x):return int(x)
 try:return float(x)
 except ValueError:return x
for short,f,description,unit in cfg:
 idx.append([short,description,unit]);idx.cell(idx.max_row,1).hyperlink="#'"+short+"'!A1"
 w=wb.create_sheet(short)
 with f.open(encoding='utf-8-sig',newline='') as stream:
  for i,row in enumerate(csv.reader(stream)):w.append(row if i==0 else [number(x) for x in row])
for sheet in wb.worksheets:
 sheet.freeze_panes='B2';sheet.auto_filter.ref=sheet.dimensions
 for row in sheet:
  for c in row:
   c.alignment=Alignment(vertical="center",wrap_text=c.row==1)
   if c.row==1:c.fill=PatternFill("solid",fgColor="26495C");c.font=Font(bold=True,color="FFFFFF")
   elif c.row%2==0:c.fill=PatternFill("solid",fgColor="EBF2F4")
   if c.data_type=="n" and isinstance(c.value,float):c.number_format='0.0000'
 for col in sheet.columns:
  sheet.column_dimensions[get_column_letter(col[0].column)].width=min(64,max(14,max(len(str(c.value)) for c in col)+2))
 sheet.row_dimensions[1].height=28
target=out/'Article_tables.xlsx';wb.save(target)
check=load_workbook(target,read_only=True,data_only=True);assert len(check.sheetnames)==1+len(cfg)
for name,file,_,_ in cfg:
 with file.open(encoding='utf-8-sig',newline='') as f:assert check[name].max_row==sum(1 for row in csv.reader(f))
