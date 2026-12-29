from pathlib import Path
from copy import copy
from collections import Counter
import csv,gzip,hashlib,json,math,re,sys,zipfile
from openpyxl import load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.utils import get_column_letter
import argparse,tempfile
parser=argparse.ArgumentParser(description="Rebuild the combined scientific workbook from archived figure and workbook inputs.")
parser.add_argument("--audit",type=Path,required=True,help="D138_Robustness_Reproducibility.zip")
parser.add_argument("--out",type=Path,required=True,help="New or empty local directory")
args=parser.parse_args()
archive_path=args.audit.resolve()
OUT=args.out.resolve()
OUT.mkdir(parents=True,exist_ok=True)
if any(OUT.iterdir()):raise SystemExit("Use a new or empty output directory.")
baseline=Path(__file__).resolve().parents[1]/"baseline"
temporary=tempfile.TemporaryDirectory()
stage=Path(temporary.name)
legacy_path=baseline/"workbook/Supplementary_Tables_v012.xlsx"
audit_path=stage/"audit.xlsx"
with zipfile.ZipFile(archive_path) as z:
    audit_path.write_bytes(z.read("Supplementary_Robustness_Tables.xlsx"))
    source_qa=json.loads(z.read("editorial/workbook_qa.json"))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
dest=OUT/'Supplementary_Tables.xlsx'
old=load_workbook(legacy_path); audit=load_workbook(audit_path)
assert sha(legacy_path)=='0fd3d128fbd141ae7965963aae9b781076a84339f75a13e9122513fcb8c50f76'
assert sha(audit_path)==source_qa['sha256']
legacy=list(old.sheetnames);auditnames=list(audit.sheetnames)
groups={'S23':'A1. Chemical attribution','S24':'A2. Donor resampling and representation refits',
  'S25':'A3. Covariates and balance','S26':'A4. Multiple-measure calibration','S27':'A5. Incremental association and prediction',
  'S28':'Legacy Gardella sensitivities from Table 3A'}
def group(n):
 if n.startswith('A4_A5'):return 'S26 / S27'
 if n.startswith('A1'):return 'S23'
 if n.startswith('A2'):return 'S24'
 if n.startswith('A3'):return 'S25'
 if n.startswith('A5'):return 'S27'
 if n.startswith('A4') or n in ('historical_individual_screen','post_selection_associations'):return 'S26'
 raise RuntimeError(n)
sc={}
for source in audit.worksheets:
 name='Audit index' if source.title=='Index' else source.title
 ws=old.create_sheet(name)
 for key,dim in source.column_dimensions.items():
  ws.column_dimensions[key].width=dim.width
 for key,dim in source.row_dimensions.items():
  if dim.height:ws.row_dimensions[key].height=dim.height
 for item in source._cells.values():
  if item.value is None and not item.has_style:continue
  t=ws.cell(item.row,item.column,item.value); sid=item.style_id
  if sid not in sc:
   for att in ('font','fill','border','alignment','protection','number_format'):setattr(t,att,copy(getattr(item,att)))
   sc[sid]=copy(t._style)
  else:t._style=copy(sc[sid])
  if item.hyperlink:
   link=copy(item.hyperlink)
   if link.location:link.location=link.location.replace("'Index'!","'Audit index'!").replace('Index!','\'Audit index\'!')
   t.hyperlink=link
 for region in source.merged_cells.ranges:ws.merge_cells(str(region))
 ws.freeze_panes=source.freeze_panes;ws.auto_filter.ref=source.auto_filter.ref;ws.sheet_view.showGridLines=source.sheet_view.showGridLines
def style(ws,widths):
 ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
 for i,width in enumerate(widths,1):ws.column_dimensions[get_column_letter(i)].width=width
 for c in ws[1]:
  c.fill=PatternFill('solid',fgColor='214E62');c.font=Font(name='Calibri',size=11,bold=True,color='FFFFFF');c.alignment=Alignment(wrap_text=True,vertical='center')
 ws.row_dimensions[1].height=30;ws.sheet_view.showGridLines=False
def link(ws,row,col,name):
 c=ws.cell(row,col);c.hyperlink=Hyperlink(ref=c.coordinate,location="'"+name+"'!A1",display=str(c.value))
 c.font=Font(name='Calibri',color='176986',underline='single')
# Preserve the source rows and legacy sheet names. The primary index adds an entry point to each new table family.
audit_map=old.create_sheet('Supplement map')
audit_map.append(['Supplementary table','Analysis or resource','Worksheet','Source file or purpose'])
audit_map.append(['Navigation','All source tables, variable definitions and archives','Audit index','Frozen audit table catalogue'])
audit_map.append(['Navigation','Populations and estimands','Reading guide','Source-specific definitions'])
audit_map.append(['Navigation','Available draw-level aggregates','Replicates','Members of D138_Robustness_Reproducibility.zip'])
for row in audit['Index'].iter_rows(min_row=6,values_only=True):
 n,resource,path,*rest=row
 if n=='Replicates':continue
 audit_map.append([group(n),resource,n,path])
fixed=old.create_sheet('S24_Fixed_Fig2A')
header=['system','ME/CFS','Controls','Observed RMS ratio','P5','Median','P95','Fixed draws']
fixed.append(header)
with (baseline/'aggregates/donor_resampling.csv').open(encoding='utf8') as f:
 archived=list(csv.DictReader(f))
rs={r['system']:r for r in archived if r['context']=='QC957'}
families=['ALL','Amino Acid','Carbohydrate','Cofactors and Vitamins','Energy','Lipid','Nucleotide','Partially Characterized Molecules','Peptide','Unannotated','Xenobiotics']
assert all(n in rs for n in families)
frows=[]
for n in families:
 r=rs[n];row=[n,int(r['P']),int(r['C']),float(r['ratio']),float(r['resample_p05']),float(r['resample_median']),float(r['resample_p95']),int(r['valid_draws'])]
 assert row[-1]==300
 frows.append(row);fixed.append(row)
style(fixed,[34,13,13,20,19,19,19,16])
audit_map.append(['S24','Legacy Figure 2A: marginal 5th–95th percentiles, fixed projection','S24_Fixed_Fig2A','v012 donor_resampling.csv; all ten families and combined profile; distinct from simultaneous bands in S26.'])
a=load_workbook(baseline/'outputs/tables/Article_tables.xlsx',read_only=True)
rows=list(a['T3'].values); end=next(i for i,row in enumerate(rows) if row[0]=='B. BioMapAI')
assert end==13
t28=old.create_sheet('S28_Original_T3A')
for r in rows[:end]:t28.append(r)
style(t28,[36,27,25,25])
audit_map.append(['S28','Gardella, original Table 3A comparisons and ranges','S28_Original_T3A','v012 Article_tables.xlsx, T3; 63 ME/CFS and 56 controls.'])
for i in range(2,audit_map.max_row+1):link(audit_map,i,3,audit_map.cell(i,3).value)
style(audit_map,[23,47,38,95])
for row in audit_map.iter_rows(min_row=2):
 for c in row:
  c.alignment=Alignment(wrap_text=True,vertical='center')
idx=old['Index']
idx.append(['Supplement map','Guide to new table groups and original sensitivity estimates','Jump to A1–A5 or the original Table 3A'])
link(idx,idx.max_row,1,'Supplement map')
for k,t in groups.items():
 first=next(r for r in range(2,audit_map.max_row+1) if audit_map.cell(r,1).value==k)
 idx.append([k,t,'See Supplement map for all corresponding worksheets.']);c=idx.cell(idx.max_row,1)
 c.hyperlink=Hyperlink(ref=c.coordinate,location="'Supplement map'!A"+str(first));c.font=Font(color='176986',underline='single')
idx.auto_filter.ref=idx.dimensions
old.save(dest); old.close()
check=load_workbook(dest,read_only=True);v012=load_workbook(legacy_path,read_only=True)
def equal(a,b):
 if isinstance(a,(float,int)) and isinstance(b,(float,int)):return math.isclose(a,b,abs_tol=1e-14,rel_tol=1e-14)
 return a==b
def compare(base,new,top=None):
 nr=0;nc=0
 src=base.iter_rows(values_only=True)
 target=new.iter_rows(max_row=top or new.max_row,values_only=True)
 for aa,bb in zip(src,target,strict=True):
  assert len(aa)==len(bb) and all(equal(x,y) for x,y in zip(aa,bb)),(base.title,nr)
  nr+=1;nc+=len(aa)
 return nr,nc
validation={}
for n in legacy:validation[n]=compare(v012[n],check[n],v012[n].max_row)
for n in auditnames:validation['audit/'+n]=compare(audit[n],check['Audit index' if n=='Index' else n])
for r1,r2 in zip([header,*frows],check[fixed.title].values,strict=True):
 assert all(equal(x,y) for x,y in zip(r1,r2,strict=True))
for r1,r2 in zip(rows[:end],check[t28.title].values,strict=True):assert all(equal(x,y) for x,y in zip(r1,r2,strict=True))
qa_source=source_qa
assert qa_source['sha256']==sha(audit_path)
def member_digest(z,name):
 with z.open(name) as f:return hashlib.file_digest(f,'sha256').hexdigest()
with zipfile.ZipFile(archive_path) as ar:
 for tab in audit['Replicates'].iter_rows(min_row=5,values_only=True):
  assert member_digest(ar,tab[1])==tab[-1]
normal=load_workbook(dest,read_only=False)
for sh in normal:
 for c in sh._cells.values():
  if c.hyperlink and c.hyperlink.location:
   label=c.hyperlink.location.split('!')[0].strip("'")
   assert label in normal.sheetnames,(sh.title,label)
normal.close()
qa={'file':dest.name,'sha256':sha(dest),'sheet_count':len(check.sheetnames),'prior_scientific_sheets':len(legacy)-1,'audit_sheet_count':len(auditnames),'old_and_audit_sheet_cell_checks':validation,'source_scientific_tables':qa_source['aggregate_tables'],'external_replicate_files_verified':len(qa_source['external_replicate_files']),'old_Fig2A_checked':len(frows),'old_T3A_rows_including_labels_checked':end,'source_legacy_sha':sha(legacy_path),'source_audit_sha':sha(audit_path),'table_map':groups}
(OUT/'workbook_qa.json').write_text(json.dumps(qa,indent=2))
print(dest,len(check.sheetnames),sha(dest))
