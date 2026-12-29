"""Compile and verify the aggregate A1–A5 workbook from the distributed audit tables."""
import argparse
import ast
import csv
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import zipfile
import openpyxl
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.utils import get_column_letter

BLOCKS=("A1_A2_BioMapAI","A2_Gardella","A3_BioMapAI","A4_A5_Gardella")
BRIEF={
 "A1_A2_BioMapAI":"BioMapAI baseline, 136 ME/CFS and 79 controls. The same donors contributed across all matrix branches.",
 "A2_Gardella":"Gardella, 168 donors for fitting. VO₂peak subset of 63 cases and 56 controls.",
 "A3_BioMapAI":"BioMapAI. Numbers depend on complete-case and common-support branches. C2 same-set sensitivity includes 118 cases and 58 controls.",
 "A4_A5_Gardella":"Gardella geometry, 168 donors. Functional analyses use up to 63 cases and 56 controls. Subsets, denominators and held-out sites are identified in the tables."}
NOTE_ROWS=[
 ("ME/CFS and controls","P refers to participants with ME/CFS and C refers to controls. F and M follow the archived sex coding. Individuals can contribute to several estimates."),
 ("Resources","BioMapAI is plasma metabolomics. Gardella is plasma cell-free RNA with VO₂peak. The audit estimates each resource separately."),
 ("RMS ratio","Case/control within-group root-mean-square pairwise distance. One indicates equal dispersion. D² is twice the trace of the sample covariance."),
 ("Chemical shares","Signed percentages relative to net patient-minus-control squared dispersion. Negative shares offset the direction of the family contrast. Sums for a subset can exceed 100%."),
 ("Scaling and dimensionality","B1 or refit_fixed_k refits the axes at the original dimension. B2 or refit_80 refits the axes and reselects dimensions at 80% variance. Fixed uses the original projection."),
 ("A1 near-zero denominators","Flags in A1_representations use 1% or 5% of control squared dispersion for |net Δ|. Retain Δj alongside shares. Nicotinate/nicotinamide has substantial cancellation."),
 ("A1 ranking","Use A1_all_pairwise_rankings for all contrasts and ties. An undefined correlation can arise if all ranks are tied. For fewer than k analytes, a top-k overlap statistic is inapplicable."),
 ("A2 sampling","Donors are resampled within the design, with multiplicity. Estimates are conditional on processed inputs. Intervals and sign/threshold frequencies are internal sensitivity summaries."),
 ("A2 pilot and Monte Carlo","BioMapAI uses 50 pilot and 2,000 primary draws. Gardella refit uses 5,000 draws; see the resource verification data. The historical BioMapAI fixed results used 300 draws."),
 ("Legacy references","Recovered BioMapAI fixed draws (see Replicates), old checks and historical Gardella pair-screen aggregates are included for provenance. Comparisons sharing donors are dependent."),
 ("A3 covariate scale","Original documented and released covariate scales govern. Source labels distinguish scaled QUEST laboratory values from routine clinical units. Consult A3_dictionary and A3_covariate_inventory."),
 ("A3 measurement floor","Baseline CRP is recorded at zero for 6/118 cases and 10/58 controls in the 176-person subset. The field does not establish an assay detection limit. See A3_marker_support."),
 ("A3 overlap","ESS is effective sample size; SMD is standardised mean difference. Inspect same-set and complete-case rows before attributing changes to adjustment."),
 ("A4 calibration","The permutation screen uses families of 53 molecular features per diagnosis, with a joint 106-cell screen. Stronger post-selection claims require independent evidence."),
 ("A4 probabilities","p_max_group and p_max_joint use group and joint maxima. Empirical probabilities use the plus-one convention. MCSE reflects finite permutation precision. Bootstrap ranges for chemical families have a different interpretation."),
 ("A5 functional scale","R² is a proportion and ΔR² is additive. The sign convention for held-out delta_RMSE_vs_M3 is candidate minus M3. Negative values indicate lower error. VO₂peak historical units remain unverified."),
 ("A5 validation","CV summaries and folds give aggregate errors. LOSO leaves one site out. Repeated folds share participants. See A5_fold_QA, A5_fold_composition and A5_inner_selection for sizes and model selection."),
 ("Missing and non-evaluable cells","Empty cells retain absent CSV values. A table with headers only documents zero records. Undefined slopes, correlations, unsupported arms and undefined shares are not zero. numeric 0 in an error difference can denote the reference model."),
 ("Replicate data","The Replicates sheet gives source path, logical dimensions, count field and file hashes. The corresponding compressed files accompany the workbook."),
 ("Precision","Numbers are stored numerically for calculations. Very long integers, including combinatorial assignment counts, are preserved as text. SHA-256 identifies the original full-precision source.")
]
BLOCK_ID={"A1_A2_BioMapAI":"BioMapAI chemistry and bootstrap","A2_Gardella":"Gardella geometry bootstrap","A3_BioMapAI":"BioMapAI covariates","A4_A5_Gardella":"Gardella calibration and prediction"}
BANNED_HEADERS={"donor","donor_id","donorid","participant_id","subject_id","subjectid","sample_id","sample_id_tp1","visit_key","gsm_id","patient_id","person_id","observed_individual","y_true","y_pred","yhat","predicted_individual","individual_prediction","observed_vo2peak","historical_vo2peak_value"}
NUMBER=re.compile(r'^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$',re.I)
INT=re.compile(r'^[+-]?\d+$')
GUID_OR_GEO=re.compile(r'(?:^GSM\d{5,}$|^[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}$)')
def csv_values(p):
    opener=gzip.open if p.name.endswith('.gz') else open
    with opener(p,'rt',encoding='utf-8-sig',newline='') as f:yield from csv.reader(f)
def convert(v):
    if v=='':return None
    if v in ('True','False'):return v=='True'
    if INT.fullmatch(v):
        if len(v.lstrip('+-'))>15:return v
        return int(v)
    if NUMBER.fullmatch(v):
        x=float(v);return x if math.isfinite(x) else v
    return v
def hashfile(p):
    with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def names(base):
    out=[]
    for b in BLOCKS:
        files=set((base/b/'tables').glob('*.csv'))|set((base/b/'tables').glob('*.csv.gz'))|set((base/b/'tables').glob('*.npz'))
        files.update((base/b).glob('*.csv')) if b=='A4_A5_Gardella' else None
        files.update((base/b/'docs').glob('*.csv')) if b=='A4_A5_Gardella' else None
        out+=sorted(files)
    return out
def safe_title(stem,wb):
    s=re.sub(r'[\[\]*?:/\\]','_',stem)
    if s in ('axis_summary','correlations_summary','paired_refit_minus_fixed'):s='A2G_'+s
    if s=='historical_pair_screen':s='A4_historical_pairs'
    t=s[:31];i=1
    while t in wb.sheetnames:i+=1;t=s[:27]+'_'+str(i)
    return t
def link(cell,target):
    escaped=target.replace("'","''")
    cell.hyperlink=Hyperlink(ref=cell.coordinate,location="'"+escaped+"'!A1",display=str(cell.value))
    cell.font=Font(name='Calibri',color='007575',underline='single',size=11)
def headers(ws,n):
    for c in ws[n]:
        c.fill=PatternFill('solid',fgColor='215263');c.font=Font(name='Calibri',bold=True,color='FFFFFF',size=10)
        c.alignment=Alignment(vertical='center',wrap_text=True)
    ws.row_dimensions[n].height=32
def front(ws,title,tag):
    ws.append([title]);ws['A1'].font=Font(name='Calibri',size=15,color='163C50',bold=True)
    ws.append([tag]);ws['A2'].font=Font(name='Calibri',italic=True,color='547080')
    ws.append(['Return to Index']);link(ws['A3'],'Index')
def dimension(p):
    if p.suffix=='.npz':
        dims=[]
        with zipfile.ZipFile(p) as z:
            for mn in z.namelist():
                with z.open(mn) as h:
                    assert h.read(6)==b'\x93NUMPY'
                    version=h.read(2)[0];size=struct.unpack('<H' if version==1 else '<I',h.read(2 if version==1 else 4))[0]
                    hdr=ast.literal_eval(h.read(size).decode('latin-1').strip());dims.append((mn[:-4],hdr['shape']))
        arr=dict(dims)['values'];return arr[0],arr[-1],f'{arr[0]-1} draws, plus original row',', '.join(k+' '+str(v) for k,v in dims)
    it=csv_values(p);h=next(it);n=0;uni=set();keys=[h.index(c) for c in ('phase','release','group','model','draw','rep','replicate') if c in h]
    idx=next((h.index(c) for c in ('draw','rep','replicate') if c in h),None)
    maxi={}
    for r in it:
        n+=1;assert len(r)==len(h)
        if idx is not None:uni.add(r[idx])
        if 'phase' in h and idx is not None:
            ph=r[h.index('phase')];maxi[ph]=max(maxi.get(ph,0),int(r[idx]))
    note=(f'{len(uni)} distinct draw labels' if idx is not None else 'See row structure')
    if maxi:note+='; phase maxima '+str(maxi)
    return n,len(h),note,'rows × fields; '+', '.join(h)[:290]
def same(a,b):
    if type(a)==bool or type(b)==bool:return type(a)==type(b) and a==b
    if isinstance(a,(float,int)) and isinstance(b,(float,int)):
        return math.isclose(a,b,rel_tol=1e-13,abs_tol=1e-300)
    return a==b
def anchor(bundle,name,keys,field,reference,absdelta):
    h,data=bundle[name]; ix=[h.index(x) for x in keys]
    hit=[r for r in data if all(r[i]==v for i,v in zip(ix,keys.values()))]
    assert len(hit)==1,(name,keys,hit[:2])
    val=hit[0][h.index(field)];assert abs(val-reference)<=absdelta,(name,field,val,reference)
    return {'source':name,'filter':keys,'field':field,'reopened_value':val}
def build(base,out,qa_file):
    sources=names(base);book=Workbook();idx=book.active;idx.title='Index';notes=book.create_sheet('Reading guide');rep=book.create_sheet('Replicates')
    front(idx,'D138 | Supplementary robustness tables','BioMapAI and Gardella • A1–A5 • exploratory methodological audit')
    idx['A3']='Read populations, units and limitations';link(idx['A3'],notes.title)
    idx.append(['Open replicate-file register']);link(idx['A4'],rep.title)
    idx.append(['Worksheet or register','Resource','Source file relative to audit package root','Rows','Fields','SHA-256'])
    front(notes,'Reading guide and conventions','Read the source-specific terms and denominators alongside each estimate.')
    notes.append(['Topic','Definition']);headers(notes,4)
    for r in NOTE_ROWS:
        notes.append(list(r));notes.cell(notes.max_row,2).alignment=Alignment(wrap_text=True,vertical='center');notes.row_dimensions[notes.max_row].height=43
    notes.column_dimensions['A'].width=37;notes.column_dimensions['B'].width=108;notes.freeze_panes='A5'
    front(rep,'Replicate files distributed separately','The following files contain all saved draw-level summaries. Group statistics can repeat the same draw label.')
    rep.append(['Resource','File relative to package root','Format','Rows or first axis','Fields or last axis','Draw labels','Shape or columns','SHA-256']);headers(rep,4)
    maps={};counts={};meta=[];private_scans=0
    for p in sources:
        rel=p.relative_to(base).as_posix();b=rel.split('/')[0];digest=hashfile(p)
        if p.suffix=='.npz' or p.name.endswith('.csv.gz'):
            n,k,note,dims=dimension(p);rep.append([b,rel,'NPZ' if p.suffix=='.npz' else 'CSV.gz',n,k,note,dims,digest]);dest='Replicates';n0=n
        else:
            it=csv_values(p);h=next(it)
            assert not (set(x.lower().strip() for x in h)&BANNED_HEADERS),(rel,h)
            ws=book.create_sheet(safe_title(p.stem,book));dest=ws.title;front(ws,p.stem,BRIEF[b]);ws.append([rel]);ws.append(h);headers(ws,5)
            widths=[len(t) for t in h];n0=0;blank=Counter()
            for i,r in enumerate(it):
                assert len(r)==len(h),(p,i);vals=[convert(v) for v in r]
                assert not any(isinstance(v,str) and GUID_OR_GEO.fullmatch(v) for v in vals),(p,i)
                ws.append(vals)
                for j,v in enumerate(vals):
                    cell=ws.cell(i+6,j+1)
                    if isinstance(v,str):cell.data_type='s'
                    if v is None:blank[h[j]]+=1
                    if i<100:widths[j]=max(widths[j],min(72,len(str(v)) if v is not None else 0))
                n0+=1;private_scans+=1
            k=len(h);counts[rel]={'rows':n0,'fields':k,'blank_by_column':dict(blank),'sha256':digest};maps[rel]=ws.title
            for j,wd in enumerate(widths):ws.column_dimensions[get_column_letter(j+1)].width=min(max(wd+2,12),62)
            ws.freeze_panes='B6';ws.auto_filter.ref=f'A5:{get_column_letter(k)}{n0+5}';ws.sheet_view.showGridLines=False
        idx.append([dest,BLOCK_ID[b],rel,n0,k,digest]);link(idx.cell(idx.max_row,1),dest)
        meta.append((rel,dest,n0,k))
    headers(idx,5);idx.freeze_panes='A6';idx.auto_filter.ref=f'A5:F{idx.max_row}'
    for ws,widths in [(idx,[34,35,86,12,12,66]),(rep,[24,85,13,17,16,35,80,66])]:
        for i,w in enumerate(widths):ws.column_dimensions[get_column_letter(i+1)].width=w
        ws.sheet_view.showGridLines=False
    rep.freeze_panes='C5';rep.auto_filter.ref=f'A4:H{rep.max_row}'
    out.parent.mkdir(parents=True,exist_ok=True)
    book.save(out);book.close()
    actual=load_workbook(out,read_only=True,data_only=False);bag={};numeric=0;seen=0
    for p in sources:
        rel=p.relative_to(base).as_posix()
        if rel not in maps:continue
        sh=actual[maps[rel]];it=csv_values(p);h=next(it);contents=sh.iter_rows(min_row=5,values_only=True)
        assert list(next(contents))==h
        retain=[];readrows=0
        for r,vr in zip(it,contents,strict=True):
            expected=[convert(v) for v in r];assert len(vr)==len(expected)
            assert all(same(v,w) for v,w in zip(expected,vr)),(rel,readrows,[(v,w) for v,w in zip(expected,vr) if not same(v,w)][:3])
            numeric+=sum(isinstance(x,(int,float)) for x in vr);readrows+=1
            if p.stem in {'A1_representations','A2_summary','correlations_summary','A3_C2_same_176','A4_screen','A5_cv_summary','A4_simultaneous_metabolic','A5_nested_comparisons'}:retain.append(vr)
        assert readrows==counts[rel]['rows'];seen+=readrows
        bag[p.stem]=(h,retain)
    anchors=[
        anchor(bag,'A1_representations',{'context':'QC957','system':'Energy','representation':'PCA80'},'fixed_trio_share',75.7767,.001),
        anchor(bag,'A1_representations',{'context':'QC957','system':'Energy','representation':'No PCA'},'fixed_trio_share',85.5702,.001),
        anchor(bag,'A2_summary',{'mode':'refit_B2','system':'Energy','estimand':'RMS ratio'},'p05',.6730,.0001),
        anchor(bag,'correlations_summary',{'branch':'refit_80','group':'P','measure':'unit_PC1'},'point',-.32412676,.0001),
        anchor(bag,'A3_C2_same_176',{'model':'C2_same_176','branch':'residual_fixed','system':'Energy'},'ratio',.681488,.000001),
        anchor(bag,'A4_screen',{'release':'continuous','group':'P','feature':'coordinate|metabolic PC1'},'p_max_joint',.286371,.000001),
        anchor(bag,'A4_simultaneous_metabolic',{'mode':'refit_B2','system':'Energy'},'simul95_high',.863,.001),
        anchor(bag,'A5_cv_summary',{'scheme':'5fold','group':'P','model':'M4'},'delta_RMSE_vs_M3',-.253546,.000001)]
    assert private_scans==seen and list(actual.sheetnames[:3])==['Index','Reading guide','Replicates']
    assert len(actual.sheetnames)==len(maps)+3
    # Open normal mode to check internal Excel hyperlink targets, omitted by read-only mode.
    normal=load_workbook(out);assert all(normal['Index'].cell(i,1).hyperlink.location.strip("'").split("'!A1")[0] in normal.sheetnames for i in range(6,normal['Index'].max_row+1))
    normal.close();actual.close()
    rep_paths=[f for f,d,_,_ in meta if d=='Replicates']
    qa={'workbook':out.name,'sha256':hashfile(out),'sheet_count':len(maps)+3,'aggregate_tables':len(maps),'aggregate_rows_checked':seen,'numeric_cells_checked':numeric,'sources':counts,'external_replicate_files':rep_paths,'anchors':anchors,'supplement_note':'Source rows/columns and every reopened aggregate cell matched the CSV, with numeric Excel round-trip tolerance 1e-13 relative. Historical person-level identifiers, individual phenotypes and individual predictions are excluded. Multi-cell aggregate summaries can contain small stratum counts.','population_and_assay_floor_notes':True}
    qa_file.parent.mkdir(parents=True,exist_ok=True);qa_file.write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:qa[k] for k in ['sheet_count','aggregate_tables','aggregate_rows_checked','numeric_cells_checked','sha256']}))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('audit_root',type=Path);ap.add_argument('workbook',type=Path);ap.add_argument('qa_file',type=Path);a=ap.parse_args();build(a.audit_root,a.workbook,a.qa_file)
