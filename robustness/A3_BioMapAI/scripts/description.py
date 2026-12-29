"""Column dictionary and release QA using only aggregates and graphics."""
import csv
import gzip
import json
import struct
import xml.etree.ElementTree as ET
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
TAB=ROOT/'tables'
D={
'model':'C0 marginal; C1 age/sex; C2 age/sex/BMI; C4_renal adds creatinine; C4_inflammation adds CRP; C2_same_176 uses exact C4 donors.',
'branch':'full_fixed or complete_fixed preserves the original scores; residual_fixed projects adjusted values on the original basis; residual_refit re-estimates residual SD/PCA; complete_refit re-estimates unadjusted SD/PCA; overlap_fixed applies overlap weights to original scores; no_PCA branches use standardised chemical coordinates.',
'system':'Chemical family or separately fitted chemical subfamily, using vendor labels.',
'field':'Source field or internal covariate name.','covariate':'Available input covariate or candidate unavailable from the linked data.','source':'Deposited table or metadata source.','definition':'Field definition, categories or scale.','role':'Use in the prespecified analysis or reason for omission.',
'group':'ME/CFS or P, controls or C.','total':'Baseline group size before covariate exclusions.','available':'Nonmissing values among the baseline QC957 donors. Blank for an unverified field.','missing':'Unavailable among the baseline QC957 donors if a deposited field exists.','distinct':'Number of unique values in the reported group and sample.','at_minimum':'Number with smallest observed value in this group.','at_maximum':'Number with largest observed value in this group.','most_frequent_fraction':'Proportion at the most frequent value among nonmissing observations.','categories':'Original labels or numeric codes when at most five values exist.','minimum':'Minimum observed value. Quest is on a 0–1 scale.','maximum':'Maximum observed value. Quest is on a 0–1 scale.',
'n':'Nominal number of complete donors.','effective_n':'Inverse sum of squared normalised weights.','weighted_supported':'Whether prespecified propensity and balance checks passed in both groups.','support_pass':'Whether all prespecified support diagnostics passed in both groups.','n_outside_range':'Donors outside the intersection of observed propensities; reported without trimming.','inside_fraction':'Fraction within the empirical intersection of the two group propensity ranges.','weight_raw_min':'Smallest unnormalised overlap weight.','weight_raw_max':'Largest unnormalised overlap weight.','max_normalized_weight':'Largest share of the total within-group overlap weight.','n_trimmed':'Number of complete donors removed by propensity trimming.','overlap_low':'Lower limit of empirical between-group propensity overlap.','overlap_high':'Upper limit of empirical between-group propensity overlap.','SMD_before':'Patient-minus-control unweighted mean difference divided by pooled within-group SD.','SMD_after':'Weighted mean difference divided by the same unweighted within-group SD.','analyte':'Vendor chemical name.','var_P':'Patient coordinate variance.','var_C':'Control coordinate variance.','delta_RMS2':'Twice the patient-minus-control coordinate variance, signed.','signed_percent':'100 times the chemical contribution divided by the net signed contrast.','features':'Number of eligible variables in the block.','dimensions':'Number of coordinates retained in this branch.','ratio':'Patient RMS divided by control RMS.','net_RMS2':'Patient RMS squared minus control RMS squared.','fixed_three_share':'Net signed percentage due to succinate, fumarate and malate in the indicated system.','pyridoxal_share':'Net signed percentage due to pyridoxal in the indicated system.','pyridoxate_share':'Net signed percentage due to pyridoxate in the indicated system.','full_cohort_RMS':'C0 patient/control RMS ratio at baseline (fixed representation).','complete_case_RMS':'Unadjusted patient/control RMS ratio on the donors complete for this model.','adjusted_fixed_RMS':'Residual patient/control RMS ratio using the archived basis.','adjusted_refit_RMS':'Residual patient/control RMS ratio using rescaled and recalculated PCA.','balanced_RMS':'Overlap-weighted patient/control RMS ratio with original fixed basis.',
'low':'2.5th bootstrap percentile.','high':'97.5th bootstrap percentile.','successful':'Number of finite bootstrap estimates.','failed':'Number of nonfinite bootstrap estimates.','rep':'Stratified bootstrap draw number (0–1999).','discrepancy':'Explicit weighted distinct-pair mean squared distance minus twice weighted covariance trace.','marker':'Quest baseline marker on the processed scale.','below_other_min':'Donors below the opposite group minimum.','above_other_max':'Donors above the opposite group maximum.','n_floor_zero':'Donors with deposited value exactly zero.'}
def describe(name,col):
    if col in D:return D[col]
    if col in ['median','min','max','q25','q75','q95','q99']:return 'Quantile or range of the deposited marker.' if name=='A3_marker_support.csv' else 'Median of the bootstrap RMS-ratio estimates.'
    if col.startswith('ps_'):return 'Group-specific fitted propensity '+col[3:]+'.'
    if col.startswith(('n_','excluded_','ess_','rms_','effective_n_')):
        prefix,group=col.rsplit('_',1)
        return {'n':'Nominal complete donors','excluded':'Donors omitted owing to missing covariates','ess':'Effective donor count','effective_n':'Effective donor count','rms':'Root-mean-square distance between distinct donors'}[prefix]+', '+('patients.' if group=='P' else 'controls.')
    if name.endswith('draws.csv.gz'):return 'Bootstrap patient/control RMS ratio for '+col+'.'
    raise KeyError((name,col))
dictionary=[];sizes={}
for file in sorted([*TAB.glob('*.csv'),*TAB.glob('*.csv.gz')]):
    if file.name=='A3_dictionary.csv':continue
    op=gzip.open if file.suffix=='.gz' else open
    with op(file,'rt',encoding='utf8',newline='') as f:
        rows=csv.reader(f);header=next(rows);sizes[file.name]=sum(1 for _ in rows)
    for col in header:dictionary.append([file.name,col,describe(file.name,col)])
with (TAB/'A3_dictionary.csv').open('w',encoding='utf8',newline='') as f:
    writer=csv.writer(f);writer.writerow(['file','column','definition']);writer.writerows(dictionary)
fig=ROOT/'figures'
with (fig/'Figure_A3.png').open('rb') as f:
    assert f.read(8)==b'\x89PNG\r\n\x1a\n'
    size=None;ppm=None
    while True:
        n,=struct.unpack('>I',f.read(4));kind=f.read(4)
        if kind==b'IHDR':size=struct.unpack('>II',f.read(8));f.seek(n-8,1)
        elif kind==b'pHYs':ppm=struct.unpack('>IIB',f.read(n))
        else:f.seek(n,1)
        f.seek(4,1)
        if kind==b'IEND':break
assert ppm and abs(ppm[0]*.0254-600)<.1
svg=ET.parse(fig/'Figure_A3.svg').getroot()
pdf=(fig/'Figure_A3.pdf').read_bytes()
assert b'/FontFile2' in pdf and b'/Subtype /Image' not in pdf
assert not any(el.tag.endswith('image') for el in svg.iter())
data={'table_rows':sizes,'png_px':size,'png_dpi':ppm[0]*.0254,'vector_PDF':True,'embedded_font_PDF':True,
      'vector_SVG':True,'svg_viewBox':svg.attrib['viewBox'],'visual_check':'Four-panel render inspected, titles shortened to fit margins; numeric and axis labels checked.'}
(ROOT/'verification/figure_and_tables.json').write_text(json.dumps(data,indent=2))