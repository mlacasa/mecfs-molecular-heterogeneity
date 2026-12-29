"""Assemble A2 metabolic panels and published Gardella panel from original tables."""
import importlib.util
from bio_report import *
from threadpoolctl import threadpool_limits
def main():
    gardella=Path(os.environ.get("D138_A2_GARDELLA",WORK.parent/"A2_Gardella"))
    loader=importlib.util.spec_from_file_location("gardella_bootstrap_panel",gardella/"code/figure.py")
    mod=importlib.util.module_from_spec(loader);loader.loader.exec_module(mod)
    data,systems,metrics=load_draws()
    src={}
    for m,mode in enumerate(MODES):
        for name in FAMILY:
            j=systems.index(name);p=data[:,m,j,0];c=data[:,m,j,1]
            src[(name,mode,"RMS ratio")]=np.sqrt(p/c)
            if name=="Energy":
                x=sum(data[:,m,j,metrics.index("delta__"+s)] for s in TRIO)
                with np.errstate(divide='ignore'):src[(name,mode,"fixed three share (%)")]=100*x/(p-c)
    figures(src,pd.read_csv(OUT/"A4_simultaneous_metabolic.csv"))
    fig,axes=plt.subplots(2,2,figsize=(8.45,6.0),layout="constrained")
    draw_metabolic_bootstrap(axes.flat,src);mod.draw_d(axes[1,1],gardella/"tables")
    save(fig,"A2_donor_bootstrap")
    files=[gardella/"code/figure.py",gardella/"tables/correlations_summary.csv",gardella/"tables/axis_summary.csv"]
    (OUT/"A2_gardella_panel_inputs.json").write_text(json.dumps({str(f.relative_to(gardella)):sha(f) for f in files},indent=2))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
