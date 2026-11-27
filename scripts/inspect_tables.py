import sys, os, pandas as pd
d = sys.argv[1]
a = pd.read_csv(os.path.join(d,"ARG.tsv"), sep="\t", usecols=["run_accession","refSequence","fragmentCountAln","bacterial_fragment","refSequence_length"])
dv = pd.read_csv(os.path.join(d,"diversity.tsv"), sep="\t")
an = pd.read_csv(os.path.join(d,"ResFinder_anno.tsv"), sep="\t")
m = pd.read_csv(os.path.join(d,"metadata.tsv"), sep="\t", usecols=["run_accession"])
print("runs: metadata", m.run_accession.nunique(), "| ARG table", a.run_accession.nunique(), "| diversity", dv.run_accession.nunique())
print("diversity categories:", dv.category.value_counts().to_dict())
print("ARG-category n==0 rows:", (dv[dv.category=="ARG"].n==0).sum())
print("anno types:", an.anno_type.value_counts().to_dict())
cls = an[an.anno_type=="Class"]
print("genes", cls.gene.nunique(), "| genes with >1 class:", (cls.groupby("gene").size()>1).sum())
print("classes:", cls.anno_value.value_counts().to_dict())
print("ARG genes not in anno:", len(set(a.refSequence)-set(cls.gene)))
bf = a.groupby("run_accession").bacterial_fragment.first()
print("bacterial_fragment quantiles:", bf.quantile([.01,.05,.1,.25,.5,.9]).round(0).to_dict())
print("runs with bacterial_fragment < 1e5:", (bf<1e5).sum(), "| <1e4:", (bf<1e4).sum())
print("fragmentCountAln integer?", (a.fragmentCountAln%1==0).mean().round(3))
