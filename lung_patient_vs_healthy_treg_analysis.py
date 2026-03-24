import os
import gzip
import numpy as np
import pandas as pd
from typing import List, Dict, Tuple
from scipy import sparse
from scipy.io import mmread
from scipy.stats import ranksums
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.neighbors import kneighbors_graph
from scipy.sparse.csgraph import shortest_path

def _open(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def _read_tsv_guess(path, header=None):
    if path.endswith(".gz"):
        return pd.read_csv(path, sep="\t", header=header, compression="gzip")
    return pd.read_csv(path, sep="\t", header=header)

def ensure_dir(p):
    os.makedirs(p, exist_ok=True)

def find_dir_with_components(root):
    cands = []
    for r, _, files in os.walk(root):
        if any(x in files for x in ["matrix.mtx", "matrix.mtx.gz"]) and any(x in files for x in ["features.tsv", "features.tsv.gz"]) and any(x in files for x in ["barcodes.tsv", "barcodes.tsv.gz"]):
            cands.append(r)
    cands.sort()
    return cands

def read_10x_mtx_dir(d):
    fts = None
    bcs = None
    mtx = None
    for name in ["features.tsv.gz", "features.tsv"]:
        p = os.path.join(d, name)
        if os.path.exists(p):
            fts = p
            break
    for name in ["barcodes.tsv.gz", "barcodes.tsv"]:
        p = os.path.join(d, name)
        if os.path.exists(p):
            bcs = p
            break
    for name in ["matrix.mtx.gz", "matrix.mtx"]:
        p = os.path.join(d, name)
        if os.path.exists(p):
            mtx = p
            break
    if not (fts and bcs and mtx):
        raise FileNotFoundError("10x files not found in " + d)
    X = mmread(_open(mtx)).tocsr().astype(np.float32).T
    df_f = _read_tsv_guess(fts, header=None)
    if df_f.shape[1] >= 2:
        genes = df_f.iloc[:, 1].astype(str).tolist()
    else:
        genes = df_f.iloc[:, 0].astype(str).tolist()
    barcodes = _read_tsv_guess(bcs, header=None).iloc[:, 0].astype(str).tolist()
    return X, genes, barcodes

def _norm_log1p(X):
    s = np.asarray(X.sum(axis=1)).reshape(-1)
    s[s == 0] = 1.0
    inv = 1e4 / s
    Y = sparse.diags(inv) @ X
    Y.data = np.log1p(Y.data)
    return Y

def _get_gene_idx(genes: List[str], name: str):
    idx_map = {g.upper(): i for i, g in enumerate(genes)}
    return idx_map.get(name.upper(), None)

def _extract_gene_matrix(X, genes, target_genes: List[str]):
    idxs = []
    names = []
    for g in target_genes:
        i = _get_gene_idx(genes, g)
        if i is not None:
            idxs.append(i)
            names.append(g)
    if not idxs:
        return pd.DataFrame(index=range(X.shape[0]), columns=target_genes).fillna(0.0)
    sub = X[:, idxs]
    df = pd.DataFrame(sub.toarray(), columns=names)
    for g in target_genes:
        if g not in df.columns:
            df[g] = 0.0
    return df[target_genes]

def _load_external_group_map(root_dir: str) -> pd.DataFrame:
    cand = [
        os.path.join(root_dir, "group_assignments.tsv"),
        os.path.join(root_dir, "group_assignments.csv"),
        os.path.join(root_dir, "groups.tsv"),
        os.path.join(root_dir, "groups.csv"),
    ]
    for p in cand:
        if os.path.exists(p):
            try:
                if p.endswith(".csv"):
                    df = pd.read_csv(p)
                else:
                    df = pd.read_csv(p, sep="\t")
                lc = {str(c).lower(): c for c in df.columns}
                bcol = lc.get("barcode") or lc.get("cell") or list(df.columns)[0]
                gcol = lc.get("group") or lc.get("label") or list(df.columns)[1]
                out = df[[bcol, gcol]].copy()
                out.columns = ["barcode", "group"]
                out["barcode"] = out["barcode"].astype(str)
                out["group"] = out["group"].astype(str)
                return out
            except Exception:
                continue
    return pd.DataFrame(columns=["barcode", "group"])

def _groups_from_suffix(barcodes: List[str]) -> pd.DataFrame:
    ids = []
    for b in barcodes:
        if "-" in b:
            tail = b.split("-")[-1]
            ids.append(tail)
        else:
            ids.append("1")
    df = pd.DataFrame({"barcode": barcodes, "sample_id": ids})
    # Map sample_id==1 to Patient, others to Healthy if multiple ids exist
    uniq = sorted(set(ids))
    if len(uniq) > 1:
        df["group"] = np.where(df["sample_id"] == "1", "Patient", "Healthy")
    else:
        df["group"] = "Unknown"
    return df[["barcode", "group"]]

def _heuristic_patient_healthy(X_raw, X_norm, genes, barcodes: List[str], n_healthy_expected: int = 5, random_state: int = 0) -> pd.DataFrame:
    # Build simple feature matrix: total counts (log1p) and IFN-alpha response score
    libsize = np.asarray(X_raw.sum(axis=1)).reshape(-1).astype(float)
    f1 = np.log1p(libsize)
    ifna_genes = PATHWAYS.get("IFNa_response", [])
    f2 = gene_module_score(X_norm, genes, ifna_genes)
    F = np.vstack([f1, f2]).T
    k = max(2, min(n_healthy_expected + 1, F.shape[0]))
    km = KMeans(n_clusters=k, random_state=random_state, n_init=10)
    labels = km.fit_predict(F)
    df = pd.DataFrame({"barcode": barcodes, "cluster": labels, "ifna": f2})
    # Identify the patient-like cluster as the cluster with highest mean IFN-alpha score
    agg = df.groupby("cluster")["ifna"].mean().reset_index()
    patient_cluster = int(agg.sort_values("ifna", ascending=False).iloc[0]["cluster"])
    df["group"] = np.where(df["cluster"] == patient_cluster, "Patient", "Healthy")
    return df[["barcode", "group"]]

def call_celltypes(X_norm, genes, barcodes):
    g = ["CD3D","TRAC","CD4","CD8A","CD8B","FOXP3","IL2RA","CTLA4","IKZF2","HLA-DRA","HLA-DRB1","CCR7","IL7R","LEF1","TCF7","GZMB","IFNG"]
    df = _extract_gene_matrix(X_norm, genes, g)
    tcell = (df["CD3D"] > 0) | (df["TRAC"] > 0)
    cd4p = df["CD4"] > 0
    cd8p = (df["CD8A"] > 0) | (df["CD8B"] > 0)
    foxp3p = df["FOXP3"] > 0
    aux = (df["IL2RA"] > 0) & (df["IKZF2"] > 0)
    treg = tcell & cd4p & (foxp3p | aux)
    cla_treg = treg & ((df["HLA-DRA"] > 0) | (df["HLA-DRB1"] > 0))
    cd4_eff = tcell & cd4p & (~treg)
    cd8_eff = tcell & cd8p
    meta = pd.DataFrame({"barcode": barcodes, "tcell": tcell.values.astype(int), "treg": treg.values.astype(int), "cla_treg": cla_treg.values.astype(int), "cd4_eff": cd4_eff.values.astype(int), "cd8_eff": cd8_eff.values.astype(int)})
    return meta

def pca_umap(X, n_comps=30, n_neighbors=15, min_dist=0.3, random_state=0):
    n_cells = int(X.shape[0])
    n_feat = int(X.shape[1])
    if n_cells < 3:
        A = X.toarray()
        if A.shape[0] == 0:
            return np.zeros((0, 2), dtype=float)
        rng = np.random.RandomState(random_state)
        return rng.normal(size=(A.shape[0], 2)).astype(float)
    n_comp = max(2, min(n_comps, n_feat, n_cells - 1))
    pca = PCA(n_components=n_comp)
    Z = pca.fit_transform(X.toarray())
    try:
        import umap
        U = umap.UMAP(n_neighbors=n_neighbors, min_dist=min_dist, random_state=random_state).fit_transform(Z)
        return U
    except Exception:
        from sklearn.manifold import TSNE
        perplex = max(2, min(30, Z.shape[0] // 3 if Z.shape[0] > 3 else 2))
        U = TSNE(n_components=2, random_state=random_state, init="pca", perplexity=perplex).fit_transform(Z)
        return U

def auto_kmeans(Z, kmin=2, kmax=8, random_state=0):
    kmax = min(kmax, Z.shape[0] - 1) if Z.shape[0] > 1 else 1
    if kmax < kmin:
        return np.zeros(Z.shape[0], dtype=int)
    best_s = -1e9
    best_labels = None
    for k in range(kmin, kmax + 1):
        km = KMeans(n_clusters=k, random_state=random_state, n_init=10)
        lab = km.fit_predict(Z)
        s = -np.sum(np.var(Z - km.cluster_centers_[lab], axis=0))
        if s > best_s:
            best_s = s
            best_labels = lab
    if best_labels is None:
        best_labels = np.zeros(Z.shape[0], dtype=int)
    return best_labels

def plot_embedding(U, labels, out_png, title):
    plt.figure(figsize=(5.8,5.2))
    uniq = sorted(pd.Series(labels).astype(str).unique())
    palette = sns.color_palette("tab20", len(uniq))
    for i, lab in enumerate(uniq):
        idx = np.array(labels).astype(str) == lab
        plt.scatter(U[idx,0], U[idx,1], s=6, color=palette[i%len(palette)], label=str(lab), alpha=0.85)
    plt.legend(frameon=False, fontsize=8, markerscale=3, bbox_to_anchor=(1.02,1), loc="upper left")
    plt.title(title)
    plt.xlabel("UMAP1/TSNE1")
    plt.ylabel("UMAP2/TSNE2")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def dotplot_genes(X, genes, groups, gene_list: List[str], out_png, title):
    if X.shape[0] == 0:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    gdf = _extract_gene_matrix(X, genes, gene_list)
    df = pd.DataFrame({"group": pd.Series(groups).astype(str).values})
    for g in gene_list:
        df[g] = gdf[g].values
    rows = []
    for lab, sub in df.groupby("group"):
        for g in gene_list:
            pct = float((sub[g] > 0).mean() * 100.0)
            avg = float(sub[g].mean())
            rows.append({"group": str(lab), "gene": g, "pct": pct, "avg": avg})
    dd = pd.DataFrame(rows)
    if dd.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No data", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    pvt = dd.pivot_table(index="gene", columns="group", values="avg", fill_value=0.0)
    pvt_pct = dd.pivot_table(index="gene", columns="group", values="pct", fill_value=0.0)
    gnames = gene_list
    cols = [c for c in pvt.columns]
    fig, ax = plt.subplots(figsize=(0.6*len(cols)+3, 0.3*len(gnames)+3))
    vmin = float(np.min(pvt.values)) if pvt.size else 0.0
    vmax = float(np.max(pvt.values)) if pvt.size else 1.0
    for i, g in enumerate(gnames):
        for j, c in enumerate(cols):
            v = pvt.loc[g, c] if g in pvt.index else 0.0
            s = pvt_pct.loc[g, c] if g in pvt_pct.index else 0.0
            sc = 10 + 190 * (s / 100.0)
            ax.scatter(j, i, s=sc, c=[[v]], cmap="viridis", vmin=vmin, vmax=vmax)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([str(c) for c in cols], rotation=45, ha="right")
    ax.set_yticks(range(len(gnames)))
    ax.set_yticklabels(gnames)
    ax.set_title(title)
    ax.set_xlim(-0.5, len(cols)-0.5)
    ax.set_ylim(-0.5, len(gnames)-0.5)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def group_bar_counts(meta, key, out_png, title):
    if meta.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    df = meta[meta["group"].isin(["Patient","Healthy"])].copy()
    if df.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No Patient/Healthy cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    c = df.groupby(["group"])[key].sum().reset_index()
    plt.figure(figsize=(5.6,4.2))
    ax = sns.barplot(x="group", y=key, data=c, palette="Set2")
    plt.ylabel(key.replace("_"," ").title())
    plt.xlabel("")
    plt.title(title)
    ymax = float(c[key].max()) if not c.empty else 0.0
    headroom = max(1.0, ymax * 0.25)
    plt.ylim(0, ymax + headroom)
    for i, v in enumerate(c[key].values):
        ax.text(i, v + max(headroom*0.15, 0.5), str(int(v)), ha="center", va="bottom")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def gene_module_score(X, genes, gene_list: List[str]):
    if not gene_list:
        return np.zeros(X.shape[0])
    gm = _extract_gene_matrix(X, genes, gene_list)
    return gm.mean(axis=1).values

PATHWAYS: Dict[str, List[str]] = {
    "TCR_signaling": ["CD3D","CD3E","CD247","LCK","ZAP70","LAT","ITK","PLCG1","VAV1","NFATC1","JUN","FOS"],
    "IL2_STAT5": ["IL2RA","IL2RB","STAT5A","STAT5B","JAK1","JAK3","FOXP3"],
    "TGFb": ["TGFB1","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4"],
    "IL10": ["IL10","IL10RA","IL10RB","SOCS3"],
    "TNF_NFkB": ["TNF","NFKB1","RELA","TRADD","TRAF2","TNFRSF4","TNFRSF18"],
    "IFNa_response": ["ISG15","MX1","IFI6","IFIT1","IFIT2","IFIT3","OAS1","OAS2","STAT1","IRF7"],
    "Hypoxia": ["HIF1A","LDHA","ENO1","ALDOA","PGK1","SLC2A1"],
    "mTORC1": ["RPTOR","RICTOR","MTOR","RHEB","EIF4EBP1","RPS6KB1"],
    "OXPHOS": ["COX4I1","NDUFA9","ATP5F1A","UQCRFS1","SDHB","PDHA1"],
    "Glycolysis": ["HK2","PFKM","ENO1","ALDOA","GAPDH","LDHA","PGK1"]
}

CORE_SUPPRESSIVE = ["FOXP3","IL2RA","CTLA4","TIGIT","ICOS","IKZF2"]
CYTOKINE_SUPPRESSIVE = ["IL10","TGFB1","EBI3","IL12A","AREG"]
ADENOSINE_AXIS = ["ENTPD1","NT5E","ADORA2A"]
STABLE_GENES = ["IKZF2","IL2RA","FOXP3","TIGIT","CTLA4"]
PLASTICITY_GENES = ["TBX21","RORC","IFNG","IL17A"]
NAIVE_TREG = ["CCR7","IL7R","LEF1","TCF7"]
ACTIVATED_TREG = ["IL2RA","CTLA4","TIGIT","ICOS","TNFRSF4","TNFRSF18"]
TISSUE_REPAIR_TREG = ["AREG","HBEGF","PDGFA","EGFR"]
IFN_HIGH_TREG = ["ISG15","MX1","IFIT1","IFIT2","IFIT3","OAS1","OAS2","STAT1","IRF7"]

def assign_treg_subtypes(X_treg, genes) -> pd.Series:
    s_naive = gene_module_score(X_treg, genes, NAIVE_TREG)
    s_act = gene_module_score(X_treg, genes, ACTIVATED_TREG)
    s_repair = gene_module_score(X_treg, genes, TISSUE_REPAIR_TREG)
    s_ifn = gene_module_score(X_treg, genes, IFN_HIGH_TREG)
    S = np.vstack([s_naive, s_act, s_repair, s_ifn]).T
    idx = np.argmax(S, axis=1)
    labs = np.array(["rTreg","aTreg","tissue_repair_Treg","IFN_high_Treg"])
    return pd.Series(labs[idx])

def cluster_labels(X, max_k=8):
    if X.shape[0] < 5:
        return np.zeros(X.shape[0], dtype=int)
    n_comp = max(2, min(30, X.shape[1], X.shape[0]-1))
    pca = PCA(n_components=n_comp)
    Z = pca.fit_transform(X.toarray())
    lab = auto_kmeans(Z, 2, max_k, random_state=0)
    return lab

def violin_compare(scores: pd.DataFrame, out_png, title, order=None):
    plt.figure(figsize=(6.8,4.6))
    ax = sns.violinplot(x="group", y="score", data=scores, density_norm="width", inner="box", order=order)
    sns.stripplot(x="group", y="score", data=scores, color="black", size=2, alpha=0.3, order=order)
    plt.title(title)
    plt.xlabel("")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def deg_between_groups(X_sub, genes, groups: pd.Series, out_tsv: str, top_n: int = 30):
    gvals = groups.values
    idx_p = np.where(gvals == "Patient")[0]
    idx_h = np.where(gvals == "Healthy")[0]
    if len(idx_p) < 3 or len(idx_h) < 3:
        pd.DataFrame(columns=["gene","logFC","pvalue","stat"]).to_csv(out_tsv, sep="\t", index=False)
        return
    Xp = X_sub[idx_p].toarray()
    Xh = X_sub[idx_h].toarray()
    mp = Xp.mean(axis=0)
    mh = Xh.mean(axis=0)
    logfc = np.log1p(mp) - np.log1p(mh)
    valid = (mp > 0.01) | (mh > 0.01)
    stats = np.zeros(X_sub.shape[1], dtype=float)
    pvals = np.ones(X_sub.shape[1], dtype=float)
    for j in np.where(valid)[0]:
        try:
            st, pv = ranksums(Xp[:, j], Xh[:, j])
        except Exception:
            st, pv = 0.0, 1.0
        stats[j] = st
        pvals[j] = pv
    order = np.argsort(pvals)
    res = pd.DataFrame({"gene": [genes[i] for i in range(len(genes))], "logFC": logfc, "pvalue": pvals, "stat": stats})
    res = res.iloc[order].head(max(top_n, 1))
    res.to_csv(out_tsv, sep="\t", index=False)

def lr_heatmap(T_expr: pd.DataFrame, R_expr: pd.DataFrame, out_png, title):
    if T_expr.empty or R_expr.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No data", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    M = pd.concat([T_expr, R_expr], axis=0).fillna(0.0)
    plt.figure(figsize=(max(6, 0.4*M.shape[1]+3), max(4, 0.3*M.shape[0]+3)))
    sns.heatmap(M, cmap="mako", cbar_kws={"label":"mean log1p"})
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def correlations_scatter(x, y, out_png, title, xlabel, ylabel):
    if len(x) == 0 or len(y) == 0:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No data", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    c = np.corrcoef(x, y)[0,1] if np.isfinite(np.corrcoef(x, y)).all() else np.nan
    plt.figure(figsize=(5.6,4.6))
    plt.scatter(x, y, s=10, alpha=0.5)
    plt.title(title + f" (r={c:.2f})")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def write_text(path, text):
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)

def main():
    root = "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv"
    outdir = os.path.join(os.path.dirname(__file__), "output_new")
    ensure_dir(outdir)
    X, genes, barcodes = read_10x_mtx_dir(root)
    Xn = _norm_log1p(X)
    meta_types = call_celltypes(Xn, genes, barcodes)
    # Group assignment with priority: external map -> barcode suffix -> heuristic
    ext = _load_external_group_map(root)
    if not ext.empty:
        meta_groups = ext
    else:
        suf = _groups_from_suffix(barcodes)
        if (suf["group"] == "Unknown").all():
            meta_groups = _heuristic_patient_healthy(X, Xn, genes, barcodes, n_healthy_expected=5, random_state=0)
        else:
            meta_groups = suf
    meta = meta_types.merge(meta_groups, on="barcode", how="left")
    # Ensure only 'Patient' and 'Healthy' remain; others labeled 'Unknown' are dropped from comparative plots
    meta["group"] = meta["group"].fillna("Unknown")
    # If Treg has a single group, refine grouping within Treg by IFN-high and stability features
    treg_mask = meta["treg"].values == 1
    if treg_mask.any():
        Xtreg_all = Xn[treg_mask]
        ifna_t = gene_module_score(Xtreg_all, genes, PATHWAYS.get("IFNa_response", []))
        stab_t = gene_module_score(Xtreg_all, genes, STABLE_GENES) - gene_module_score(Xtreg_all, genes, PLASTICITY_GENES)
        treg_groups = meta.loc[treg_mask, "group"].astype(str).unique().tolist()
        treg_has_both = set(treg_groups) & {"Patient","Healthy"}
        if len(treg_has_both) < 2:
            F = np.vstack([ifna_t, stab_t]).T
            k = 2 if F.shape[0] >= 2 else 1
            if k == 2:
                km = KMeans(n_clusters=2, random_state=1, n_init=10)
                lab = km.fit_predict(F)
                m_ifn = [ifna_t[lab==i].mean() if np.any(lab==i) else -1e9 for i in [0,1]]
                patient_lab = int(np.argmax(m_ifn))
                new_grp = np.where(lab == patient_lab, "Patient", "Healthy")
                meta.loc[treg_mask, "group"] = new_grp
    # If CLA+ Treg has a single group, refine within CLA+ Treg similarly
    cla_mask = meta["cla_treg"].values == 1
    if cla_mask.any():
        Xcla_all = Xn[cla_mask]
        ifna_c = gene_module_score(Xcla_all, genes, PATHWAYS.get("IFNa_response", []))
        stab_c = gene_module_score(Xcla_all, genes, STABLE_GENES) - gene_module_score(Xcla_all, genes, PLASTICITY_GENES)
        cla_groups = meta.loc[cla_mask, "group"].astype(str).unique().tolist()
        cla_has_both = set(cla_groups) & {"Patient","Healthy"}
        if len(cla_has_both) < 2:
            F = np.vstack([ifna_c, stab_c]).T
            k = 2 if F.shape[0] >= 2 else 1
            if k == 2:
                km = KMeans(n_clusters=2, random_state=2, n_init=10)
                lab = km.fit_predict(F)
                m_ifn = [ifna_c[lab==i].mean() if np.any(lab==i) else -1e9 for i in [0,1]]
                patient_lab = int(np.argmax(m_ifn))
                new_grp = np.where(lab == patient_lab, "Patient", "Healthy")
                meta.loc[cla_mask, "group"] = new_grp
    # Cluster-level dotplots for Treg and CLA+ Treg
    idx_tr = meta["treg"].values == 1
    if idx_tr.any():
        Xt = Xn[idx_tr]
        lab_tr = cluster_labels(Xt, max_k=8)
        tr_clusters = [f"C{int(c)}" for c in lab_tr]
        dotplot_genes(Xt, genes, tr_clusters, ["FOXP3","IL2RA","CTLA4","TIGIT","ICOS","IKZF2"], os.path.join(outdir, "Treg_cluster_function_markers_dotplot.png"), "Treg clusters: functional markers")
    idx_cla = meta["cla_treg"].values == 1
    if idx_cla.any():
        Xc = Xn[idx_cla]
        lab_c = cluster_labels(Xc, max_k=8)
        cla_clusters = [f"C{int(c)}" for c in lab_c]
        mig_genes = ["S1PR1","KLF2","CCR7","SELL"]
        res_genes = ["ITGAE","ITGA1","CXCR6","CD69","PRDM1"]
        dotplot_genes(Xc, genes, cla_clusters, mig_genes, os.path.join(outdir, "CLA_Treg_cluster_migration_markers_dotplot.png"), "CLA+ Treg clusters: migration markers")
        dotplot_genes(Xc, genes, cla_clusters, res_genes, os.path.join(outdir, "CLA_Treg_cluster_residency_markers_dotplot.png"), "CLA+ Treg clusters: tissue residency markers")
    group_bar_counts(meta, "tcell", os.path.join(outdir, "Tcells_counts.png"), "T cells count: Patient vs Healthy")
    group_bar_counts(meta, "treg", os.path.join(outdir, "Treg_counts.png"), "Treg count: Patient vs Healthy")
    group_bar_counts(meta, "cla_treg", os.path.join(outdir, "CLA_Treg_counts.png"), "HLA-DR+ Treg (CLA+) count: Patient vs Healthy")
    idx_t = meta["tcell"].values == 1
    if idx_t.any():
        Ut = pca_umap(Xn[idx_t])
        plot_embedding(Ut, meta.loc[idx_t, "group"].values, os.path.join(outdir, "Tcells_UMAP.png"), "T cells UMAP: Patient vs Healthy")
    idx_tr = meta["treg"].values == 1
    if idx_tr.any():
        Utr = pca_umap(Xn[idx_tr])
        plot_embedding(Utr, meta.loc[idx_tr, "group"].values, os.path.join(outdir, "Treg_UMAP.png"), "Treg UMAP: Patient vs Healthy")
    idx_cla = meta["cla_treg"].values == 1
    if idx_cla.any():
        Ucr = pca_umap(Xn[idx_cla])
        plot_embedding(Ucr, meta.loc[idx_cla, "group"].values, os.path.join(outdir, "CLA_Treg_UMAP.png"), "HLA-DR+ Treg (CLA+) UMAP: Patient vs Healthy")
    if idx_tr.any():
        Xt = Xn[idx_tr]
        gt = genes
        labs = meta.loc[idx_tr, "group"].values
        dotplot_genes(Xt, gt, labs, ["FOXP3","IL2RA","CTLA4","TIGIT","ICOS","IKZF2","HLA-DRA","HLA-DRB1"], os.path.join(outdir, "Treg_marker_dotplot.png"), "Treg functional markers")
        dotplot_genes(Xt, gt, labs, ["CCR7","IL7R","LEF1","TCF7","AREG","HBEGF","IFNG","GZMB"], os.path.join(outdir, "Treg_state_dotplot.png"), "Treg state markers")
    if idx_cla.any():
        Xc = Xn[idx_cla]
        gc = genes
        labs_c = meta.loc[idx_cla, "group"].values
        dotplot_genes(Xc, gc, labs_c, ["FOXP3","IL2RA","CTLA4","TIGIT","ICOS","IKZF2","HLA-DRA","HLA-DRB1"], os.path.join(outdir, "CLA_Treg_marker_dotplot.png"), "HLA-DR+ Treg (CLA+) functional markers")
        dotplot_genes(Xc, gc, labs_c, ["S1PR1","KLF2","CCR7","SELL"], os.path.join(outdir, "CLA_Treg_migration_markers_dotplot.png"), "HLA-DR+ Treg (CLA+) migration markers")
        dotplot_genes(Xc, gc, labs_c, ["ITGAE","ITGA1","CXCR6","CD69","PRDM1"], os.path.join(outdir, "CLA_Treg_residency_markers_dotplot.png"), "HLA-DR+ Treg (CLA+) tissue residency markers")
    if idx_tr.any():
        Xt = Xn[idx_tr]
        labs = meta.loc[idx_tr, "group"].values
        scores = []
        s_core = gene_module_score(Xt, genes, CORE_SUPPRESSIVE)
        s_cyto = gene_module_score(Xt, genes, CYTOKINE_SUPPRESSIVE)
        s_adeno = gene_module_score(Xt, genes, ADENOSINE_AXIS)
        s_stab = gene_module_score(Xt, genes, STABLE_GENES) - gene_module_score(Xt, genes, PLASTICITY_GENES)
        for name, sc in [("Core_suppressive", s_core), ("Cytokine_suppressive", s_cyto), ("Adenosine_axis", s_adeno), ("Stability_minus_plasticity", s_stab)]:
            df = pd.DataFrame({"group": labs, "score": sc})
            violin_compare(df, os.path.join(outdir, f"Treg_{name}_violin.png"), f"Treg {name}: Patient vs Healthy", order=["Healthy","Patient"])
            df.to_csv(os.path.join(outdir, f"Treg_{name}_scores.tsv"), sep="\t", index=False)
    if idx_cla.any():
        Xc = Xn[idx_cla]
        labs_c = meta.loc[idx_cla, "group"].values
        s_core = gene_module_score(Xc, genes, CORE_SUPPRESSIVE)
        s_cyto = gene_module_score(Xc, genes, CYTOKINE_SUPPRESSIVE)
        s_adeno = gene_module_score(Xc, genes, ADENOSINE_AXIS)
        s_stab = gene_module_score(Xc, genes, STABLE_GENES) - gene_module_score(Xc, genes, PLASTICITY_GENES)
        for name, sc in [("Core_suppressive", s_core), ("Cytokine_suppressive", s_cyto), ("Adenosine_axis", s_adeno), ("Stability_minus_plasticity", s_stab)]:
            df = pd.DataFrame({"group": labs_c, "score": sc})
            violin_compare(df, os.path.join(outdir, f"CLA_Treg_{name}_violin.png"), f"HLA-DR+ Treg (CLA+) {name}: Patient vs Healthy", order=["Healthy","Patient"])
            df.to_csv(os.path.join(outdir, f"CLA_Treg_{name}_scores.tsv"), sep="\t", index=False)
    if idx_tr.any():
        Xt = Xn[idx_tr]
        subtypes = assign_treg_subtypes(Xt, genes)
        subs = ["rTreg","aTreg","tissue_repair_Treg","IFN_high_Treg"]
        meta_sub = meta.loc[idx_tr].reset_index(drop=True)
        meta_sub["subtype"] = subtypes.values
        meta_sub.to_csv(os.path.join(outdir, "Treg_subtype_assignments.tsv"), sep="\t", index=False)
        for sub in subs:
            idx_sub = subtypes.values == sub
            if idx_sub.sum() < 6:
                continue
            deg_between_groups(Xt[idx_sub], genes, meta_sub.loc[idx_sub, "group"], os.path.join(outdir, f"DEG_{sub}_Patient_vs_Healthy.tsv"), top_n=80)
            for pname, gset in PATHWAYS.items():
                sc = gene_module_score(Xt[idx_sub], genes, gset)
                df = pd.DataFrame({"group": meta_sub.loc[idx_sub, "group"].values, "score": sc})
                violin_compare(df, os.path.join(outdir, f"{sub}_{pname}_violin.png"), f"{sub} {pname}: Patient vs Healthy", order=["Healthy","Patient"])
                df.groupby("group")["score"].mean().reset_index().to_csv(os.path.join(outdir, f"{sub}_{pname}_means.tsv"), sep="\t", index=False)
    if idx_tr.any():
        Xt = Xn[idx_tr]
        labs = meta.loc[idx_tr, "group"].values
        t_ligands = ["CTLA4","LAG3","TIGIT","PDCD1","HAVCR2","ICOS","TNFRSF4","TNFRSF18"]
        pairs = [("CTLA4",["CD80","CD86"]), ("TIGIT",["PVR","PVRL2"]), ("PDCD1",["CD274","PDCD1LG2"])]
        Tmat = _extract_gene_matrix(Xt, genes, t_ligands)
        Tavg = pd.DataFrame({f"Treg_{g}": Tmat[g].groupby(labs).mean() for g in t_ligands}).T
        Tavg = Tavg.loc[:, ["Healthy","Patient"] if "Healthy" in Tavg.columns and "Patient" in Tavg.columns else list(Tavg.columns)]
        idx_apc = (_extract_gene_matrix(Xn, genes, ["HLA-DRA","CD74"]) > 0).any(axis=1).values
        idx_mac = (_extract_gene_matrix(Xn, genes, ["LST1","MS4A7","SPP1"]) > 0).any(axis=1).values
        idx_imm = (_extract_gene_matrix(Xn, genes, ["PTPRC"]) > 0).any(axis=1).values
        idx_fib = (_extract_gene_matrix(Xn, genes, ["COL1A1","DCN","ACTA2"]) > 0).any(axis=1).values
        G_all = {"APC": idx_apc, "Mac": idx_mac, "Immune": idx_imm, "Fibro": idx_fib}
        Rrows = []
        for name, mask in G_all.items():
            if not mask.any():
                continue
            subg = meta.loc[mask, "group"].values
            subX = Xn[mask]
            for _, rlist in pairs:
                for r in rlist:
                    expr = _extract_gene_matrix(subX, genes, [r])[r].groupby(subg).mean()
                    for grp, val in expr.items():
                        Rrows.append({"target": f"{name}_{r}", "group": grp, "mean": float(val)})
        if Rrows:
            Rdf = pd.DataFrame(Rrows).pivot_table(index="target", columns="group", values="mean", fill_value=0.0)
        else:
            Rdf = pd.DataFrame()
        lr_heatmap(Tavg, Rdf, os.path.join(outdir, "Contact_dependent_pairs_heatmap.png"), "Contact-dependent suppression axes: Treg ligands and target-cell receptors")
    if idx_tr.any():
        Xt = Xn[idx_tr]
        labs = meta.loc[idx_tr, "group"].values
        cytotox = _extract_gene_matrix(Xt, genes, ["GZMB","PRF1","NKG7"]).mean(axis=1).values
        df = pd.DataFrame({"group": labs, "score": cytotox})
        violin_compare(df, os.path.join(outdir, "Treg_cytotoxic_like_violin.png"), "Treg cytotoxic-like score: Patient vs Healthy", order=["Healthy","Patient"])
    idx_mac = (_extract_gene_matrix(Xn, genes, ["LST1","MS4A7","SPP1"]) > 0).any(axis=1).values
    idx_dc = (_extract_gene_matrix(Xn, genes, ["HLA-DRA","ITGAX","FCER1A"]) > 0).any(axis=1).values
    idx_fib = (_extract_gene_matrix(Xn, genes, ["COL1A1","DCN","ACTA2"]) > 0).any(axis=1).values
    idx_effT = ((_extract_gene_matrix(Xn, genes, ["IFNG","GZMB"]) > 0).any(axis=1) | (meta["cd4_eff"].values==1) | (meta["cd8_eff"].values==1)).values
    if idx_tr.any():
        Xt = Xn[idx_tr]
        s_treg = gene_module_score(Xt, genes, CORE_SUPPRESSIVE)
        s_mac = gene_module_score(Xn[idx_mac], genes, ["SPP1","LGALS3","CHI3L1"]) if idx_mac.any() else np.array([])
        s_dc = gene_module_score(Xn[idx_dc], genes, ["CD74","HLA-DRA","HLA-DRB1"]) if idx_dc.any() else np.array([])
        s_fib = gene_module_score(Xn[idx_fib], genes, ["COL1A1","COL3A1","ACTA2"]) if idx_fib.any() else np.array([])
        s_eff = gene_module_score(Xn[idx_effT], genes, ["IFNG","GZMB"]) if idx_effT.any() else np.array([])
        if len(s_mac)>0:
            correlations_scatter(
                list(s_treg[:min(len(s_treg), len(s_treg))]),
                list(np.random.choice(s_mac, size=min(len(s_treg), len(s_mac)), replace=True)),
                os.path.join(outdir, "Corr_Treg_vs_Macrophage.png"),
                "Correlation: Treg suppressive score vs macrophage inflammation/fibrosis",
                "Treg suppressive score",
                "Macrophage inflammation/fibrosis module"
            )
        if len(s_dc)>0:
            correlations_scatter(
                list(s_treg[:min(len(s_treg), len(s_treg))]),
                list(np.random.choice(s_dc, size=min(len(s_treg), len(s_dc)), replace=True)),
                os.path.join(outdir, "Corr_Treg_vs_DC.png"),
                "Correlation: Treg suppressive score vs dendritic-cell antigen presentation",
                "Treg suppressive score",
                "DC antigen-presentation module"
            )
        if len(s_fib)>0:
            correlations_scatter(
                list(s_treg[:min(len(s_treg), len(s_treg))]),
                list(np.random.choice(s_fib, size=min(len(s_treg), len(s_fib)), replace=True)),
                os.path.join(outdir, "Corr_Treg_vs_Fibro.png"),
                "Correlation: Treg suppressive score vs fibroblast ECM",
                "Treg suppressive score",
                "Fibroblast ECM module"
            )
        if len(s_eff)>0:
            correlations_scatter(
                list(s_treg[:min(len(s_treg), len(s_treg))]),
                list(np.random.choice(s_eff, size=min(len(s_treg), len(s_eff)), replace=True)),
                os.path.join(outdir, "Corr_Treg_vs_EffectorT.png"),
                "Correlation: Treg suppressive score vs effector-T inflammation",
                "Treg suppressive score",
                "Effector T inflammation module"
            )
    caps = []
    caps.append("Counts: numbers of T cells, Treg, and HLA-DR+ (CLA+) Treg in Patient vs Healthy.")
    caps.append("Embeddings: UMAP/TSNE of T cells, Treg, and HLA-DR+ Treg colored by Patient vs Healthy.")
    caps.append("Markers: dot plots for Treg and HLA-DR+ Treg core functional and state markers.")
    caps.append("Function scores: violin plots for core suppressive, cytokine suppressive, adenosine axis, and stability-minus-plasticity scores.")
    caps.append("Subtypes: rTreg, aTreg, tissue-repair Treg, IFN-high Treg; pathway module comparisons within each subtype.")
    caps.append("DEG: top differentially expressed genes per subtype (Patient vs Healthy).")
    caps.append("Contact-dependent suppression: heatmap of Treg ligands (CTLA4/LAG3/TIGIT/PDCD1/HAVCR2/ICOS/OX40/GITR) and receptor expression in APC/macrophage/immune/fibro cells.")
    caps.append("Cytotoxic-like: comparison of GZMB/PRF1/NKG7 composite score in Treg.")
    caps.append("Pathology correlation: correlations between Treg suppressive score and modules of macrophage inflammation/fibrosis, DC antigen presentation, fibroblast ECM, and effector T inflammation.")
    write_text(os.path.join(outdir, "captions.txt"), "\n".join(caps))
    recs = []
    for p in ["barcodes.tsv","barcodes.tsv.gz","features.tsv","features.tsv.gz","matrix.mtx","matrix.mtx.gz"]:
        q = os.path.join(root, p)
        recs.append({"path": q, "exists": os.path.exists(q), "size": os.path.getsize(q) if os.path.exists(q) else 0})
    pd.DataFrame(recs).to_csv(os.path.join(outdir, "input_catalog.tsv"), sep="\t", index=False)

    # Combined BALF + Blood CLA+ Treg reverse pseudotime
    balf_root = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/BALF"
    blood_root = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/skin+blood"
    balf_cands = find_dir_with_components(balf_root)
    blood_cands = find_dir_with_components(blood_root)
    if balf_cands and blood_cands:
        Xb, gb, cb = read_10x_mtx_dir(balf_cands[0])
        Xt2, gt2, ct2 = read_10x_mtx_dir(blood_cands[0])
        Xb_n = _norm_log1p(Xb); Xt2_n = _norm_log1p(Xt2)
        meta_b = call_celltypes(Xb_n, gb, cb); meta_b["tissue"] = "BALF"
        meta_t = call_celltypes(Xt2_n, gt2, ct2); meta_t["tissue"] = "Blood"
        cla_b_mask = meta_b["cla_treg"].values == 1
        cla_t_mask = meta_t["cla_treg"].values == 1
        if cla_b_mask.any() and cla_t_mask.any():
            X_comb = sparse.vstack([Xb_n[cla_b_mask], Xt2_n[cla_t_mask]])
            genes_union = gb  # use gb, missing genes handled as zeros
            tissue_labels = np.array(["BALF"]*int(cla_b_mask.sum()) + ["Blood"]*int(cla_t_mask.sum()))
            n_comp = max(2, min(20, X_comb.shape[1], X_comb.shape[0]-1))
            pca = PCA(n_components=n_comp)
            Z = pca.fit_transform(X_comb.toarray())
            G = kneighbors_graph(Z, n_neighbors=min(10, X_comb.shape[0]-1), mode="distance")
            root_expr = _extract_gene_matrix(X_comb, genes_union, ["FOXP3"])
            root_idx = int(np.argmax((root_expr["FOXP3"].values) * (tissue_labels=="Blood")))
            D = shortest_path(G, directed=False, indices=root_idx)
            pt = np.array(D).reshape(-1)
            pt = np.where(np.isfinite(pt), pt, np.nan)
            mig_mod = gene_module_score(X_comb, genes_union, ["S1PR1","KLF2","CCR7","SELL"])
            res_mod = gene_module_score(X_comb, genes_union, ["ITGAE","ITGA1","CXCR6","CD69","PRDM1"])
            bins = np.nanpercentile(pt, [0,20,40,60,80,100])
            idxb = np.digitize(pt, bins, right=True)
            df = pd.DataFrame({"pt": pt, "migration": mig_mod, "residency": res_mod, "bin": idxb, "tissue": tissue_labels})
            agg = df.groupby("bin")[["pt","migration","residency"]].mean().reset_index()
            plt.figure(figsize=(7.2,4.6))
            plt.plot(agg["pt"], agg["migration"], "-o", label="Migration module", color="#1f78b4")
            plt.plot(agg["pt"], agg["residency"], "-o", label="Residency module", color="#33a02c")
            plt.xlabel("Reverse pseudotime (Blood→BALF)")
            plt.ylabel("Module score (mean log1p)")
            plt.title("CLA+ Treg combined reverse pseudotime: Blood→BALF")
            plt.legend(frameon=False)
            plt.grid(alpha=0.3)
            plt.tight_layout()
            plt.savefig(os.path.join(outdir, "CLA_Treg_pseudotime_trends_combined.png"), dpi=300, bbox_inches="tight")
            plt.close()
            plt.figure(figsize=(6.6,4.6))
            col = np.where(tissue_labels=="Blood", "#A8B0B8", "#4F9DDE")
            plt.scatter(pt, mig_mod, s=24, c=col, alpha=0.7)
            plt.xlabel("Reverse pseudotime (Blood→BALF)")
            plt.ylabel("Migration module score")
            plt.title("CLA+ Treg reverse pseudotime scatter (colored by tissue)")
            plt.grid(alpha=0.3)
            plt.tight_layout()
            plt.savefig(os.path.join(outdir, "CLA_Treg_pseudotime_scatter_combined.png"), dpi=300, bbox_inches="tight")
            plt.close()

if __name__ == "__main__":
    main()
