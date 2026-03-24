import os
import gzip
import io
import json
import math
import itertools
from typing import Dict, List, Tuple, Optional
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.ticker as mticker
from matplotlib.patches import Circle

def _open(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def _read_tsv_guess(path, header=None):
    if path.endswith(".gz"):
        return pd.read_csv(path, sep="\t", header=header, compression="gzip")
    return pd.read_csv(path, sep="\t", header=header)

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

def ensure_dir(p):
    os.makedirs(p, exist_ok=True)

def ascii_write(path, text):
    with open(path, "w", encoding="ascii", errors="ignore") as f:
        f.write(text)

def find_dir_with_components(root):
    cands = []
    for r, _, files in os.walk(root):
        if any(x in files for x in ["matrix.mtx", "matrix.mtx.gz"]) and any(x in files for x in ["features.tsv", "features.tsv.gz"]) and any(x in files for x in ["barcodes.tsv", "barcodes.tsv.gz"]):
            cands.append(r)
    cands.sort()
    return cands

def _norm_log1p(X):
    s = np.asarray(X.sum(axis=1)).reshape(-1)
    s[s == 0] = 1.0
    inv = 1e4 / s
    Y = sparse.diags(inv) @ X
    Y.data = np.log1p(Y.data)
    return Y

def _get_gene_idx(genes: List[str], name: str) -> Optional[int]:
    name_upper = name.upper()
    idx_map = {g.upper(): i for i, g in enumerate(genes)}
    return idx_map.get(name_upper, None)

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

def _clean_barcode(s):
    if isinstance(s, str):
        return s.strip()
    return str(s)

def _barcode_prefix(b: str) -> str:
    b = _clean_barcode(b)
    return b.split("-")[0] if "-" in b else b

def _norm_cdr3s_aa(s: str) -> str:
    # Normalize 'TRB:...;TRA:...' or similar into a canonical uppercase key
    if not isinstance(s, str) or s.strip() == "":
        return ""
    parts = []
    for token in s.replace("|", ";").split(";"):
        token = token.strip()
        if not token:
            continue
        parts.append(token.upper())
    # sort so TRA/TRB order doesn't matter
    parts.sort()
    return "|".join(parts)

def load_tcr_mapping(xlsx_path, sample_filter: Optional[str] = None):
    if not os.path.exists(xlsx_path):
        return pd.DataFrame(columns=["barcode", "clonotype", "barcode_prefix"])
    try:
        df = pd.read_excel(xlsx_path)
    except Exception:
        df = pd.read_excel(xlsx_path, engine="openpyxl")
    cols = {str(c).lower(): c for c in df.columns}
    if sample_filter is not None and "orig.ident" in df.columns:
        df = df[df["orig.ident"].astype(str) == sample_filter]
    bcol = None
    for k in cols:
        if "barcode" in k:
            bcol = cols[k]
            break
    ccol = None
    for k in cols:
        if "clonotype" in k or k.endswith("_id") or "clone" in k:
            ccol = cols[k]
            break
    if bcol is None:
        bcol = df.columns[0]
    if ccol is None:
        if any("cdr3" in k for k in cols.keys()):
            kbest = [cols[k] for k in cols if "cdr3" in k]
            ccol = kbest[0]
        else:
            ccol = df.columns[-1]
    # detect cdr3s_aa column for cross-sample clonotype equivalence
    cdr3_col = None
    for k in cols:
        if "cdr3s_aa" in k:
            cdr3_col = cols[k]
            break
    out = pd.DataFrame(
        {
            "barcode": df[bcol].astype(str).map(_clean_barcode),
            "clonotype_raw": df[ccol].astype(str),
            "cdr3s_aa": df[cdr3_col].astype(str) if cdr3_col else "",
        }
    )
    # choose clonotype key
    if cdr3_col:
        out["clonotype"] = out["cdr3s_aa"].apply(_norm_cdr3s_aa)
        # fallback to id if cdr3 missing
        mask_empty = out["clonotype"] == ""
        out.loc[mask_empty, "clonotype"] = out.loc[mask_empty, "clonotype_raw"].astype(str)
    else:
        out["clonotype"] = out["clonotype_raw"].astype(str)
    out["barcode_prefix"] = out["barcode"].map(_barcode_prefix)
    out = out.dropna(subset=["barcode"])
    out["clonotype"] = out["clonotype"].astype(str).str.strip()
    bad = out["clonotype"].str.lower().isin({"", "na", "nan", "none", "null"})
    out = out[~bad]
    return out

def load_tcr_mappings_union(paths: List[str], sample_filter: Optional[str] = None) -> pd.DataFrame:
    frames = []
    for p in paths:
        if os.path.exists(p):
            frames.append(load_tcr_mapping(p, sample_filter=sample_filter))
    if not frames:
        return pd.DataFrame(columns=["barcode", "clonotype", "barcode_prefix"])
    df = pd.concat(frames, ignore_index=True)
    df["is_cdr3"] = df["clonotype"].astype(str).str.contains("TR", na=False)
    df = df.sort_values(["barcode_prefix", "is_cdr3"], ascending=[True, False])
    df = df.drop_duplicates(subset=["barcode_prefix"], keep="first")
    return df[["barcode", "clonotype", "barcode_prefix"]]

def call_tregs(X_norm, genes, barcodes):
    g = ["CD3D", "TRAC", "CD4", "CD8A", "CD8B", "FOXP3", "IL2RA", "CTLA4", "IKZF2", "HLA-DRA", "HLA-DRB1",
         "IFNG","GZMB","TBX21","RORC","CCR7","IL7R","LEF1","TCF7"]
    df = _extract_gene_matrix(X_norm, genes, g)
    tcell = (df["CD3D"] > 0) | (df["TRAC"] > 0)
    cd4p = df["CD4"] > 0
    cd8p = (df["CD8A"] > 0) | (df["CD8B"] > 0)
    foxp3p = df["FOXP3"] > 0
    treg = tcell & cd4p & foxp3p
    clatreg = treg & ((df["HLA-DRA"] > 0) | (df["HLA-DRB1"] > 0))
    cd4_eff = (tcell & cd4p & (~foxp3p))
    cd8_eff = (tcell & cd8p & (~foxp3p))
    meta = pd.DataFrame({
        "barcode": barcodes,
        "tcell": tcell.values.astype(int),
        "treg": treg.values.astype(int),
        "cla_treg": clatreg.values.astype(int),
        "cd4_eff": cd4_eff.values.astype(int),
        "cd8_eff": cd8_eff.values.astype(int),
    })
    return meta

def build_anndata_like(X, genes, barcodes, tcr_map=None, tissue=None, sample=None):
    Xn = _norm_log1p(X)
    meta = call_tregs(Xn, genes, barcodes)
    if tcr_map is not None and not tcr_map.empty:
        m = tcr_map.copy()
        m["barcode"] = m["barcode"].map(_clean_barcode)
        meta["barcode"] = meta["barcode"].map(_clean_barcode)
        # exact join
        meta = meta.merge(m[["barcode", "clonotype", "barcode_prefix"]], on="barcode", how="left")
        # fallback join by prefix if too sparse
        if meta["clonotype"].isna().mean() > 0.5:
            meta["barcode_prefix"] = meta["barcode"].map(_barcode_prefix)
            meta = meta.drop(columns=["clonotype"])
            meta = meta.merge(m[["barcode_prefix", "clonotype"]].drop_duplicates(), on="barcode_prefix", how="left")
    else:
        meta["clonotype"] = np.nan
    meta["tissue"] = tissue if tissue else ""
    meta["sample"] = sample if sample else ""
    return Xn, meta, genes

def select_cells(X, meta, key, val=1):
    idx = meta[key].values == val
    return X[idx], meta.loc[idx].reset_index(drop=True)

def pca_umap(X, n_comps=30, n_neighbors=15, min_dist=0.3, random_state=0):
    pca = PCA(n_components=min(n_comps, X.shape[1]))
    Y = pca.fit_transform(X.toarray())
    try:
        import umap
        u = umap.UMAP(n_neighbors=n_neighbors, min_dist=min_dist, random_state=random_state)
        U = u.fit_transform(Y)
        return U, Y
    except Exception:
        from sklearn.manifold import TSNE
        ts = TSNE(n_components=2, random_state=0, init="pca")
        U = ts.fit_transform(Y)
        return U, Y

def auto_kmeans(X, kmin=2, kmax=8, random_state=0):
    best_k = kmin
    best_s = -1
    best_labels = None
    Z = X
    # ensure k does not exceed number of samples
    kmax = min(kmax, Z.shape[0] - 1) if Z.shape[0] > 1 else 1
    if kmax < kmin:
        return np.zeros(Z.shape[0], dtype=int)
    for k in range(kmin, kmax + 1):
        km = KMeans(n_clusters=k, random_state=random_state, n_init=10)
        lab = km.fit_predict(Z)
        if len(set(lab)) < 2:
            continue
        try:
            sc = silhouette_score(Z, lab)
        except Exception:
            sc = -1
        if sc > best_s:
            best_s = sc
            best_k = k
            best_labels = lab
    if best_labels is None:
        km = KMeans(n_clusters=best_k, random_state=random_state, n_init=10)
        best_labels = km.fit_predict(Z)
    return best_labels

def clonotype_counts(meta):
    s = meta.dropna(subset=["clonotype"])
    if s.empty:
        return pd.Series(dtype=int)
    c = s["clonotype"].astype(str).value_counts()
    return c

def jaccard(a: set, b: set):
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)

def morisita_horn(counts_a: Dict[str, int], counts_b: Dict[str, int]):
    if not counts_a and not counts_b:
        return 0.0
    keys = set(counts_a) | set(counts_b)
    a = np.array([counts_a.get(k, 0) for k in keys], dtype=float)
    b = np.array([counts_b.get(k, 0) for k in keys], dtype=float)
    N1 = a.sum()
    N2 = b.sum()
    if N1 <= 1 or N2 <= 1:
        return 0.0
    l1 = (np.sum(a * (a - 1))) / (N1 * (N1 - 1))
    l2 = (np.sum(b * (b - 1))) / (N2 * (N2 - 1))
    num = 2 * np.sum(a * b)
    den = (l1 + l2) * N1 * N2
    if den == 0:
        return 0.0
    return num / den

def clone_size_distribution(counts: pd.Series):
    if counts.empty:
        return pd.DataFrame(columns=["size", "n_clonotypes"])
    vc = counts.value_counts().sort_index()
    df = pd.DataFrame({"size": vc.index.astype(int), "n_clonotypes": vc.values.astype(int)})
    return df

def shared_clone_table(counts_a: pd.Series, counts_b: pd.Series):
    a = counts_a.to_dict()
    b = counts_b.to_dict()
    keys = set(a) & set(b)
    rows = []
    for k in keys:
        rows.append({"clonotype": k, "size_a": int(a[k]), "size_b": int(b[k]), "expanded_a": int(a[k] > 1), "expanded_b": int(b[k] > 1)})
    return pd.DataFrame(rows)

def venn_overlap_plot(counts_a: pd.Series, counts_b: pd.Series, labels, title, out_png):
    A = set(counts_a.index.tolist())
    B = set(counts_b.index.tolist())
    only_a = len(A - B)
    only_b = len(B - A)
    inter = len(A & B)
    total = only_a + only_b + inter if (only_a + only_b + inter) > 0 else 1
    jacc = inter / len(A | B) if (A or B) else 0.0
    fig, ax = plt.subplots(figsize=(6.5,5.2))
    ax.set_aspect('equal')
    c1 = Circle((0.0, 0.0), 1.0, color="#F28E8E", alpha=0.6, ec="black", lw=2)
    c2 = Circle((1.0, 0.0), 1.0, color="#8EC1F2", alpha=0.6, ec="black", lw=2)
    ax.add_patch(c1)
    ax.add_patch(c2)
    ax.set_xlim(-1.6, 2.6)
    ax.set_ylim(-1.4, 1.6)
    ax.axis('off')
    ax.text(-0.8, 0.95, labels[0], ha="center", va="center", fontsize=14)
    ax.text(1.8, 0.95, labels[1], ha="center", va="center", fontsize=14)
    ax.set_title(title, fontsize=16, pad=16)
    ax.text(0.5, 1.25, f"Shared clones = {inter} | Jaccard = {jacc:.3f}", ha="center", va="center", fontsize=12, color="gray")
    ax.text(-0.5, 0.0, f"{only_a}\n({only_a/total*100:.1f}%)", ha="center", va="center", fontsize=13)
    ax.text(0.5, 0.0, f"{inter}\n({inter/total*100:.1f}%)", ha="center", va="center", fontsize=13)
    ax.text(1.5, 0.0, f"{only_b}\n({only_b/total*100:.1f}%)", ha="center", va="center", fontsize=13)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def _cdr3_label_from_combo(clonotype: str) -> str:
    if not isinstance(clonotype, str):
        return ""
    # try to show TRB CDR3 if present, else the full key truncated
    up = clonotype.upper()
    if "TRB:" in up:
        s = up.split("TRB:")[1]
        for sep in ["|", ";"]:
            if sep in s:
                s = s.split(sep)[0]
        return s[:18]
    return up[:18]

def infiltration_scatter(counts_a: pd.Series, counts_b: pd.Series, labels, title, out_png, top_n_labels=10, out_summary_tsv=None, seed=0):
    # a: blood, b: BALF (match example axes)
    dict_a = counts_a.to_dict()
    dict_b = counts_b.to_dict()
    keys = set(dict_a) | set(dict_b)
    xs, ys, cs, ks = [], [], [], []
    shared_sizes = []
    for k in keys:
        xa = dict_a.get(k, 0)
        yb = dict_b.get(k, 0)
        xs.append(np.log10(max(xa, 1)))
        ys.append(np.log10(max(yb, 1)))
        if xa > 0 and yb > 0:
            cs.append("shared")
            shared_sizes.append((k, xa + yb))
        elif xa > 0:
            cs.append("blood_only")
        else:
            cs.append("balf_only")
        ks.append(k)
    # optional summary tsv
    if out_summary_tsv:
        cat_counts = pd.Series(cs).value_counts().to_frame("n").reset_index().rename(columns={"index":"category"})
        cat_counts.to_csv(out_summary_tsv, sep="\t", index=False)
    # jitter to reveal heavy overlap at (0,0) and along axes
    rng = np.random.RandomState(seed)
    jx = rng.normal(loc=0.0, scale=0.06, size=len(xs))
    jy = rng.normal(loc=0.0, scale=0.06, size=len(ys))
    fig, ax = plt.subplots(figsize=(9.2,6.2))
    for cat, color in [("balf_only", "#4F9DDE"), ("blood_only", "#A8B0B8"), ("shared", "#D95F5F")]:
        idx = [i for i,c in enumerate(cs) if c == cat]
        if idx:
            ax.scatter(np.array(xs)[idx]+jx[idx], np.array(ys)[idx]+jy[idx], s=60 if cat=="shared" else 36, color=color, alpha=0.85, edgecolors="white", linewidths=0.5, label={"balf_only":f"{labels[1]} Only","blood_only":f"{labels[0]} Only","shared":"Shared"}[cat])
    # label top N shared by total size
    shared_sizes.sort(key=lambda t: t[1], reverse=True)
    for k,_ in shared_sizes[:top_n_labels]:
        xa = np.log10(max(dict_a.get(k, 0), 1)) + rng.normal(0,0.02)
        yb = np.log10(max(dict_b.get(k, 0), 1)) + rng.normal(0,0.02)
        lab = _cdr3_label_from_combo(k)
        ax.annotate(lab, (xa, yb), textcoords="offset points", xytext=(6,6), fontsize=9, color="#7A2C2C")
    ax.set_xlabel(f"Clone frequency in {labels[0]} (log10)")
    ax.set_ylabel(f"Clone frequency in {labels[1]} (log10)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, loc="lower right")
    ax.margins(x=0.05, y=0.1)
    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def gene_module_score(X, genes, gene_list: List[str]):
    if not gene_list:
        return np.zeros(X.shape[0])
    gm = _extract_gene_matrix(X, genes, gene_list)
    return gm.mean(axis=1).values

STAB_GENES = ["FOXP3","IL2RA","CTLA4","IKZF2"]
EFFECTOR_GENES = ["IFNG","GZMB","TBX21","RORC"]
NAIVE_GENES = ["CCR7","IL7R","LEF1","TCF7"]
EFFECTOR2_GENES = ["GZMB","IFNG"]
IFN_HIGH_GENES = ["ISG15","MX1","IFIT1","IFIT2","IFIT3","OAS1","OAS2","STAT1","IRF7"]
TISSUE_REPAIR_TREG = ["AREG","HBEGF","PDGFA","EGFR"]
TH1_LIKE_TREG = ["TBX21","IFNG","CXCR3","STAT1","IL1RL1"]
METAB_SUPPRESSIVE = ["ENTPD1","NT5E","ADORA2A","HIF1A","CPT1A"]
MACRO_FIBROSIS = ["SPP1","LGALS3","CHI3L1"]
FIBRO_ECM = ["COL1A1","COL3A1","ACTA2"]
EFFECTOR_T = ["IFNG","GZMB"]

def ex_treg_arrow_plot(X, genes, meta, group1_mask, group2_mask, shared_cts, out_png, title):
    df = pd.DataFrame({"clonotype": meta["clonotype"].astype(str)})
    df["stab"] = gene_module_score(X, genes, STAB_GENES)
    df["eff"] = gene_module_score(X, genes, EFFECTOR_GENES)
    df["g1"] = group1_mask.values
    df["g2"] = group2_mask.values
    rows = []
    for ct in list(shared_cts)[:50]:
        sub1 = df[(df["g1"]) & (df["clonotype"]==ct)]
        sub2 = df[(df["g2"]) & (df["clonotype"]==ct)]
        if len(sub1)==0 or len(sub2)==0:
            continue
        rows.append({"ct": ct, "stab1": float(sub1["stab"].mean()), "eff1": float(sub1["eff"].mean()),
                     "stab2": float(sub2["stab"].mean()), "eff2": float(sub2["eff"].mean())})
    if not rows:
        plt.figure(figsize=(5,3))
        plt.text(0.5,0.5,"No shared clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight"); plt.close(); return
    dd = pd.DataFrame(rows)
    plt.figure(figsize=(6.6,5.2))
    for _, r in dd.iterrows():
        plt.arrow(r["eff1"], r["stab1"], r["eff2"]-r["eff1"], r["stab2"]-r["stab1"],
                  length_includes_head=True, head_width=0.03, head_length=0.05, fc="#D95F5F", ec="#D95F5F", alpha=0.7)
        plt.scatter([r["eff1"], r["eff2"]], [r["stab1"], r["stab2"]], c=["#1f78b4","#D95F5F"], s=[40,60], alpha=0.9, edgecolors="white", linewidths=0.5)
    plt.xlabel("Effectorization score (IFNG/GZMB/TBX21/RORC)")
    plt.ylabel("Treg stability score (FOXP3/IL2RA/CTLA4/IKZF2)")
    plt.title(title)
    plt.grid(alpha=0.3)
    plt.tight_layout(); plt.savefig(out_png, dpi=300, bbox_inches="tight"); plt.close()

from sklearn.neighbors import kneighbors_graph
from scipy.sparse.csgraph import shortest_path

def pseudo_trend_plot(X, genes, meta_sub, out_png, title, root_by="FOXP3"):
    if X.shape[0] < 5:
        plt.figure(figsize=(5,3)); plt.text(0.5,0.5,"Too few cells", ha="center", va="center"); plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight"); plt.close(); return
    n_comp = max(2, min(20, X.shape[1], X.shape[0]-1))
    pca = PCA(n_components=n_comp); Z = pca.fit_transform(X.toarray())
    G = kneighbors_graph(Z, n_neighbors=min(10, X.shape[0]-1), mode="distance")
    expr = _extract_gene_matrix(X, genes, [root_by]); root_idx = int(np.argmax(expr[root_by].values))
    D = shortest_path(G, directed=False, indices=root_idx)
    pt = np.array(D).reshape(-1); pt = np.where(np.isfinite(pt), pt, np.nan)
    stab = gene_module_score(X, genes, STAB_GENES)
    eff = gene_module_score(X, genes, EFFECTOR_GENES)
    ifn = gene_module_score(X, genes, IFN_HIGH_GENES)
    bins = np.nanpercentile(pt, [0,20,40,60,80,100]); idx = np.digitize(pt, bins, right=True)
    df = pd.DataFrame({"pt": pt, "stab": stab, "eff": eff, "ifn": ifn, "bin": idx})
    agg = df.groupby("bin").mean().reset_index()
    plt.figure(figsize=(7.2,4.6))
    plt.plot(agg["pt"], agg["stab"], "-o", label="Stability", color="#1f78b4")
    plt.plot(agg["pt"], agg["eff"], "-o", label="Effectorization", color="#e31a1c")
    plt.plot(agg["pt"], agg["ifn"], "-o", label="IFN-high", color="#33a02c")
    plt.xlabel("Pseudo-time (graph distance)")
    plt.ylabel("Module score (mean log1p)")
    plt.title(title)
    plt.legend(frameon=False)
    plt.grid(alpha=0.3); plt.tight_layout(); plt.savefig(out_png, dpi=300, bbox_inches="tight"); plt.close()

def _extract_trb(ccombo: str) -> str:
    if not isinstance(ccombo, str): return ""
    up = ccombo.upper()
    if "TRB:" in up:
        s = up.split("TRB:")[1]
        for sep in ["|",";"]:
            if sep in s: s = s.split(sep)[0]
        return s
    return ""

def _levenshtein(a: str, b: str) -> int:
    if a==b: return 0
    if len(a)==0: return len(b)
    if len(b)==0: return len(a)
    dp = list(range(len(b)+1))
    for i,ca in enumerate(a,1):
        prev = dp[0]; dp[0] = i
        for j,cb in enumerate(b,1):
            temp = dp[j]
            if ca==cb:
                dp[j] = prev
            else:
                dp[j] = 1 + min(prev, dp[j], dp[j-1])
            prev = temp
    return dp[-1]

def trb_similarity_clusters(trb_list: List[str], max_dist=2):
    n = len(trb_list)
    parent = list(range(n))
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    def union(a,b):
        ra, rb = find(a), find(b)
        if ra!=rb: parent[rb]=ra
    for i in range(n):
        for j in range(i+1,n):
            if _levenshtein(trb_list[i], trb_list[j]) <= max_dist:
                union(i,j)
    clusters = {}
    for i in range(n):
        r = find(i)
        clusters.setdefault(r, []).append(i)
    labels = np.zeros(n, dtype=int)
    for ci,(root, idxs) in enumerate(clusters.items()):
        for ix in idxs: labels[ix]=ci
    return labels, clusters

def tcr_cluster_analysis(meta_sub, out_prefix, X, genes):
    cts = meta_sub.dropna(subset=["clonotype"])["clonotype"].astype(str).unique()
    trbs = [_extract_trb(c) for c in cts]
    trbs_f = [t for t in trbs if t!=""]
    if len(trbs_f) < 3:
        with open(out_prefix+"_note.txt","w") as f: f.write("Too few TRB sequences for clustering")
        return
    labels, clusters = trb_similarity_clusters(trbs_f, max_dist=2)
    sizes = pd.Series(labels).value_counts().sort_values(ascending=False)
    sizes.to_csv(out_prefix+"_cluster_sizes.tsv", sep="\t", header=["n"])
    plt.figure(figsize=(6,4))
    sizes.head(20).plot(kind="bar", color="#6a3d9a")
    plt.ylabel("TRB count in cluster"); plt.xlabel("Cluster id"); plt.title("Top TRB similarity clusters")
    plt.tight_layout(); plt.savefig(out_prefix+"_cluster_sizes.png", dpi=300); plt.close()
    ct_to_trb = {c:t for c,t in zip(cts, trbs) if t!=""}
    cell = meta_sub.dropna(subset=["clonotype"]).copy()
    cell["trb"] = cell["clonotype"].map(ct_to_trb)
    cell = cell[cell["trb"].notna()]
    if cell.empty: return
    stab = gene_module_score(X, genes, STAB_GENES)
    ifn = gene_module_score(X, genes, IFN_HIGH_GENES)
    cell = cell.reset_index(drop=True)
    cell["stab"] = stab[:len(cell)]
    cell["ifn"] = ifn[:len(cell)]
    trb_to_cluster = {t:l for t,l in zip(trbs_f, labels)}
    cell["cluster"] = cell["trb"].map(trb_to_cluster)
    agg = cell.groupby("cluster")[["stab","ifn"]].mean().reset_index()
    agg.to_csv(out_prefix+"_cluster_module_means.tsv", sep="\t", index=False)
    plt.figure(figsize=(6,4))
    plt.scatter(agg["stab"], agg["ifn"], c="#fb9a99", s=60, edgecolors="white")
    for _,r in agg.iterrows(): plt.text(r["stab"]+0.01, r["ifn"]+0.01, str(int(r["cluster"])))
    plt.xlabel("Stability module mean"); plt.ylabel("IFN-high module mean"); plt.title("TCR-similarity clusters: module state")
    plt.grid(alpha=0.3); plt.tight_layout(); plt.savefig(out_prefix+"_cluster_module_scatter.png", dpi=300); plt.close()
def plot_clone_size_distribution(df, title, out_png):
    if df.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    x = df["size"].astype(float).values
    y = df["n_clonotypes"].astype(float).values
    plt.figure(figsize=(4.8,4.2))
    # jitter to avoid overlapping lonely points and use log scales directly
    jitter = (np.random.rand(len(x)) - 0.5) * 0.05
    plt.scatter(np.log10(x+1e-6) + jitter, np.log10(y+1e-6) + jitter, s=20, alpha=0.8)
    # connect as a line to show trend
    order = np.argsort(x)
    plt.plot(np.log10(x[order]+1e-6), np.log10(y[order]+1e-6), color="gray", alpha=0.6)
    plt.xlabel("log10(cells per clonotype)")
    plt.ylabel("log10(number of clonotypes)")
    plt.title(title)
    plt.grid(True, alpha=0.3)
    ax = plt.gca()
    ax.xaxis.set_major_locator(mticker.MaxNLocator(5))
    ax.yaxis.set_major_locator(mticker.MaxNLocator(5))
    plt.margins(x=0.05, y=0.1)
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def plot_rank_abundance(counts: pd.Series, title, out_png):
    if counts.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    vals = np.sort(counts.values.astype(float))[::-1]
    ranks = np.arange(1, len(vals)+1)
    plt.figure(figsize=(4,4))
    plt.plot(np.log10(ranks), np.log10(vals), marker="o", linewidth=1, markersize=3)
    plt.xlabel("log10(clonotype rank)")
    plt.ylabel("log10(cells per clonotype)")
    plt.title(title)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def plot_shared_clone_expansion(df, labels, out_png):
    if df.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No shared clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    n = len(df)
    exp_a = int((df["size_a"] > 1).sum())
    exp_b = int((df["size_b"] > 1).sum())
    vals = [(exp_a / n) * 100.0, (exp_b / n) * 100.0]
    plt.figure(figsize=(5.6,4.2))
    ax = sns.barplot(x=labels, y=vals, palette="Set2")
    plt.ylabel("Expanded shared clones (%)")
    plt.title("Expansion among shared clonotypes")
    ymax = float(max(vals) if vals else 0.0)
    headroom = max(1.0, ymax * 0.25)
    plt.ylim(0, max(100, ymax + headroom))
    for i, v in enumerate(vals):
        ax.text(i, v + max(headroom*0.15, 0.5), f"{v:.1f}% (n={exp_a if i==0 else exp_b}/{n})", ha="center", va="bottom")
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def plot_umap_clusters(U, labels, out_png, title):
    plt.figure(figsize=(5,5))
    labels = np.array([f"C{int(l)}" if isinstance(l, (int, np.integer)) or (isinstance(l, float) and l.is_integer()) else str(l) for l in labels])
    n = len(np.unique(labels))
    palette = sns.color_palette("tab20", n)
    for i, lab in enumerate(sorted(np.unique(labels))):
        idx = labels == lab
        plt.scatter(U[idx,0], U[idx,1], s=5, color=palette[i%len(palette)], label=str(lab), alpha=0.8)
    plt.legend(markerscale=4, fontsize=8, frameon=False, bbox_to_anchor=(1.02,1), loc="upper left")
    plt.title(title)
    plt.xlabel("UMAP1")
    plt.ylabel("UMAP2")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def cluster_tregs(X_treg, out_png, title):
    if X_treg.shape[0] < 5:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"Too few cells; clustering skipped", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return np.zeros(X_treg.shape[0])
    n_comp = max(2, min(30, X_treg.shape[1], X_treg.shape[0]-1))
    pca = PCA(n_components=n_comp)
    Z = pca.fit_transform(X_treg.toarray())
    lab = auto_kmeans(Z, 2, 8)
    try:
        import umap
        U = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=0).fit_transform(Z)
    except Exception:
        from sklearn.manifold import TSNE
        perplex = max(2, min(30, Z.shape[0] // 3 if Z.shape[0] > 3 else 2))
        U = TSNE(n_components=2, random_state=0, init="pca", perplexity=perplex).fit_transform(Z)
    plot_umap_clusters(U, lab, out_png, title)
    return lab

def dotplot_genes(X, genes, cells_meta, clusters, gene_list, out_png, title):
    if X.shape[0] == 0:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    gdf = _extract_gene_matrix(X, genes, gene_list)
    # standardize cluster labels
    cls = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in clusters]
    df = pd.DataFrame({"cluster": cls})
    for g in gene_list:
        df[g] = gdf[g].values
    rows = []
    for cl in sorted(df["cluster"].unique()):
        sub = df[df["cluster"] == cl]
        for g in gene_list:
            pct = float((sub[g] > 0).mean() * 100.0)
            avg = float(sub[g].mean())
            rows.append({"cluster": str(cl), "gene": g, "pct": pct, "avg": avg})
    dd = pd.DataFrame(rows)
    if dd.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No data", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    pvt = dd.pivot_table(index="gene", columns="cluster", values="avg", fill_value=0.0)
    pvt_pct = dd.pivot_table(index="gene", columns="cluster", values="pct", fill_value=0.0)
    gnames = gene_list
    cols = [c for c in pvt.columns]
    fig, ax = plt.subplots(figsize=(0.5*len(cols)+3, 0.3*len(gnames)+3))
    for i, g in enumerate(gnames):
        for j, c in enumerate(cols):
            v = pvt.loc[g, c] if g in pvt.index else 0.0
            s = pvt_pct.loc[g, c] if g in pvt_pct.index else 0.0
            sc = 10 + 190 * (s / 100.0)
            ax.scatter(j, i, s=sc, c=[[v]], cmap="viridis", vmin=pvt.values.min(), vmax=pvt.values.max())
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

def counts_barplot(meta, out_png, title, key):
    if meta.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=200, bbox_inches="tight")
        plt.close()
        return
    c = meta.groupby(["tissue", "sample"])[key].sum().reset_index()
    c["label"] = c["tissue"].astype(str) + "_" + c["sample"].astype(str)
    plt.figure(figsize=(6,4.2))
    ax = sns.barplot(x="label", y=key, data=c, palette="Set3")
    plt.ylabel(key.replace("_", " ").title())
    plt.xlabel("")
    plt.title(title)
    ymax = float(c[key].max())
    headroom = max(1.0, ymax * 0.25)
    plt.ylim(0, ymax + headroom)
    ax.margins(y=0.15)
    for i, v in enumerate(c[key].values):
        ax.text(i, v + max(headroom*0.15, 0.5), str(int(v)), ha="center", va="bottom")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def clonal_fraction_barplot(meta_with_clusters, out_png, title):
    df = meta_with_clusters.copy()
    if df.empty or "cluster" not in df.columns:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clusters", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    df["has_clone"] = df["clonotype"].notna()
    # normalize cluster label strings
    df["cluster"] = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in df["cluster"]]
    stat = df.groupby("cluster", as_index=False)["has_clone"].mean()
    stat["pct"] = stat["has_clone"] * 100.0
    plt.figure(figsize=(6.4,4.2))
    ax = sns.barplot(x=stat["cluster"].astype(str), y=stat["pct"], color="#FDBF6F")
    plt.ylabel("Clonal cells in cluster (%)")
    plt.xlabel("Treg cluster")
    plt.title(title)
    ymax = float(stat["pct"].max())
    headroom = max(1.0, ymax * 0.25)
    plt.ylim(0, min(100, ymax + headroom) if ymax < 100 else ymax + headroom)
    for i, v in enumerate(stat["pct"].values):
        ax.text(i, v + max(headroom*0.15, 0.5), f"{v:.1f}%", ha="center", va="bottom")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def cluster_count_barplot(meta_with_clusters, out_png, title):
    df = meta_with_clusters.copy()
    if df.empty or "cluster" not in df.columns:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clusters", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    df["cluster"] = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in df["cluster"]]
    stat = df["cluster"].value_counts().sort_index().reset_index()
    stat.columns = ["cluster", "cells"]
    plt.figure(figsize=(6.4,4.2))
    ax = sns.barplot(x="cluster", y="cells", data=stat, color="#B2DF8A")
    plt.ylabel("Cells")
    plt.xlabel("Treg cluster")
    plt.title(title)
    ymax = float(stat["cells"].max())
    headroom = max(1.0, ymax * 0.25)
    plt.ylim(0, ymax + headroom)
    ax.margins(y=0.15)
    for i, v in enumerate(stat["cells"].values):
        ax.text(i, v + max(headroom*0.15, 0.5), str(int(v)), ha="center", va="bottom")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def analyze_balf_blood(output_dir):
    paths = {}
    paths["balf_mtx"] = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/BALF/Summary/mRNA/1_Cellranger_result/HYC_BALF/sample_filtered_feature_bc_matrix"
    paths["blood_mtx"] = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/skin+blood/mRNA/1_Cellranger_result/HYC_Blood/sample_filtered_feature_bc_matrix"
    paths["balf_tcr"] = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/BALF/Summary/Multi_omic/mRNA_TCR/cell.meta.data.addTCR.xlsx"
    paths["blood_tcr"] = "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/skin+blood/Multi_omic/mRNA_TCR/cell.meta.data.addTCR.xlsx"
    for k in ["balf_mtx", "blood_mtx"]:
        if not os.path.exists(paths[k]):
            cands = find_dir_with_components(os.path.dirname(paths[k]))
            if cands:
                paths[k] = cands[0]
    for k in ["balf_tcr", "blood_tcr"]:
        if not os.path.exists(paths[k]):
            alt = paths[k].replace("addTCR", "match.TCR")
            if os.path.exists(alt):
                paths[k] = alt
    Xb, gb, cb = read_10x_mtx_dir(paths["balf_mtx"])
    Xt, gt, ct = read_10x_mtx_dir(paths["blood_mtx"])
    mb = load_tcr_mappings_union(
        [paths["balf_tcr"], paths["balf_tcr"].replace("addTCR", "match.TCR")],
        sample_filter="HYC_BALF"
    )
    mt = load_tcr_mappings_union(
        [paths["blood_tcr"], paths["blood_tcr"].replace("addTCR", "match.TCR")],
        sample_filter="HYC_Blood"
    )
    Xb_n, meta_b, gb = build_anndata_like(Xb, gb, cb, mb, tissue="BALF", sample="Patient")
    Xt_n, meta_t, gt = build_anndata_like(Xt, gt, ct, mt, tissue="Blood", sample="Patient")
    meta_all = pd.concat([meta_b, meta_t], ignore_index=True)
    counts_barplot(meta_all, os.path.join(output_dir, "treg_counts_BALF_vs_Blood.png"), "Treg cell counts", "treg")
    Xb_treg, meta_b_treg = select_cells(Xb_n, meta_b, "treg", 1)
    Xt_treg, meta_t_treg = select_cells(Xt_n, meta_t, "treg", 1)
    lab_b = cluster_tregs(Xb_treg, os.path.join(output_dir, "BALF_Treg_UMAP_clusters.png"), "BALF Treg clusters")
    lab_t = cluster_tregs(Xt_treg, os.path.join(output_dir, "Blood_Treg_UMAP_clusters.png"), "Blood Treg clusters")
    meta_b_treg["cluster"] = lab_b
    meta_t_treg["cluster"] = lab_t
    cb_counts = clonotype_counts(meta_b_treg)
    ct_counts = clonotype_counts(meta_t_treg)
    d_b = clone_size_distribution(cb_counts)
    d_t = clone_size_distribution(ct_counts)
    plot_clone_size_distribution(d_b, "BALF Treg clonotype sizes", os.path.join(output_dir, "BALF_Treg_clone_size_distribution.png"))
    plot_clone_size_distribution(d_t, "Blood Treg clonotype sizes", os.path.join(output_dir, "Blood_Treg_clone_size_distribution.png"))
    # Smooth log-log curves with dashed non-clonal boundary
    try:
        plot_clone_size_loess(d_b, os.path.join(output_dir, "BALF_Treg_clone_size_loess.png"))
        plot_clone_size_loess(d_t, os.path.join(output_dir, "Blood_Treg_clone_size_loess.png"))
        plot_rank_abundance(cb_counts, "BALF Treg rank-abundance", os.path.join(output_dir, "BALF_Treg_rank_abundance.png"))
        plot_rank_abundance(ct_counts, "Blood Treg rank-abundance", os.path.join(output_dir, "Blood_Treg_rank_abundance.png"))
    except Exception:
        pass
    set_b = set(cb_counts.index.tolist())
    set_t = set(ct_counts.index.tolist())
    jac_treg = jaccard(set_b, set_t)
    mor_treg = morisita_horn(cb_counts.to_dict(), ct_counts.to_dict())
    shared_t = shared_clone_table(cb_counts, ct_counts)
    shared_t.to_csv(os.path.join(output_dir, "Treg_shared_clonotypes_BALF_vs_Blood.tsv"), sep="\t", index=False)
    plot_shared_clone_expansion(shared_t, ["BALF", "Blood"], os.path.join(output_dir, "Treg_shared_clone_expansion_BALF_vs_Blood.png"))
    # Overlap figures inspired by the provided examples
    venn_overlap_plot(ct_counts, cb_counts, ["Blood", "BALF"], "TCR Clonotype Overlap: Treg Blood vs BALF", os.path.join(output_dir, "Treg_TCR_overlap_venn_BALF_vs_Blood.png"))
    infiltration_scatter(ct_counts, cb_counts, ["Blood", "BALF"], "Treg Shared vs Tissue-only Clones", os.path.join(output_dir, "Treg_TCR_infiltration_scatter_BALF_vs_Blood.png"), out_summary_tsv=os.path.join(output_dir,"Treg_TCR_infiltration_summary.tsv"), seed=1)
    Xb_cla, meta_b_cla = select_cells(Xb_n, meta_b, "cla_treg", 1)
    Xt_cla, meta_t_cla = select_cells(Xt_n, meta_t, "cla_treg", 1)
    cb_counts_c = clonotype_counts(meta_b_cla)
    ct_counts_c = clonotype_counts(meta_t_cla)
    d_b_c = clone_size_distribution(cb_counts_c)
    d_t_c = clone_size_distribution(ct_counts_c)
    plot_clone_size_distribution(d_b_c, "BALF CLA+ Treg clonotype sizes", os.path.join(output_dir, "BALF_CLA_Treg_clone_size_distribution.png"))
    plot_clone_size_distribution(d_t_c, "Blood CLA+ Treg clonotype sizes", os.path.join(output_dir, "Blood_CLA_Treg_clone_size_distribution.png"))
    jac_cla = jaccard(set(cb_counts_c.index.tolist()), set(ct_counts_c.index.tolist()))
    mor_cla = morisita_horn(cb_counts_c.to_dict(), ct_counts_c.to_dict())
    shared_c = shared_clone_table(cb_counts_c, ct_counts_c)
    shared_c.to_csv(os.path.join(output_dir, "CLA_Treg_shared_clonotypes_BALF_vs_Blood.tsv"), sep="\t", index=False)
    plot_shared_clone_expansion(shared_c, ["BALF", "Blood"], os.path.join(output_dir, "CLA_Treg_shared_clone_expansion_BALF_vs_Blood.png"))
    venn_overlap_plot(ct_counts_c, cb_counts_c, ["Blood", "BALF"], "TCR Clonotype Overlap: CLA+ Treg Blood vs BALF", os.path.join(output_dir, "CLA_Treg_TCR_overlap_venn_BALF_vs_Blood.png"))
    infiltration_scatter(ct_counts_c, cb_counts_c, ["Blood", "BALF"], "CLA+ Treg Shared vs Tissue-only Clones", os.path.join(output_dir, "CLA_Treg_TCR_infiltration_scatter_BALF_vs_Blood.png"), out_summary_tsv=os.path.join(output_dir,"CLA_Treg_TCR_infiltration_summary.tsv"), seed=2)
    res = pd.DataFrame([{"group": "Treg BALF vs Blood", "jaccard": jac_treg, "morisita_horn": mor_treg, "n_balf_clones": int(len(cb_counts)), "n_blood_clones": int(len(ct_counts)), "n_shared": int(shared_t.shape[0])},
                        {"group": "CLA+ Treg BALF vs Blood", "jaccard": jac_cla, "morisita_horn": mor_cla, "n_balf_clones": int(len(cb_counts_c)), "n_blood_clones": int(len(ct_counts_c)), "n_shared": int(shared_c.shape[0])}])
    res.to_csv(os.path.join(output_dir, "TCR_similarity_metrics.tsv"), sep="\t", index=False)
    gbasic = ["FOXP3","IL2RA","CTLA4","IKZF2","TIGIT","LAG3"]
    gchem = ["CCR7","CCR4","CCR8","CXCR3","CXCR5","SELL","SELPLG","ITGA4","ITGB7","S1PR1"]
    ginfl = ["IL10","TGFB1","TNF","IFNG","IL1B","IL6","CCL2"]
    if Xb_treg.shape[0] > 0:
        dotplot_genes(Xb_treg, gb, meta_b_treg, meta_b_treg["cluster"], gbasic, os.path.join(output_dir, "BALF_Treg_function_markers_dotplot.png"), "BALF Treg functional markers")
        dotplot_genes(Xb_treg, gb, meta_b_treg, meta_b_treg["cluster"], gchem, os.path.join(output_dir, "BALF_Treg_homing_dotplot.png"), "BALF Treg chemokines and homing")
        dotplot_genes(Xb_treg, gb, meta_b_treg, meta_b_treg["cluster"], ginfl, os.path.join(output_dir, "BALF_Treg_inflammation_dotplot.png"), "BALF Treg cytokines")
    if Xt_treg.shape[0] > 0:
        dotplot_genes(Xt_treg, gt, meta_t_treg, meta_t_treg["cluster"], gbasic, os.path.join(output_dir, "Blood_Treg_function_markers_dotplot.png"), "Blood Treg functional markers")
        dotplot_genes(Xt_treg, gt, meta_t_treg, meta_t_treg["cluster"], gchem, os.path.join(output_dir, "Blood_Treg_homing_dotplot.png"), "Blood Treg chemokines and homing")
        dotplot_genes(Xt_treg, gt, meta_t_treg, meta_t_treg["cluster"], ginfl, os.path.join(output_dir, "Blood_Treg_inflammation_dotplot.png"), "Blood Treg cytokines")
        clonal_fraction_barplot(meta_t_treg, os.path.join(output_dir, "Blood_Treg_clonal_fraction_by_cluster.png"), "Blood Treg clonal fraction by cluster")
    if Xb_treg.shape[0] > 0:
        clonal_fraction_barplot(meta_b_treg, os.path.join(output_dir, "BALF_Treg_clonal_fraction_by_cluster.png"), "BALF Treg clonal fraction by cluster")
    # Heatmap of identical TCR pairs across tissues (panel-like)
    try:
        heatmap_tissue_clone_pairs(pd.concat([meta_b_treg.assign(tissue="BALF"), meta_t_treg.assign(tissue="Blood")], ignore_index=True),
                                   os.path.join(output_dir, "Tissue_identical_TCR_pairs_heatmap.png"))
    except Exception:
        pass
    # Cluster level clonal vs shared scatter (panel-like)
    try:
        tmp_meta = pd.concat([meta_b_treg.assign(tissue="BALF"), meta_t_treg.assign(tissue="Blood")], ignore_index=True)
        cluster_clonal_and_shared_scatter(tmp_meta, os.path.join(output_dir, "Cluster_clonal_vs_shared_scatter.png"))
    except Exception:
        pass
    # Gene-set boxplots across clusters (panel-like)
    gene_sets = {
        "CAMs": ["ITGAL","ITGAM","ITGA4","ITGB1","ITGB2","ICAM1","VCAM1","SELP"],
        "Focal_adhesion": ["PXN","VCL","TLN1","ITGA4","ITGB1","ITGB7"],
        "Transendothelial": ["PECAM1","SPN","CCR7","SELL","SELPLG"],
        "Actin_cytoskeleton": ["ACTB","ACTG1","PFN1","CFL1","ARPC1B","MYH9"],
    }
    try:
        if Xb_treg.shape[0] > 0:
            mbdf = meta_b_treg.copy()
            mbdf["cluster"] = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in mbdf["cluster"]]
            gene_set_boxplots(Xb_treg, gb, mbdf, gene_sets,
                              os.path.join(output_dir, "BALF_Treg_gene_set_boxplots.png"), "cluster")
        if Xt_treg.shape[0] > 0:
            mtdf = meta_t_treg.copy()
            mtdf["cluster"] = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in mtdf["cluster"]]
            gene_set_boxplots(Xt_treg, gt, mtdf, gene_sets,
                              os.path.join(output_dir, "Blood_Treg_gene_set_boxplots.png"), "cluster")
    except Exception:
        pass
    # -------- New analyses per user request --------
    # Treg vs CD4 effector within each tissue: overlap and infiltration + ex-Treg arrow plots
    for tissue, Xn, genes_list, meta_t in [("BALF", Xb_n, gb, meta_b), ("Blood", Xt_n, gt, meta_t)]:
        # compute counts
        sub_treg = meta_t[meta_t["treg"]==1]
        sub_eff = meta_t[meta_t["cd4_eff"]==1]
        ct_treg = clonotype_counts(sub_treg)
        ct_eff = clonotype_counts(sub_eff)
        venn_overlap_plot(ct_treg, ct_eff, ["Treg", "CD4 effector"], f"{tissue}: Treg vs CD4 Effector Clonotype Overlap", os.path.join(output_dir, f"{tissue}_Treg_vs_CD4Eff_venn.png"))
        infiltration_scatter(ct_eff, ct_treg, ["CD4 effector", "Treg"], f"{tissue}: Effector→Treg Infiltration", os.path.join(output_dir, f"{tissue}_Treg_vs_CD4Eff_infiltration.png"), out_summary_tsv=os.path.join(output_dir, f"{tissue}_Treg_vs_CD4Eff_infiltration_summary.tsv"), seed=3)
        shared_cts = set(ct_treg.index) & set(ct_eff.index)
        # build boolean masks aligned with Xn/meta_t
        mask_treg = (meta_t["treg"]==1).values
        mask_eff = (meta_t["cd4_eff"]==1).values
        comb = (mask_treg | mask_eff)
        ex_treg_arrow_plot(Xn[comb], genes_list,
                           meta_t.loc[comb].reset_index(drop=True),
                           group1_mask=meta_t.loc[comb, "treg"].reset_index(drop=True)==1,
                           group2_mask=meta_t.loc[comb, "cd4_eff"].reset_index(drop=True)==1,
                           shared_cts=shared_cts,
                           out_png=os.path.join(output_dir, f"{tissue}_SharedClone_TregStability_vs_Effectorization.png"),
                           title=f"{tissue}: Shared clonotypes (Treg→CD4 effector) stability vs effectorization")
    # Pseudo-time trends for Treg and CLA+ Treg
    if Xb_treg.shape[0] > 4:
        pseudo_trend_plot(Xb_treg, gb, meta_b_treg, os.path.join(output_dir,"BALF_Treg_pseudotime_trends.png"), "BALF Treg pseudo-time trends", root_by="FOXP3")
    if Xt_treg.shape[0] > 4:
        pseudo_trend_plot(Xt_treg, gt, meta_t_treg, os.path.join(output_dir,"Blood_Treg_pseudotime_trends.png"), "Blood Treg pseudo-time trends", root_by="FOXP3")
    if Xb_cla.shape[0] > 4:
        pseudo_trend_plot(Xb_cla, gb, meta_b_cla, os.path.join(output_dir,"BALF_CLA_Treg_pseudotime_trends.png"), "BALF CLA+ Treg pseudo-time trends", root_by="FOXP3")
    if Xt_cla.shape[0] > 4:
        pseudo_trend_plot(Xt_cla, gt, meta_t_cla, os.path.join(output_dir,"Blood_CLA_Treg_pseudotime_trends.png"), "Blood CLA+ Treg pseudo-time trends", root_by="FOXP3")
    # TCR similarity clusters for Treg
    if Xb_treg.shape[0] > 2:
        tcr_cluster_analysis(meta_b_treg.reset_index(drop=True), os.path.join(output_dir,"BALF_Treg_TCRsim"), Xb_treg, gb)
    if Xt_treg.shape[0] > 2:
        tcr_cluster_analysis(meta_t_treg.reset_index(drop=True), os.path.join(output_dir,"Blood_Treg_TCRsim"), Xt_treg, gt)
    # Correlate Treg clonality with inflammation/fibrosis modules (descriptive with two tissues)
    def top_clone_fraction(counts):
        return 0.0 if counts.empty else float(counts.max())/float(counts.sum())
    metrics = []
    for tissue, Xn, genes_list, meta_t, ct_counts_t in [("BALF NB", Xb_n, gb, meta_b, cb_counts), ("Blood NB", Xt_n, gt, meta_t, ct_counts)]:
        # macrophage gate: LST1/MS4A7/SPP1
        mac = (_extract_gene_matrix(Xn, genes_list, ["LST1","MS4A7","SPP1"]) > 0).any(axis=1).values
        fib = (_extract_gene_matrix(Xn, genes_list, ["COL1A1","COL3A1","DCN","ACTA2"]) > 0).any(axis=1).values
        effT = ((meta_t["cd4_eff"]==1) | (meta_t["cd8_eff"]==1)).values
        mac_score = float(gene_module_score(Xn, genes_list, MACRO_FIBROSIS)[mac].mean()) if mac.any() else 0.0
        fib_score = float(gene_module_score(Xn, genes_list, FIBRO_ECM)[fib].mean()) if fib.any() else 0.0
        eff_score = float(gene_module_score(Xn, genes_list, EFFECTOR_T)[effT].mean()) if effT.any() else 0.0
        metrics.append({"tissue": tissue, "treg_top_clone_fraction": top_clone_fraction(ct_counts_t),
                        "mac_fibrosis_module": mac_score, "fibro_ecm_module": fib_score, "effectorT_module": eff_score})
    pd.DataFrame(metrics).to_csv(os.path.join(output_dir,"Tissue_module_vs_Treg_clonality.tsv"), sep="\t", index=False)
    # Extended Treg module dotplots per tissue
    ext_modules = [
        ("IFN_high_Treg", IFN_HIGH_GENES),
        ("Tissue_repair_Treg", TISSUE_REPAIR_TREG),
        ("Th1_like_drift", TH1_LIKE_TREG),
        ("Metabolic_suppressive", METAB_SUPPRESSIVE),
    ]
    for name, geneset in ext_modules:
        if Xb_treg.shape[0] > 0:
            dotplot_genes(Xb_treg, gb, meta_b_treg, meta_b_treg["cluster"], geneset, os.path.join(output_dir, f"BALF_Treg_{name}_dotplot.png"), f"BALF Treg {name}")
        if Xt_treg.shape[0] > 0:
            dotplot_genes(Xt_treg, gt, meta_t_treg, meta_t_treg["cluster"], geneset, os.path.join(output_dir, f"Blood_Treg_{name}_dotplot.png"), f"Blood Treg {name}")
    meta_all.to_csv(os.path.join(output_dir, "merged_cells_metadata.tsv"), sep="\t", index=False)
    return res

def analyze_lung_features_tsv(output_dir):
    root = "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv"
    d = root
    X, genes, barcodes = read_10x_mtx_dir(d)
    Xn = _norm_log1p(X)
    # Use a slightly more permissive Treg gate for lung dataset to avoid overly sparse selection
    g = ["CD3D", "TRAC", "CD4", "FOXP3", "IL2RA", "CTLA4", "IKZF2"]
    df = _extract_gene_matrix(Xn, genes, g)
    tcell = (df["CD3D"] > 0) | (df["TRAC"] > 0)
    cd4p = df["CD4"] > 0
    foxp3p = df["FOXP3"] > 0
    aux = (df["IL2RA"] > 0) & (df["IKZF2"] > 0)
    treg_flag = tcell & cd4p & (foxp3p | aux)
    meta = pd.DataFrame({"barcode": barcodes, "tcell": tcell.values.astype(int), "treg": treg_flag.values.astype(int), "cla_treg": np.zeros(len(barcodes), dtype=int)})
    meta["tissue"] = "Lung"
    meta["sample"] = "Merged"
    counts_barplot(meta, os.path.join(output_dir, "Lung_Treg_counts.png"), "Lung Treg cell counts", "treg")
    Xt, metat = select_cells(Xn, meta, "treg", 1)
    lab = cluster_tregs(Xt, os.path.join(output_dir, "Lung_Treg_UMAP_clusters.png"), "Lung Treg clusters")
    metat["cluster"] = [f"C{int(c)}" if isinstance(c, (int, np.integer)) or (isinstance(c, float) and c.is_integer()) else str(c) for c in lab]
    gbasic = ["FOXP3","IL2RA","CTLA4","IKZF2","TIGIT","LAG3"]
    gchem = ["CCR7","CCR4","CCR8","CXCR3","CXCR5","SELL","SELPLG","ITGA4","ITGB7","S1PR1"]
    ginfl = ["IL10","TGFB1","TNF","IFNG","IL1B","IL6","CCL2"]
    dotplot_genes(Xt, genes, metat, lab, gbasic, os.path.join(output_dir, "Lung_Treg_function_markers_dotplot.png"), "Lung Treg functional markers")
    dotplot_genes(Xt, genes, metat, lab, gchem, os.path.join(output_dir, "Lung_Treg_homing_dotplot.png"), "Lung Treg chemokines and homing")
    dotplot_genes(Xt, genes, metat, lab, ginfl, os.path.join(output_dir, "Lung_Treg_inflammation_dotplot.png"), "Lung Treg cytokines")
    cluster_count_barplot(metat, os.path.join(output_dir, "Lung_Treg_cells_by_cluster.png"), "Lung Treg cells per cluster")
    metat.to_csv(os.path.join(output_dir, "Lung_Treg_metadata.tsv"), sep="\t", index=False)

def write_captions(output_dir, sim_metrics: pd.DataFrame):
    cap = []
    cap.append("Figure: Treg cell counts in BALF and Blood. Bar plot shows the number of CD4+ FOXP3+ cells per tissue. Values above bars indicate counts.")
    cap.append("Figure: UMAP of BALF Treg clusters. Each point is a cell; color denotes data-driven clusters obtained by k-means on PCA. Axes are UMAP1 and UMAP2.")
    cap.append("Figure: UMAP of Blood Treg clusters. Same as above for blood.")
    cap.append("Figure: Clone size spectrum with smooth trend (BALF and Blood). Scatter on log10 axes with a moving-average smooth (red) and a dashed line at size=1 dividing non-clonal from clonal.")
    cap.append("Figure: BALF Treg functional markers. Dot size encodes the percentage of cells expressing a gene within a cluster; color encodes average log1p-normalized expression.")
    cap.append("Figure: BALF Treg chemokines and homing receptors. Encoding as above.")
    cap.append("Figure: BALF Treg cytokines. Encoding as above.")
    cap.append("Figure: Blood Treg functional markers. Encoding as above.")
    cap.append("Figure: Blood Treg chemokines and homing receptors. Encoding as above.")
    cap.append("Figure: Blood Treg cytokines. Encoding as above.")
    cap.append("Figure: Heatmap of identical TCR pairs across tissues. Matrix counts cell pairs sharing the same clonotype within and across BALF/Blood.")
    cap.append("Figure: Scatter of clusters by clonal fraction vs shared-clone fraction. Each point is a Treg cluster.")
    cap.append("Figure: Gene-set boxplots (CAMs, Focal adhesion, Leukocyte transendothelial migration, Actin cytoskeleton) across clusters in BALF and in Blood.")
    cap.append("Figure: BALF Treg clonotype size distribution. Scatter on log10 scales; x= cells per clonotype; y= number of clonotypes.")
    cap.append("Figure: Blood Treg clonotype size distribution. Same as above for blood.")
    cap.append("Figure: Expansion among shared Treg clonotypes. Bars show the percentage of shared clonotypes that are expanded (size>1) in each tissue.")
    cap.append("Figure: Expansion among shared CLA+ Treg clonotypes. Same as above for CLA+ Tregs.")
    cap.append("Figure: Lung dataset Treg counts. Bar plot of CD4+ FOXP3+ cells in the merged lung dataset.")
    cap.append("Figure: Lung Treg UMAP clusters. Clusters identified by k-means on PCA.")
    cap.append("Figure: Lung Treg functional markers dot plot.")
    cap.append("Figure: Lung Treg chemokines and homing receptors dot plot.")
    cap.append("Figure: Lung Treg cytokines dot plot.")
    if sim_metrics is not None and not sim_metrics.empty:
        for _, row in sim_metrics.iterrows():
            cap.append(f"Table: {row['group']} similarity. Jaccard index={row['jaccard']:.3f}; Morisita-Horn index={row['morisita_horn']:.3f}; BALF clones={int(row['n_balf_clones'])}; Blood clones={int(row['n_blood_clones'])}; Shared={int(row['n_shared'])}.")
    ascii_write(os.path.join(output_dir, "captions.txt"), "\n".join(cap))

def audit_outputs(output_dir):
    targets = [
 sap := "Treg_shared_clonotypes_BALF_vs_Blood.tsv",
 "CLA_Treg_shared_clonotypes_BALF_vs_Blood.tsv",
 "TCR_similarity_metrics.tsv",
 "merged_cells_metadata.tsv",
 "Lung_Treg_metadata.tsv",
 "input_catalog.tsv",
    ]
    lines = []
    for t in targets:
        p = os.path.join(output_dir, t)
        if not os.path.exists(p):
            lines.append(f"{t}\tMISSING")
            continue
        try:
            df = pd.read_csv(p, sep="\t")
            zeros = int((df==0).sum().sum()) if not df.empty else 0
            nonnull = int(df.notna().sum().sum())
            lines.append(f"{t}\tshape={df.shape}\tzeros={zeros}\tnonnull={nonnull}")
        except Exception as e:
            lines.append(f"{t}\tread_error={e}")
    ascii_write(os.path.join(output_dir, "tsv_audit.txt"), "\n".join(lines))

def plot_clone_size_loess(df, out_png):
    if df.empty:
        plt.figure(figsize=(4,4))
        plt.text(0.5,0.5,"No clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    x = df["size"].astype(float).values
    y = df["n_clonotypes"].astype(float).values
    lx = np.log10(x + 1e-8)
    ly = np.log10(y + 1e-8)
    order = np.argsort(lx)
    lx, ly = lx[order], ly[order]
    k = max(3, int(len(lx) * 0.2))
    if k % 2 == 0:
        k += 1
    smooth = np.convolve(ly, np.ones(k)/k, mode="same")
    plt.figure(figsize=(4,4))
    plt.scatter(lx, ly, s=12, alpha=0.7)
    plt.plot(lx, smooth, color="red", linewidth=2)
    plt.axvline(0.0, color="black", linestyle="--")
    plt.xlabel("log10(cells per clonotype)")
    plt.ylabel("log10(number of clonotypes)")
    plt.title("Clone size spectrum with smooth trend")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def heatmap_tissue_clone_pairs(meta_treg, out_png):
    df = meta_treg.dropna(subset=["clonotype"]).copy()
    if df.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clonotypes", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    intra_blood = intra_balf = inter = 0
    for _, grp in df.groupby("clonotype"):
        ts = grp["tissue"].values
        n = len(ts)
        for i in range(n):
            for j in range(i+1, n):
                if ts[i] == ts[j] == "Blood":
                    intra_blood += 1
                elif ts[i] == ts[j] == "BALF":
                    intra_balf += 1
                else:
                    inter += 1
    mat = np.array([[intra_blood, inter], [inter, intra_balf]], dtype=float)
    plt.figure(figsize=(4,4))
    sns.heatmap(mat, annot=True, fmt=".0f", cmap="Reds", cbar=False,
                xticklabels=["Blood","BALF"], yticklabels=["Blood","BALF"])
    plt.title("Pairs of cells with identical TCRs")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def cluster_clonal_and_shared_scatter(meta_treg, out_png):
    df = meta_treg.copy()
    if "cluster" not in df.columns or df.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No clusters", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    df["has_clone"] = df["clonotype"].notna()
    ct2tissues = df.dropna(subset=["clonotype"]).groupby("clonotype")["tissue"].nunique()
    shared_cts = set(ct2tissues[ct2tissues >= 2].index)
    df["is_shared"] = df["clonotype"].isin(shared_cts)
    rows = []
    for cl, grp in df.groupby("cluster"):
        n = len(grp)
        if n == 0:
            continue
        pct_clonal = float((grp["has_clone"]).mean() * 100.0)
        pct_shared = float((grp["is_shared"]).mean() * 100.0)
        rows.append({"cluster": str(cl), "pct_clonal": pct_clonal, "pct_shared": pct_shared})
    if not rows:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No data", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    dd = pd.DataFrame(rows)
    plt.figure(figsize=(6.4,4.8))
    x = np.clip(dd["pct_clonal"].values, 0, 100)
    y = np.clip(dd["pct_shared"].values, 0, 100)
    plt.scatter(x, y, s=80)
    for (xc, yc, lab) in zip(x, y, dd["cluster"].values):
        tx = np.clip(xc + 1.2, 0.5, 98.5)
        ty = np.clip(yc + 1.2, 0.5, 98.5)
        plt.annotate(lab, xy=(xc, yc), xytext=(tx, ty),
                     fontsize=9, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.7", alpha=0.7),
                     arrowprops=dict(arrowstyle="-", color="0.7", alpha=0.6, lw=0.8))
    plt.xlabel("Clonal cells in cluster (%)")
    plt.ylabel("Shared clonal cells in cluster (%)")
    plt.title("Clonal vs shared by cluster")
    plt.xlim(0, 100)
    plt.ylim(0, 100)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def gene_set_boxplots(X, genes, meta, gene_sets: Dict[str, List[str]], out_png, group_col: str):
    if X.shape[0] == 0 or meta.empty:
        plt.figure(figsize=(4,3))
        plt.text(0.5,0.5,"No cells", ha="center", va="center")
        plt.axis("off")
        plt.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close()
        return
    scores = {}
    for name, gset in gene_sets.items():
        gm = _extract_gene_matrix(X, genes, gset)
        scores[name] = gm.mean(axis=1).values
    df = pd.DataFrame(scores)
    df[group_col] = meta[group_col].values
    order = sorted(pd.Series(df[group_col]).astype(str).unique())
    plt.figure(figsize=(3.6*len(gene_sets), 4.4))
    for i, (name, _) in enumerate(gene_sets.items(), start=1):
        ax = plt.subplot(1, len(gene_sets), i)
        sns.boxplot(x=group_col, y=name, data=df, ax=ax, showfliers=False, color="#A6CEE3", order=order)
        sns.stripplot(x=group_col, y=name, data=df, ax=ax, color="#1f78b4", size=3, alpha=0.6, jitter=0.2, order=order)
        ax.set_xlabel("")
        ax.set_title(name)
        for label in ax.get_xticklabels():
            label.set_rotation(45)
        ymax = df[name].max()
        ymin = df[name].min()
        if ymax == ymin:
            ax.set_ylim(ymin - 0.05, ymax + 0.05)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

def inspect_inputs(output_dir):
    records = []
    preview_dir = os.path.join(output_dir, "input_previews")
    ensure_dir(preview_dir)
    def preview_text(path, n=5):
        try:
            if path.endswith(".gz"):
                with gzip.open(path, "rt") as f:
                    return "".join([next(f) for _ in range(n)])
            elif path.endswith(".xlsx"):
                df = pd.read_excel(path, nrows=5)
                return "COLUMNS: " + ", ".join(map(str, df.columns))
            elif path.endswith(".mtx") or path.endswith(".mtx.gz"):
                with _open(path) as f:
                    return "".join([next(f) for _ in range(n)])
            else:
                with open(path, "r", errors="ignore") as f:
                    return "".join([next(f) for _ in range(n)])
        except Exception as e:
            return f"Cannot preview: {e}"
    to_check = [
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/barcodes.tsv",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/barcodes.tsv.gz",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/features.tsv",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/features.tsv.gz",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/matrix.mtx",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/matrix.mtx.gz",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/Miao-old_MM_scRNA_lung_merged.rds",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/xd_MM_MDA5_lung_code.R",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/features.tsv/xd_scRNA_control.rds",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/BALF/Summary/Multi_omic/mRNA_TCR/cell.meta.data.addTCR.xlsx",
        "/Users/jiangzixi/Downloads/肺组织分析/dataset/blood+BALF/skin+blood/Multi_omic/mRNA_TCR/cell.meta.data.addTCR.xlsx",
    ]
    for p in to_check:
        exists = os.path.exists(p)
        size = os.path.getsize(p) if exists else 0
        prev = preview_text(p, n=5) if exists else "MISSING"
        records.append({"path": p, "exists": exists, "size": int(size), "preview": prev[:500]})
        with open(os.path.join(preview_dir, os.path.basename(p) + ".preview.txt"), "w", encoding="ascii", errors="ignore") as f:
            f.write(prev if exists else "MISSING")
    pd.DataFrame(records).to_csv(os.path.join(output_dir, "input_catalog.tsv"), sep="\t", index=False)

def main():
    outdir = os.path.join(os.path.dirname(__file__), "output")
    ensure_dir(outdir)
    inspect_inputs(outdir)
    sim = analyze_balf_blood(outdir)
    analyze_lung_features_tsv(outdir)
    write_captions(outdir, sim)
    audit_outputs(outdir)
    ascii_write(os.path.join(outdir, "README_OUTPUTS.txt"), "All figures and tables were generated in ASCII-safe English for manuscript-style reporting.")

if __name__ == "__main__":
    main()
