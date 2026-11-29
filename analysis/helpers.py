# Imports
from bed_reader import open_bed
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy import stats
from pyliftover import LiftOver


# Directory variables
ROOT = Path(__file__).resolve().parent.parent

LDREF_DIR = ROOT / "data" / "genotype" / "LDREF"
EXPRESSION_FILE = ROOT / "data" / "phenotype" / "GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz"
GENE_ANNOT_FILE = ROOT / "data" / "annotation" / "gencode.v19.annotation.gtf.gz"
HEIGHT_GWAS_FILE = ROOT / "data" / "gwas" / "Height.gwas.txt.gz"

OUT_EQTL = ROOT / "output" / "part1_eqtl"
OUT_PRS = ROOT / "output" / "part2_prs"

PLINK2 = ROOT / "tools" / ("plink2.exe" if sys.platform.startswith("win") else "plink2")



# Helper functions
def read_expression(path=EXPRESSION_FILE):
    return pd.read_csv(path, sep="\t", compression="infer")


def read_gene_annotation(path=GENE_ANNOT_FILE):
    if str(path).endswith((".gtf", ".gtf.gz")):
        rows = []
        with pd.io.common.get_handle(path, "r", compression="infer") as h:
            for line in h.handle:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "gene":
                    continue
                attrs = {}
                for part in f[8].strip().split(";"):
                    part = part.strip()
                    if not part:
                        continue
                    k, v = part.split(" ", 1)
                    attrs[k] = v.strip('"')
                rows.append({
                    "ID":    attrs.get("gene_name", ""),
                    "CHR":   int(f[0].replace("chr", "")) if f[0].replace("chr", "").isdigit() else f[0].replace("chr", ""),
                    "START": int(f[3]),
                    "STOP":  int(f[4]),
                    "SYM":   attrs.get("gene_id", "").split(".")[0],
                    "TYPE":  attrs.get("gene_type", ""),
                    "STRAND": f[6],
                })
        return pd.DataFrame(rows)
    return pd.read_csv(path, sep="\t", compression="infer")


def read_bim(prefix):
    return pd.read_csv(f"{prefix}.bim", sep="\t", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"])


def read_fam(prefix):
    return pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])


def read_genotypes(prefix):
    bed = open_bed(f"{prefix}.bed")
    geno = bed.read(dtype="float32")
    iids = [str(s) for s in bed.iid]
    return geno, iids, read_bim(prefix)


def read_gwas_sumstats(path=HEIGHT_GWAS_FILE):
    return pd.read_csv(path, sep=r"\s+", compression="infer")


def read_sscore(path):
    return pd.read_csv(path, sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})


def ldref_prefix(chrom):
    return LDREF_DIR / f"1000G.EUR.{chrom}"


def plink_run(args, *, check=True, quiet=True):
    if not PLINK2.exists():
        raise FileNotFoundError(
            f"plink2 not found at {PLINK2}. Place the executable in {ROOT / 'tools'}."
        )
    out = subprocess.run([str(PLINK2), *map(str, args)], capture_output=True, text=True, check=check)
    if not quiet:
        print(out.stdout)
        if out.stderr:
            print(out.stderr)
    return out


def plink_clump(bfile, sumstats, out, *, snp_field="SNP", p_field="P", r2=0.1, kb=250, p1=1.0, extract=None):
    args = ["--bfile", bfile, "--clump", sumstats, "--clump-snp-field", snp_field, "--clump-field", p_field, "--clump-p1", p1, "--clump-r2", r2, "--clump-kb", kb, "--out", out]
    if extract is not None:
        args += ["--extract", extract]
    plink_run(args)
    return out.with_suffix(".clumps")


def plink_score(bfile, score_file, out, *, snp_col, a1_col, beta_col, q_range, q_values, extract=None):
    args = ["--bfile", bfile, "--score", score_file, snp_col, a1_col, beta_col, "header", "--q-score-range", q_range, q_values, "--out", out]
    if extract is not None:
        args += ["--extract", extract]
    plink_run(args)


def vectorized_ols(G, y):
    G = np.asarray(G, dtype=np.float64).copy()
    y = np.asarray(y, dtype=np.float64)

    col_means = np.nanmean(G, axis=0)
    nan_mask = np.isnan(G)
    if nan_mask.any():
        G[nan_mask] = np.take(col_means, np.where(nan_mask)[1])

    keep = np.where(G.var(axis=0) > 0)[0]
    if keep.size == 0:
        return pd.DataFrame(columns=["snp_idx", "beta", "se", "pval"])
    G = G[:, keep]

    n = G.shape[0]
    y_c = y - y.mean()
    G_c = G - G.mean(axis=0, keepdims=True)
    GtG = (G_c ** 2).sum(axis=0)
    Gty = G_c.T @ y_c
    beta = Gty / GtG
    rss = np.maximum(0.0, (y_c ** 2).sum() - beta * Gty)
    se = np.sqrt((rss / (n - 2)) / GtG)
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = beta / se
    pval = 2 * stats.t.sf(np.abs(tstat), df=n - 2)
    return pd.DataFrame({"snp_idx": keep, "beta": beta, "se": se, "pval": pval})


def cis_snp_indices(bim, start, stop, window=500_000):
    pos = bim["pos"].to_numpy()
    return np.where((pos >= start - window) & (pos <= stop + window))[0]


def eqtl_for_gene(geno, bim, expr_vec, start, stop, *, gene= None, window=500_000):
    cols = cis_snp_indices(bim, start, stop, window)
    if cols.size == 0:
        return pd.DataFrame()
    res = vectorized_ols(geno[:, cols], expr_vec)
    if res.empty:
        return res
    real = cols[res["snp_idx"].to_numpy()]
    out = pd.DataFrame({
        "gene": gene,
        "snp": bim["snp"].to_numpy()[real],
        "chr": bim["chr"].to_numpy()[real],
        "pos": bim["pos"].to_numpy()[real],
        "a1": bim["a1"].to_numpy()[real],
        "beta": res["beta"].to_numpy(),
        "se": res["se"].to_numpy(),
        "pval": res["pval"].to_numpy(),
    })
    out["neglog10p"] = -np.log10(out["pval"])
    return out


def _impute(G, means):
    G = G.copy()
    nan = np.isnan(G)
    if nan.any():
        G[nan] = np.take(means, np.where(nan)[1])
    return G


def _ols_beta_p(G, y):
    n = G.shape[0]
    beta = np.full(G.shape[1], np.nan)
    pval = np.full(G.shape[1], np.nan)
    ok = G.var(axis=0) > 0
    if ok.any():
        Gc = G[:, ok] - G[:, ok].mean(axis=0)
        yc = y - y.mean()
        GtG = (Gc ** 2).sum(axis=0)
        Gty = Gc.T @ yc
        b = Gty / GtG
        rss = np.maximum(0.0, (yc ** 2).sum() - b * Gty)
        se = np.sqrt((rss / (n - 2)) / GtG)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = b / se
        beta[ok] = b
        pval[ok] = 2 * stats.t.sf(np.abs(t), df=n - 2)
    return beta, pval


def _greedy_clump(G, pos, pval, r2=0.1, kb=250):
    cand = np.where(np.isfinite(pval))[0]
    order = cand[np.argsort(pval[cand])]
    Gc = G - G.mean(axis=0)
    sd = Gc.std(axis=0)
    removed = np.zeros(G.shape[1], dtype=bool)
    kept = []
    span, n = kb * 1000, len(G)
    for i in order:
        if removed[i] or sd[i] == 0:
            continue
        kept.append(i)
        removed[i] = True
        for j in np.where(np.abs(pos - pos[i]) <= span)[0]:
            if removed[j] or sd[j] == 0:
                continue
            r = (Gc[:, i] @ Gc[:, j]) / (n * sd[i] * sd[j])
            if r * r > r2:
                removed[j] = True
    return kept


def cross_validate_gene(geno, bim, expr_vec, start, stop, *, thresholds=None, window=500_000, splits=(0.8, 0.1, 0.1), seed=42, null=True):
    if thresholds is None:
        thresholds = [1, 0.05, 0.01, 0.001, 0.00001]

    cols = cis_snp_indices(bim, start, stop, window)
    if cols.size == 0:
        return None

    y = np.asarray(expr_vec, dtype=float)
    keep_ind = np.isfinite(y)
    G = geno[np.ix_(keep_ind, cols)].astype(float)
    y = y[keep_ind]
    pos = bim["pos"].to_numpy()[cols]
    n = len(y)
    if n < 20:
        return None

    rng = np.random.default_rng(seed)
    idx = rng.permutation(n)
    n_tr, n_va = int(splits[0] * n), int(splits[1] * n)
    tr, va, te = idx[:n_tr], idx[n_tr:n_tr + n_va], idx[n_tr + n_va:]

    train_means = np.nanmean(G[tr], axis=0)
    train_means = np.where(np.isfinite(train_means), train_means, 0.0)
    G_tr = _impute(G[tr], train_means)

    def run_pipeline(yv):
        beta, pval = _ols_beta_p(G_tr, yv[tr])
        kept = _greedy_clump(G_tr, pos, pval)

        def r2_at(th, subset):
            use = [j for j in kept if np.isfinite(pval[j]) and pval[j] <= th]
            if not use:
                return np.nan
            prs = _impute(G[np.ix_(subset, use)], train_means[use]) @ beta[use]
            yy = yv[subset]
            m = np.isfinite(prs) & np.isfinite(yy)
            if m.sum() < 5 or np.std(prs[m]) == 0:
                return np.nan
            return float(np.corrcoef(prs[m], yy[m])[0, 1] ** 2)

        vals = np.array([r2_at(t, va) for t in thresholds], dtype=float)
        bi = int(np.nanargmax(np.where(np.isfinite(vals), vals, -np.inf))) if np.any(np.isfinite(vals)) else 0
        return {"n_clumped": len(kept), "best_threshold": thresholds[bi],
                "val_r2": vals[bi], "test_r2": r2_at(thresholds[bi], te)}

    real = run_pipeline(y)
    out = {"n_cis": int(cols.size), **real}

    if null:
        out["null_test_r2"] = run_pipeline(rng.permutation(y))["test_r2"]

    return out


def write_range_list(path, thresholds=[0.001, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]):
    Path(path).write_text("\n".join(f"{t} 0 {t}" for t in thresholds) + "\n")
    return Path(path)


def qc_sumstats(gwas, *, info_min=0.8, maf_min=0.01):
    d = gwas.copy()
    if "BETA" not in d.columns and "OR" in d.columns:
        d["BETA"] = np.log(d["OR"])
    a1, a2 = d["A1"].str.upper(), d["A2"].str.upper()
    d = d[~(a1.map({"A": "T", "T": "A", "C": "G", "G": "C"}) == a2)]
    if "INFO" in d.columns:
        d = d[d["INFO"] > info_min]
    if "MAF" in d.columns:
        d = d[d["MAF"] > maf_min]
    return d[~d["SNP"].duplicated()].reset_index(drop=True)


def clump_per_chromosome(sumstats_file, out_dir, *, extract=None, prefix="clump"):
    index_snps = []
    for chrom in range(1, 23):
        bfile = ldref_prefix(chrom)
        if not Path(f"{bfile}.bed").exists():
            continue
        clumps = plink_clump(bfile, sumstats_file, out_dir / f"{prefix}_chr{chrom}", extract=extract)
        if clumps.exists():
            index_snps.extend(pd.read_csv(clumps, sep=r"\s+")["ID"].tolist())
    return index_snps


def aggregate_scores(out_dir, pattern, threshold):
    total = None
    for chrom in range(1, 23):
        f = out_dir / f"{pattern}_chr{chrom}.{threshold}.sscore"
        if not f.exists():
            continue
        sc = read_sscore(f).assign(s=lambda x: x["SCORE1_AVG"] * x["ALLELE_CT"])[["IID", "s"]]
        if total is None:
            total = sc.rename(columns={"s": "prs"})
        else:
            total = total.merge(sc, on="IID", how="outer")
            total["prs"] = total["prs"].fillna(0) + total["s"].fillna(0)
            total = total.drop(columns="s")
    return total if total is not None else pd.DataFrame(columns=["IID", "prs"])

def ldref_allele_freqs(out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    frames = []
    for chrom in range(1, 23):
        out = out_dir / f"ldref_chr{chrom}"
        plink_run(["--bfile", ldref_prefix(chrom), "--freq", "--out", out])
        frames.append(pd.read_csv(f"{out}.afreq", sep="\t"))
    freqs = pd.concat(frames, ignore_index=True).rename(columns={"#CHROM": "CHR", "ID": "SNP"})
    freqs["MAF"] = np.minimum(freqs["ALT_FREQS"], 1 - freqs["ALT_FREQS"])
    return freqs[["CHR", "SNP", "REF", "ALT", "MAF"]]


def read_ldsc_sumstats(path):
    return pd.read_csv(path, sep="\t", compression="infer")


def ldsc_to_sumstats(ldsc, freqs):
    d = ldsc.merge(freqs, on="SNP", how="inner")
    same = (d["A1"] == d["ALT"]) & (d["A2"] == d["REF"])
    swapped = (d["A1"] == d["REF"]) & (d["A2"] == d["ALT"])
    d = d[(same | swapped) & (d["MAF"] > 0)].copy()
    p = d["MAF"]
    d["BETA"] = d["Z"] / np.sqrt(2 * p * (1 - p) * (d["N"] + d["Z"] ** 2))
    d["P"] = np.maximum(2 * stats.norm.sf(np.abs(d["Z"])), 1e-300)
    return d[["CHR", "SNP", "A1", "A2", "N", "Z", "P", "BETA", "MAF"]].reset_index(drop=True)


def liftover_intervals(df, chain_file, max_length_change=0.1):
    lo = LiftOver(str(chain_file))
    rows = []
    for r in df.itertuples(index=False):
        a = lo.convert_coordinate(r.chr, int(r.start))
        b = lo.convert_coordinate(r.chr, int(r.end) - 1)
        if not a or not b:
            continue
        (ca, pa, sa, _), (cb, pb, sb, _) = a[0], b[0]
        if ca != cb or sa != "+" or sb != "+" or pb < pa:
            continue
        old_len, new_len = int(r.end) - int(r.start), pb + 1 - pa
        if abs(new_len - old_len) > max_length_change * old_len + 10:
            continue
        rows.append({"chr": ca.replace("chr", ""), "start": pa, "end": pb + 1})
    return pd.DataFrame(rows, columns=["chr", "start", "end"])


def merge_intervals(df):
    merged = {}
    for chrom, g in df.sort_values(["chr", "start"]).groupby("chr"):
        starts, ends = [], []
        for s, e in zip(g["start"].to_numpy(), g["end"].to_numpy()):
            if starts and s <= ends[-1]:
                ends[-1] = max(ends[-1], e)
            else:
                starts.append(s)
                ends.append(e)
        merged[str(chrom)] = (np.array(starts), np.array(ends))
    return merged


def in_intervals(merged, chrom, positions):
    positions = np.asarray(positions)
    starts, ends = merged.get(str(chrom), (np.array([]), np.array([])))
    if len(starts) == 0:
        return np.zeros(len(positions), dtype=bool)
    i = np.searchsorted(starts, positions, side="right") - 1
    return (i >= 0) & (positions < ends[np.clip(i, 0, None)])
