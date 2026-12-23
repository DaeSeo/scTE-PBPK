import re
from pathlib import Path

import numpy as np
import pandas as pd

ORGANS = ("heart", "kidney", "liver", "lung", "skin")
EXCLUDE = re.compile(
    r"fetal|organoid|cell_?line|culture|tumou?r|cancer|carcinoma|stratum_corneum|"
    r"basal_layer|granular_spinous|basement_membrane|dermis|PXD012101_(Betz|Purkinje)", re.I)
EXPR = ["Gene", "Gene name", "Tissue", "Cluster", "Cell type", "Read count", "nCPM"]
META = ["Tissue", "Cluster", "Cell type", "Cell type detail", "Cell type class",
        "Cell count", "Included in aggregation", "Annotation reliability"]


def hpa_file(folder, stem, columns):
    files = [p for p in folder.rglob(stem + "*") if p.is_file() and re.fullmatch(
        re.escape(stem) + r"(?: \(\d+\))?\.tsv(?:\.gz|\.zip)?", p.name)]
    if not files:
        raise FileNotFoundError(f"Missing {folder / stem}.tsv (.zip or .gz also accepted)")
    path = min(files, key=lambda p: (len(p.parts), len(p.name), str(p)))
    print(f"HPA · {path.name}", flush=True)
    first = pd.read_csv(path, sep="\t", header=None, nrows=1).iloc[0, 0]
    return dict(filepath_or_buffer=path, sep="\t", dtype={"Cluster": str},
                names=None if first == columns[0] else columns)


def hpa(folder, genes):
    meta = pd.read_csv(**hpa_file(folder, "rna_single_cell_clusters", META))
    if "Included in aggregation" in meta:
        meta = meta[meta["Included in aggregation"].str.strip().str.lower() == "yes"]
    meta = meta[["Tissue", "Cluster", "Cell count"]].rename(columns={"Cell count": "cells"})
    meta["Tissue"] = meta.Tissue.str.strip().str.lower().replace({"heart muscle": "heart"})
    meta = meta[meta.Tissue.isin(ORGANS)].copy()
    meta["cells"] = pd.to_numeric(meta.cells.astype(str).str.replace(",", "", regex=False))
    parts = []
    with pd.read_csv(**hpa_file(folder, "rna_single_cell_cluster", EXPR), chunksize=250000,
                     usecols=["Gene name", "Tissue", "Cluster", "Cell type", "nCPM"]) as chunks:
        for i, chunk in enumerate(chunks, 1):
            if i % 20 == 0:
                print(f"HPA · reading block {i} (250,000 rows per block)", flush=True)
            chunk["Gene name"] = chunk["Gene name"].astype("string").str.strip().str.upper()
            rows = chunk[chunk["Gene name"].isin(genes)]
            if len(rows):
                parts.append(rows.copy())
    if not parts:
        raise ValueError(f"No HPA cluster expression found for {sorted(genes)}")
    df = pd.concat(parts, ignore_index=True)
    df["Tissue"] = df.Tissue.str.strip().str.lower().replace({"heart muscle": "heart"})
    df = df.merge(meta, on=["Tissue", "Cluster"], validate="many_to_one")
    df = df.rename(columns={"Tissue": "tissue", "Cell type": "cell_type", "Gene name": "gene_name"})
    df["cell_type"] = df.cell_type.str.strip().str.lower()
    df["weighted"] = pd.to_numeric(df.nCPM) * df.cells
    groups = df.groupby(["gene_name", "tissue", "cell_type"], as_index=False)
    out = groups[["cells", "weighted"]].sum()
    out["nCPM"] = out.weighted / out.cells
    return out.drop(columns="weighted")


def stem(name):
    return re.sub(r"\.(txt|tsv)$", "", name.strip().removeprefix("9606-"))


def values(path, genes, ids, v5=False):
    result = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if v5:
                offset = int(fields[0].isdigit() and len(fields) >= 3)
                gene = ids.get(fields[offset])
                if gene not in genes:
                    continue
                value = fields[offset+1]
            else:
                gene = fields[0].strip().upper()
                if gene not in genes:
                    continue
                if len(fields) < 3:
                    raise ValueError(f"Expected gene, STRING ID and ppm in {path}")
                ids[fields[1]] = gene
                value = fields[2]
            amount = float(value)
            if not np.isfinite(amount) or amount < 0:
                raise ValueError(f"Invalid ppm for {gene} in {path}")
            result[gene] = amount
    return result


def paxdb(raw, genes, v5=False):
    folder = raw / ("paxdb_v5" if v5 else "paxdb_v6")
    files = {}
    for path in sorted(folder.rglob("*"), key=lambda p: (len(p.parts), str(p))):
        if path.is_file() and path.suffix in (".txt", ".tsv") and not path.name.startswith("."):
            files.setdefault(stem(path.name), path)
    ids, rows = {}, []
    if v5:
        for path in (raw / "paxdb_v6").rglob("*-integrated.*"):
            if path.suffix in (".txt", ".tsv") and not path.name.startswith("."):
                values(path, genes, ids)
        missing = genes - set(ids.values())
        if missing:
            raise ValueError(f"Need PaxDb v6 STRING IDs for {sorted(missing)} to read v5")
    for organ in ORGANS:
        name = organ.upper() + "-integrated"
        if name not in files:
            raise FileNotFoundError(f"Missing 9606-{name}.txt under {folder}")
        path = files[name]
        with path.open(encoding="utf-8-sig") as fh:
            weights = next((line.partition(":")[2] for line in fh if line.startswith("#weights:")), "")
        if not weights.strip():
            raise ValueError(f"No #weights in {path}")
        integrated = values(path, genes, ids, v5)
        for item in weights.strip().split(";"):
            if not item.strip():
                continue
            dataset, _, weight = item.rpartition(":")
            dataset = stem(dataset)
            if EXCLUDE.search(dataset):
                continue
            if dataset not in files:
                raise FileNotFoundError(f"{path.name} requires {dataset}.txt under {folder}")
            row = dict(tissue=organ, paxdb_weight=float(weight))
            row.update({gene+"_integrated": integrated.get(gene, 0.) for gene in genes})
            row.update(values(files[dataset], genes, ids, v5))
            rows.append(row)
    return pd.DataFrame(rows).reindex(columns=["tissue", "paxdb_weight", *genes,
                                              *(g+"_integrated" for g in genes)]).fillna(0)


def combine(cells, datasets, gene):
    df = cells[cells.gene_name.str.upper() == gene].copy()
    if df.empty or gene not in datasets:
        raise ValueError(f"Missing RNA or protein input for {gene}")
    share = df.cells / df.groupby("tissue").cells.transform("sum")
    df = df[(df.cells >= 10) & (share >= .001)].copy()
    df["nCPM"] = df.nCPM.fillna(1e-6).replace(0., 1e-6)
    if df.empty:
        raise ValueError(f"No eligible HPA groups for {gene} after filtering")
    if set(ORGANS) - set(datasets.tissue):
        raise ValueError("Missing retained PaxDb datasets for one or more organs")
    for organ, group in datasets.groupby("tissue"):
        integrated = group[gene+"_integrated"].iloc[0]
        positive = group[group[gene] > 0].sort_values(gene, kind="stable")
        median = mean = integrated
        if len(positive):
            w = positive.paxdb_weight.to_numpy(float)
            v = positive[gene].to_numpy(float)
            if not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
                raise ValueError(f"Invalid PaxDb weights in {organ}")
            median = v[np.searchsorted(w.cumsum()/w.sum(), .5-1e-12)]
            mean = np.sum(w*v)/w.sum()
        df.loc[df.tissue == organ, ["ppm_primary", "ppm_lower", "ppm_upper"]] = [median, integrated, mean]
    print(f"{gene} · {len(df)} cell groups after HPA filtering")
    if not (df[["ppm_primary", "ppm_upper", "ppm_lower"]].max().max() > 0):
        raise ValueError(f"No positive PaxDb measurements for {gene}. Check release and identifier format.")
    return df


def sources(data, genes, mode, scenario, expression):
    raw = data / "raw"
    study = data / "study"
    picked = {}
    study_files = [study / "hpa_cells.csv", study / "paxdb_bulk_anchor_datasets.csv"]
    if expression:
        return {next(iter(genes)): (expression.name, expression)}
    if mode == "auto":
        for gene in genes:
            for path in (data / "external" / f"{gene}_allocation.csv", data / f"{gene}.csv"):
                if path.is_file():
                    picked[gene] = (str(path.relative_to(data)), path)
                    break
        has_hpa = any((raw / "hpa").rglob("rna_single_cell_cluster*"))
        has_paxdb = any((raw / "paxdb_v6").rglob("*-integrated.*"))
        mode = "raw" if has_hpa or has_paxdb else "study"
    needed = genes - picked.keys()
    if not needed:
        return picked
    if mode == "raw-v5":
        print("Exploratory v5 comparison only. Drug parameters retain the v6.1 study settings.")
    if mode in ("raw", "raw-v5"):
        print(f"Preparing {mode} inputs from {raw}", flush=True)
        datasets = paxdb(raw, needed, mode == "raw-v5")
        cells = hpa(raw / "hpa", needed)
        for gene in needed:
            picked[gene] = (f"{mode} / {gene}", combine(cells, datasets, gene))
    elif mode == "processed":
        suffix = "" if scenario == "primary" else f"_bulk-{scenario}"
        for gene in needed:
            path = data / "processed" / f"Final_{gene}_Data{suffix}.csv"
            df = pd.read_csv(path, float_precision="round_trip")
            if "bulk_scenario" in df and not df.bulk_scenario.astype(str).str.startswith(scenario).all():
                raise ValueError(f"Check the bulk scenario in {path}")
            picked[gene] = (path.name, df.rename(columns={"bulk_ppm": "ppm_"+scenario}))
    elif mode == "study" and any(p.exists() for p in study_files):
        cells = pd.read_csv(study / "hpa_cells.csv", float_precision="round_trip")
        datasets = pd.read_csv(study / "paxdb_bulk_anchor_datasets.csv")
        for gene in needed:
            picked[gene] = (f"study / {gene}", combine(cells, datasets[datasets.included], gene))
    else:
        for gene in needed:
            path = Path(__file__).parent / "inputs" / f"{gene}.csv"
            if not path.is_file():
                raise FileNotFoundError(f"Supply {gene} via --inputs raw or --expression.")
            picked[gene] = (f"inputs/{path.name}", path)
    return picked
