#!/usr/bin/env python
"""Subset the object based on the cutoffs provided
Usage: subset.py --sample_id sample_id --cr_prefix /path/to/cellranger_outputs --limits_csv /path/to/cutoffs.csv

Options:
  --sample_id         sample id
  --cr_prefix         prefix for cell ranger outputs
  --limits_csv        csv file with subset cutoffs
"""


import logging
import signal
import sys
import os
from pathlib import Path

signal.signal(signal.SIGPIPE, signal.SIG_DFL)

import pandas as pd
import scanpy as sc

import sctk as sk


def calculate_qc(ad, run_scrublet=False):
    """Calculate QC metrics assuming:
    1) .X contains post-soup-removal counts
    2) .raw contains pre-soup-removal counts
    3) .spliced contains spliced counts
    4) .unspliced contains unspliced counts
    """
    sk.calculate_qc(ad, log1p=False)
    if 'raw' in ad.layers:
        sk.calculate_qc(ad, suffix="_raw", layer="raw", log1p=False)
        ad.obs["percent_soup"] = (1 - ad.obs["n_counts"] / ad.obs["n_counts_raw"]) * 100
    if 'spliced' in ad.layers and 'unspliced' in ad.layers:
        sk.calculate_qc(ad, suffix="_spliced", layer="spliced", log1p=False)
        sk.calculate_qc(ad, suffix="_unspliced", layer="unspliced", log1p=False)
        ad.obs["percent_spliced"] = (
            ad.obs["n_counts_spliced"]
            / (ad.obs["n_counts_spliced"] + ad.obs["n_counts_unspliced"])
            * 100
        )
    if run_scrublet:
        sk.run_scrublet(ad)


def subset_anndata(adata, cutoffs):
    for _, row in cutoffs.iterrows():
        metric, low, high = row['metric'], row['low'], row['high']
        if pd.notna(low):
            adata = adata[adata.obs[metric] >= low]
        if pd.notna(high):
            adata = adata[adata.obs[metric] <= high]
    return adata.copy()


FILTERED_NAMES = (
    "filtered_feature_bc_matrix.h5",
    "sample_filtered_feature_bc_matrix.h5",
    "filtered_feature_bc_matrix",
    "sample_filtered_feature_bc_matrix",
)


def find_sample_dir(prefix, sid):
    """<prefix>/<sid>, or <prefix>/<run>/outs/per_sample_outs/<sid> for a pooled multi run."""
    direct = prefix / sid
    if direct.exists():
        return direct
    hits = sorted(prefix.glob(f"*/outs/per_sample_outs/{sid}"))
    if len(hits) == 1:
        return hits[0]
    raise FileNotFoundError(
        f"Cell Ranger output for sample '{sid}': expected {direct} or one "
        f"{prefix}/*/outs/per_sample_outs/{sid}, found {len(hits)}"
    )


def find_filtered_matrix(root_dir, sid):
    """Filtered matrix of a count folder, a multi run folder, its outs/, or a multi per-sample folder.

    When per-sample outputs exist, only the sample's own folder is used, never the run-level matrix.
    """
    per_sample_roots = [d for d in (root_dir / "outs" / "per_sample_outs", root_dir / "per_sample_outs") if d.is_dir()]
    dirs = [d / sid for d in per_sample_roots] if per_sample_roots else [root_dir, root_dir / "outs"]
    for d in dirs:
        for name in FILTERED_NAMES:
            if (d / name).exists():
                return str(d / name)
    # Count folders in a custom layout (e.g. <sample>/scrna/filtered_feature_bc_matrix): search below the sample folder
    if not per_sample_roots:
        for dirpath, dirnames, filenames in os.walk(root_dir):
            dirnames.sort()
            for name in FILTERED_NAMES:
                if name in dirnames or name in filenames:
                    return os.path.join(dirpath, name)
    raise FileNotFoundError(f"No filtered Cell Ranger matrix for sample '{sid}' in {', '.join(map(str, dirs))} or below {root_dir}")


def main(args):

    sid = args.sample_id
    root_dir = find_sample_dir(Path(args.cr_prefix), sid)
    full_path = find_filtered_matrix(root_dir, sid)
    logging.info(f"Reading {full_path}")

    if full_path.endswith(".h5"):
        ad = sc.read_10x_h5(full_path)
    else:
        ad = sc.read_10x_mtx(full_path)

    calculate_qc(ad)

    # filter out mouse cells and genes
    for dirpath, dirnames, filenames in os.walk(root_dir):
        for filename in filenames:
            if filename.startswith("gem_classification"):
                gem_class = pd.read_csv(os.path.join(dirpath, filename), index_col=0)
                ad.obs = pd.concat([ad.obs, gem_class], axis=1)
                ad = ad[ad.obs['call'] == 'GRCh38', ad.var['genome'] == 'GRCh38'].copy()
              
    # subset according to the cutoffs
    cutoffs = pd.read_csv(args.limits_csv)
    ad = subset_anndata(ad, cutoffs)

    ad.obs['sampleID'] = sid

    ad.var['gene_name'] = ad.var_names
    ad.var_names = ad.var['gene_ids']
    
    ad.write(f"{sid}_subsetted.h5ad", compression="gzip")

    return 0


if __name__ == "__main__":
    import argparse
    my_parser = argparse.ArgumentParser()
    my_parser.add_argument("--sample_id", default=None, help="sample id")
    my_parser.add_argument("--cr_prefix", default=None, help="prefix for cell ranger outputs")
    my_parser.add_argument("--limits_csv", default=None, help="csv file with subset cutoffs")

    args = my_parser.parse_args()

    try:
        logLevel = logging.WARN
        logging.basicConfig(
            level=logLevel,
            format="%(asctime)s; %(levelname)s; %(funcName)s; %(message)s",
            datefmt="%y-%m-%d %H:%M:%S",
        )
        main(args)
    except KeyboardInterrupt:
        logging.warning("Interrupted")
        sys.exit(1)
