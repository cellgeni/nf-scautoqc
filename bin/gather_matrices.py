#!/usr/bin/env python
"""
Gather STARsolo/Cell Ranger, Velocyto, and CellBender outputs into one h5ad.

This is a refactored alternative to gather_matrices.py intended for side-by-side
comparison. The original script is left unchanged.
"""

import argparse
import logging
import os
import signal
import sys
import warnings

import anndata
import h5py
import pandas as pd
import scanpy as sc
import sctk as sk

signal.signal(signal.SIGPIPE, signal.SIG_DFL)
warnings.simplefilter(action="ignore", category=FutureWarning)


def _has_any(path, names):
    return any(os.path.exists(os.path.join(path, name)) for name in names)


def is_10x_mtx_dir(path):
    """
    Accept both gzipped and plain 10x/STARsolo matrix triplets.
    Also accept legacy 'genes.tsv(.gz)' in place of 'features.tsv(.gz)'.
    """
    return (
        _has_any(path, ("barcodes.tsv.gz", "barcodes.tsv"))
        and _has_any(path, ("matrix.mtx.gz", "matrix.mtx"))
        and _has_any(path, ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
    )


def has_input(path):
    if path is None:
        return False
    if isinstance(path, str) and path.strip() in ("", "[]", "None"):
        return False
    return os.path.exists(path)


def is_h5(path):
    return os.path.isfile(path) and os.path.realpath(path).endswith(".h5")


# Cell Ranger names raw matrices differently in per_sample_outs (Cell Ranger multi).
CELLRANGER_RAW_NAMES = ("raw_feature_bc_matrix", "sample_raw_feature_bc_matrix")


def find_cellranger_raw(cr_gene_input):
    """Return the raw matrix next to a Cell Ranger filtered matrix, or None."""
    base = os.path.dirname(os.path.realpath(cr_gene_input))
    for name in CELLRANGER_RAW_NAMES:
        raw_h5 = os.path.join(base, f"{name}.h5")
        if os.path.exists(raw_h5):
            return raw_h5
        raw_mtx = os.path.join(base, name)
        if is_10x_mtx_dir(raw_mtx):
            return raw_mtx
    return None


def resolve_gene_input(cr_gene_input, gather_mode, gene_matrix_level):
    """
    Resolve which matrix path to read based on input type and desired level.

    gene_matrix_level:
      - filtered: prefer filtered matrix
      - raw: prefer raw matrix
      - auto: filtered for intersection mode, raw for cellbender mode
    """
    if gene_matrix_level not in ("filtered", "raw", "auto"):
        raise ValueError("gene_matrix_level must be one of: filtered, raw, auto")

    if not os.path.exists(cr_gene_input):
        raise FileNotFoundError(cr_gene_input)

    if gene_matrix_level == "auto":
        prefer_raw = gather_mode == "cellbender"
    else:
        prefer_raw = gene_matrix_level == "raw"

    if os.path.isdir(cr_gene_input) and is_10x_mtx_dir(cr_gene_input):
        input_mode = "starsolo"
        if prefer_raw:
            raw_candidate = os.path.join(os.path.dirname(os.path.realpath(cr_gene_input)), "raw")
            if is_10x_mtx_dir(raw_candidate):
                return input_mode, raw_candidate
        return input_mode, cr_gene_input

    input_mode = "cellranger"
    if is_h5(cr_gene_input) or os.path.isdir(cr_gene_input):
        if prefer_raw:
            raw_path = find_cellranger_raw(cr_gene_input)
            if raw_path is not None:
                return input_mode, raw_path
            logging.warning(
                "No Cell Ranger raw matrix found next to %s; using the filtered matrix instead.",
                os.path.realpath(cr_gene_input),
            )
        if is_h5(cr_gene_input):
            return input_mode, os.path.realpath(cr_gene_input)
        return input_mode, cr_gene_input

    raise ValueError(f"Unrecognized gene matrix input: {cr_gene_input}")


def resolve_gather_mode(gather_mode, cell_or_nuclei):
    """Cell set policy when CellBender is present.

    intersection: CellBender cells also called in the filtered (Cell Ranger/STARsolo) matrix.
    cellbender: CellBender's own cell calls.
    auto: cellbender for cell samples, intersection for nuclei samples.
    """
    if gather_mode == "starsolo":
        logging.warning("gather_mode 'starsolo' is renamed to 'intersection'; using 'intersection'.")
        return "intersection"
    if gather_mode in ("intersection", "cellbender"):
        return gather_mode
    if gather_mode != "auto":
        raise ValueError("gather_mode must be one of: auto, intersection, cellbender")

    label = (cell_or_nuclei or "cell").strip().lower()
    if label == "cell":
        return "cellbender"
    if label == "nuclei":
        return "intersection"
    raise ValueError("gather_mode=auto requires cell_or_nuclei to be either cell or nuclei")


def read_gene_matrix(resolved_path, input_mode):
    if is_h5(resolved_path):
        ad = sc.read_10x_h5(resolved_path)
    else:
        ad = sc.read_10x_mtx(resolved_path)

    if input_mode == "cellranger":
        ad.obs_names = ad.obs_names.str.replace("-1$", "", regex=True)
    standardize_var_names(ad)
    return ad


def standardize_var_names(ad):
    if "gene_name" not in ad.var:
        ad.var["gene_name"] = ad.var_names
    ad.var_names_make_unique()
    return ad


def read_cellbender_matrix(path):
    ad = sk.read_cellbender(path)
    return standardize_var_names(ad)


def read_velocyto_matrix(path):
    ad = sk.read_velocyto(os.path.realpath(path))
    return standardize_var_names(ad)


def align_vars_to_reference(source_ad, reference_var_names, matrix_label):
    if not source_ad.var_names.is_unique:
        raise ValueError(f"{matrix_label} matrix has duplicated feature names after standardization.")

    missing = reference_var_names.difference(source_ad.var_names)
    extra = source_ad.var_names.difference(reference_var_names)
    if len(missing) or len(extra):
        raise ValueError(
            f"{matrix_label} features do not match main matrix "
            f"({len(missing)} missing, {len(extra)} extra)."
        )

    return source_ad[:, reference_var_names]


def align_obs(main_ad, raw_ad, velo_ad=None):
    selected = main_ad.obs_names.intersection(raw_ad.obs_names)
    if len(selected) == 0:
        raise ValueError("No overlapping cell barcodes between main matrix and raw matrix.")

    main_idx = main_ad.obs_names.get_indexer(selected)
    raw_idx = raw_ad.obs_names.get_indexer(selected)

    if (main_idx < 0).any() or (raw_idx < 0).any():
        raise ValueError("Barcode alignment failed for main/raw matrices.")

    if velo_ad is not None:
        selected = selected.intersection(velo_ad.obs_names)
        if len(selected) == 0:
            raise ValueError("No overlapping cell barcodes after including Velocyto matrix.")
        main_idx = main_ad.obs_names.get_indexer(selected)
        raw_idx = raw_ad.obs_names.get_indexer(selected)
        velo_idx = velo_ad.obs_names.get_indexer(selected)
        if (velo_idx < 0).any():
            raise ValueError("Barcode alignment failed for Velocyto matrix.")
        return selected, main_idx, raw_idx, velo_idx

    return selected, main_idx, raw_idx, None


def read_feature_ids(path):
    """Return the gene IDs listed in a 10x h5 file or matrix directory."""
    path = os.path.realpath(path)
    if is_h5(path):
        with h5py.File(path, "r") as handle:
            if "matrix" in handle:
                return pd.Index(handle["matrix/features/id"][()].astype(str))
            genome = next(iter(handle.keys()))  # Cell Ranger v2 h5 layout
            return pd.Index(handle[genome]["genes"][()].astype(str))
    for name in ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"):
        features = os.path.join(path, name)
        if os.path.exists(features):
            ids = pd.read_csv(features, sep="\t", header=None, usecols=[0])[0]
            return pd.Index(ids.astype(str))
    raise ValueError(f"Could not find feature IDs in {path}")


def read_gene_list(path):
    """Read gene IDs or symbols from the first column of a text file."""
    genes = set()
    with open(path) as handle:
        for line in handle:
            value = line.strip().split(",")[0].split("\t")[0].strip()
            if value and not value.startswith("#"):
                genes.add(value)
    if not genes:
        raise ValueError(f"No genes found in {path}")
    return genes


def apply_keep_genes(ad, keep_genes, filtered_input):
    """Restrict genes to the filtered-matrix features or a user gene list."""
    if keep_genes == "all":
        return ad

    if "gene_ids" not in ad.var:
        raise ValueError("--keep_genes needs gene IDs in the gathered matrix (var['gene_ids']).")

    if keep_genes == "filtered":
        keep_ids = read_feature_ids(filtered_input)
        mask = ad.var["gene_ids"].astype(str).isin(keep_ids).to_numpy()
        source = os.path.realpath(filtered_input)
    else:
        if not os.path.isfile(keep_genes):
            raise FileNotFoundError(f"--keep_genes must be 'all', 'filtered' or a gene list file: {keep_genes}")
        wanted = read_gene_list(keep_genes)
        mask = (
            ad.var["gene_ids"].astype(str).isin(wanted)
            | ad.var["gene_name"].astype(str).isin(wanted)
        ).to_numpy()
        source = os.path.realpath(keep_genes)

    if not mask.any():
        raise ValueError(f"--keep_genes {keep_genes} kept no genes (source: {source}).")

    logging.info(
        "keep_genes=%s kept %d of %d genes (source: %s)",
        keep_genes,
        int(mask.sum()),
        ad.n_vars,
        source,
    )
    n_before = ad.n_vars
    ad = ad[:, mask].copy()
    ad.uns["keep_genes"] = {
        "mode": "filtered" if keep_genes == "filtered" else "list",
        "source": source,
        "n_genes_before": n_before,
        "n_genes_after": ad.n_vars,
    }
    return ad


def gather_matrices(
    cr_gene_filtered_mtx,
    cr_velo_filtered_mtx,
    cb_filtered_h5,
    gather_mode,
    cell_or_nuclei="cell",
    gene_matrix_level="auto",
    keep_genes="all",
):
    requested_gather_mode = gather_mode
    gather_mode = resolve_gather_mode(gather_mode, cell_or_nuclei)

    # intersection mode with CellBender: cells are the ones called in the filtered matrix, but
    # the raw layer comes from the raw matrix, whose features match CellBender's (it is run
    # on the raw matrix). Cell Ranger Flex filtered matrices hold only the probe-set genes.
    called_barcodes = None
    if gather_mode == "intersection" and has_input(cb_filtered_h5):
        filtered_mode, filtered_path = resolve_gene_input(
            cr_gene_filtered_mtx, gather_mode=gather_mode, gene_matrix_level="filtered"
        )
        called_barcodes = read_gene_matrix(filtered_path, input_mode=filtered_mode).obs_names
        logging.info("cell calls taken from %s (%d cells)", filtered_path, len(called_barcodes))
        if gene_matrix_level == "auto":
            gene_matrix_level = "raw"

    input_mode, resolved_gene_path = resolve_gene_input(
        cr_gene_filtered_mtx, gather_mode=gather_mode, gene_matrix_level=gene_matrix_level
    )
    cr_gene_ad = read_gene_matrix(resolved_gene_path, input_mode=input_mode)
    logging.info(
        "cr_gene matrix loaded (input=%s, gather_mode=%s, requested_gather_mode=%s, cell_or_nuclei=%s, level=%s, path=%s)",
        input_mode,
        gather_mode,
        requested_gather_mode,
        cell_or_nuclei,
        gene_matrix_level,
        resolved_gene_path,
    )

    cr_velo_ad = None
    if has_input(cr_velo_filtered_mtx):
        cr_velo_ad = read_velocyto_matrix(cr_velo_filtered_mtx)
        logging.info("cr_velo matrix loaded")

    cb_gene_ad = None
    if has_input(cb_filtered_h5):
        cb_gene_ad = read_cellbender_matrix(cb_filtered_h5)
        logging.info("cellbender matrix loaded")

    if cb_gene_ad is not None:
        if gather_mode == "intersection":
            main_ad = cb_gene_ad[cb_gene_ad.obs_names.intersection(called_barcodes)].copy()
            logging.info(
                "kept %d of %d CellBender cells that are also called in the filtered matrix",
                main_ad.n_obs, cb_gene_ad.n_obs,
            )
        elif gather_mode == "cellbender":
            main_ad = cb_gene_ad
        else:
            raise ValueError("gather_mode must be 'intersection' or 'cellbender'")
    else:
        main_ad = cr_gene_ad

    selected_obs, main_idx, raw_idx, velo_idx = align_obs(main_ad, cr_gene_ad, cr_velo_ad)
    cr_gene_ad = align_vars_to_reference(cr_gene_ad, main_ad.var_names, "raw")
    if cr_velo_ad is not None:
        cr_velo_ad = align_vars_to_reference(cr_velo_ad, main_ad.var_names, "Velocyto")

    layers = {
        "raw": cr_gene_ad.X[raw_idx, :],
    }

    if cr_velo_ad is not None:
        layers["spliced"] = cr_velo_ad.X[velo_idx, :]
        layers["unspliced"] = cr_velo_ad.layers["unspliced"][velo_idx, :]
        layers["ambiguous"] = cr_velo_ad.layers["ambiguous"][velo_idx, :]

    ad = anndata.AnnData(
        X=main_ad.X[main_idx, :],
        obs=main_ad.obs.iloc[main_idx].copy(),
        var=main_ad.var.copy(),
        layers=layers,
    )
    ad.obs_names = selected_obs
    if "gene_ids" not in ad.var and "gene_ids" in cr_gene_ad.var:
        ad.var["gene_ids"] = cr_gene_ad.var["gene_ids"].to_numpy()

    for layer in ("spliced", "unspliced", "ambiguous"):
        if layer in ad.layers and hasattr(ad.layers[layer], "eliminate_zeros"):
            ad.layers[layer].eliminate_zeros()

    return apply_keep_genes(ad, keep_genes, cr_gene_filtered_mtx)


def main(args):
    logging.info(args)

    if not os.path.exists(args.cr_gene):
        raise FileNotFoundError(args.cr_gene)

    ad = gather_matrices(
        cr_gene_filtered_mtx=args.cr_gene,
        cr_velo_filtered_mtx=args.cr_velo,
        cb_filtered_h5=args.cb_h5,
        gather_mode=args.gather_mode,
        cell_or_nuclei=args.cell_or_nuclei,
        gene_matrix_level=args.gene_matrix_level,
        keep_genes=args.keep_genes,
    )

    if args.cell_or_nuclei is not None:
        ad.uns["cell_or_nuclei"] = args.cell_or_nuclei
    else:
        logging.info("No cell_or_nuclei provided; defaulting to 'cell'")
        ad.uns["cell_or_nuclei"] = "cell"

    output_h5ad = "gene_velo_cellbender.filtered.h5ad"
    ad.write(output_h5ad, compression="gzip")
    logging.info("done")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cr_gene", required=True, help="Path to gene matrix input")
    parser.add_argument("--cr_velo", default=None, const=None, nargs="?", help="Path to velocyto filtered folder")
    parser.add_argument("--cb_h5", default=None, const=None, nargs="?", help="Path to cellbender h5")
    parser.add_argument("--cell_or_nuclei", default=None, const=None, nargs="?", help="cell or nuclei label")
    parser.add_argument(
        "--gather_mode",
        default="cellbender",
        choices=["auto", "intersection", "cellbender", "starsolo"],
        help="Cell set policy when CellBender is present: intersection (CellBender cells also in the filtered "
        "matrix), cellbender (CellBender's own calls), or auto (cellbender for cell, intersection for nuclei). "
        "'starsolo' is the old name for intersection.",
    )
    parser.add_argument(
        "--gene_matrix_level",
        default="auto",
        choices=["auto", "filtered", "raw"],
        help="Which expression matrix level to use for cr_gene input",
    )
    parser.add_argument(
        "--keep_genes",
        default="all",
        help=(
            "Genes to keep: 'all' keeps every feature in the main matrix, 'filtered' keeps "
            "only features in the Cell Ranger/STARsolo filtered matrix (e.g. Flex probe-set "
            "genes), or a path to a file with one gene ID or symbol per line [default: all]"
        ),
    )
    args = parser.parse_args()

    try:
        logging.basicConfig(
            level=logging.INFO,
            format="%(asctime)s; %(levelname)s; %(funcName)s; %(message)s",
            datefmt="%y-%m-%d %H:%M:%S",
        )
        main(args)
    except KeyboardInterrupt:
        logging.warning("Interrupted")
        sys.exit(1)
