#!/usr/bin/env python
# 20260625_v0.2.4_TrackA_cell2location_DLPFC_full_celltype.py
#
# Track A full-cell-type rerun of the HSSC-certified L6 subdomain biological verification:
#   cell-type deconvolution with cell2location 0.1.5 using the
#   spatialDLPFC snRNA-seq (Huuki-Myers 2024) as the reference.
#   This copy uses the finer `cellType_hc` snRNA-seq labels rather than the
#   coarser `cellType_layer` labels used by the original Track A run.
#
# Pipeline
# --------
#   0. Ensure original Track A cache files exist (run R helper if missing).
#   1. Load the negative-control Visium slice 151673 + snRNA-seq reference
#      .h5ad from cache.
#   2. Filter genes to a shared, expression-passing set.
#   3. Negative-binomial regression on the reference -> cell-type signatures.
#   4. cell2location spatial fit on the negative-control slice.
#   5. Extract posterior mean cell-type abundances per spot.
#   6. Apply HSSC labels for the slice, compute domain-mean abundances and
#      deep - superficial contrasts where applicable.
#   7. Output A1-A4 figures + per-section / cross-section CSVs.
#
# Run
# ---
#   conda run -n cell2loc_env python \
#     scripts/20260625_v0.2.4_TrackA_cell2location_DLPFC_full_celltype.py
#
# Useful flags
# ------------
#   --force-export          : re-run R helper even if cache exists.
#   --skip-train            : skip training, reuse cached model checkpoints.
#   --quick                 : reduce reference training epochs and spatial
#                              iterations for a fast smoke test.
#   --sections 151673       : negative-control slice only (default).

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path
from typing import Iterable


def _probe_cuda_and_set_accelerator() -> str:
    """Decide GPU vs CPU before importing torch / lightning.

    On systems where the installed torch is built against a newer CUDA than
    the host driver supports, torch.cuda.is_available() may still return
    True (or trigger driver errors deep inside lightning). To make the
    behaviour deterministic, we probe in a fresh subprocess and, if CUDA
    is unusable, hide CUDA via CUDA_VISIBLE_DEVICES="" before importing
    torch in this process.
    """
    probe = "\n".join([
        "import sys, warnings",
        "warnings.simplefilter('ignore')",
        "ok = False",
        "try:",
        "    import torch",
        "    if torch.cuda.is_available():",
        "        torch.zeros(1).cuda()",
        "        ok = True",
        "except Exception:",
        "    ok = False",
        "sys.stdout.write('OK' if ok else 'NO')",
    ])
    res = subprocess.run([sys.executable, "-c", probe],
                         capture_output=True, text=True, check=False)
    decision = (res.stdout or "").strip()
    if decision == "OK":
        # Reduce fragmentation-related OOMs on small GPUs (e.g. RTX 3080 10 GB).
        prev = os.environ.get("PYTORCH_CUDA_ALLOC_CONF", "")
        if "expandable_segments" not in prev:
            os.environ["PYTORCH_CUDA_ALLOC_CONF"] = (
                (prev + "," if prev else "") + "expandable_segments:True"
            )
        return "gpu"
    warnings.warn(
        "CUDA unusable on this host; running on CPU. "
        f"(probe stdout={decision!r}, stderr_head="
        f"{(res.stderr or '')[:200]!r})"
    )
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    return "cpu"


ACCELERATOR = _probe_cuda_and_set_accelerator()

import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# ---- Paths and constants ----------------------------------------------------

PROJECT_ROOT = Path("/home/guanao/Projects/spaSigClust")
RESULTS_ROOT = (PROJECT_ROOT / "results"
                / "20260625_spaSigClustHC_DLPFC_151673_v0.2.4_Task2_NegativeControl_LAYER3_BANKSY_K_sweep_depth0.25-0.75")
TRACK_A_ROOT = RESULTS_ROOT / "cell2location_full_celltype_cellType_hc"
# Reuse the already exported Visium/snRNA cache from the original Track A run.
# New model checkpoints and per-spot abundance outputs are written to
# TRACK_A_ROOT inside the K-sweep result directory so this finer-label rerun
# cannot overwrite the existing K-sweep files or the coarse cell2location run.
CACHE_DIR = (PROJECT_ROOT / "results"
             / "20260429_DLPFC_l6_biological_verification"
             / "trackA_cell2location" / "_cache")
MODELS_DIR = TRACK_A_ROOT / "_models"

R_HELPER = PROJECT_ROOT / "scripts" / "20260429_v0.2.3.2_export_DLPFC_for_cell2location.R"
RSCRIPT_BIN = "/usr/bin/Rscript"

SECTION_IDS = ["151673", "151674", "151675", "151676"]
DEFAULT_SECTIONS = ["151673"]

# Cell2location knobs (defaults match the DLPFC tutorial)
N_EPOCHS_REF = 250
N_ITER_SP = 30000
N_CELLS_PER_LOC = 8
DETECTION_ALPHA = 20

REFERENCE_LABEL_KEY = "cellType_hc"

# Full-resolution Huuki-Myers snRNA-seq labels used for this rerun.  These are
# the 26 categories available in the cached `cellType_hc` reference annotation.
PRIORITY_CELL_TYPES = [
    "Astro",
    "EndoMural_01",
    "EndoMural_02",
    "Excit_01",
    "Excit_02",
    "Excit_03",
    "Excit_04",
    "Excit_05",
    "Excit_06",
    "Excit_07",
    "Excit_08",
    "Excit_09",
    "Excit_10",
    "Excit_11",
    "Excit_14",
    "Inhib_01",
    "Inhib_02",
    "Inhib_03",
    "Inhib_04",
    "Inhib_05",
    "Inhib_06",
    "Micro",
    "OPC",
    "Oligo_01",
    "Oligo_02",
    "Oligo_03",
]
# Subset highlighted in the A2 spatial maps
A2_HIGHLIGHTED = ["Excit_01", "Excit_02", "Inhib_01", "Oligo_02", "Astro", "OPC"]

# A3/A4 abundance-based filter and normalization defaults.
# Cell types whose mean abundance share across all (section, domain) rows is
# below MIN_MEAN_SHARE_DEFAULT are dropped from A3/A4 figures (the underlying
# CSVs always retain every cell type).  See plot_a3_heatmap for the meaning of
# the four normalization modes.
MIN_MEAN_SHARE_DEFAULT = 0.03
A3_NORM_DEFAULT = "prop_pct"  # {prop_pct, pair_zscore, pair_center, pair_logratio}


def _sanitize_label(s: str) -> str:
    return s.replace("/", "_")

LAYER_PALETTE = {
    "Layer1": "#E41A1C", "Layer2": "#377EB8", "Layer3": "#4DAF4A",
    "Layer4": "#984EA3", "Layer5": "#FF7F00", "Layer6": "#FFFF33",
    "WM": "#A65628", "NA": "#DDDDDD",
}
HSSC_PALETTE = {
    "superficial-L6": "#1B9E77",
    "deep-L6": "#D95F02",
    "unassigned": "#BDBDBD",
}

# Wes Anderson "Grand Budapest 1" palette for tagging replicates in
# the A3 heatmap row strip.  4 distinct colours, none of them collide
# with the HSSC green/orange.  Hex values from the canonical R
# `wesanderson` package (Karthik et al.).
WES_ANDERSON_GRANDBUDAPEST1 = ["#F1BB7B", "#FD6467", "#5B1A18", "#D67236"]
# Wes Anderson "Zissou 1" continuous palette - the standard Wes Anderson
# sequential ramp used for heatmaps in the wesanderson R package.
# Interpolated to 256 stops to give a smooth continuous gradient.
WES_ANDERSON_ZISSOU1 = ["#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00"]
# Wes Anderson "Darjeeling 1" teal + orange - used for the HSSC strip in
# the publication PDF so the entire palette set stays Wes Anderson.
WES_ANDERSON_DARJEELING1_TEAL = "#00A08A"
WES_ANDERSON_DARJEELING1_ORANGE = "#F98400"


# ---- Utilities --------------------------------------------------------------

def log(msg: str) -> None:
    print(f"[trackA] {msg}", flush=True)


def ensure_cache(force_export: bool) -> None:
    needed = [CACHE_DIR / "snrna_dlpfc.h5ad",
              CACHE_DIR / "hssc_labels.csv"]
    needed += [CACHE_DIR / f"visium_{sid}.h5ad" for sid in SECTION_IDS]
    missing = [p for p in needed if not p.exists()]
    if missing and not force_export:
        log(f"Cache missing {len(missing)} file(s); invoking R helper:")
        for m in missing:
            log(f"   - {m.name}")
    if missing or force_export:
        cmd = [RSCRIPT_BIN, str(R_HELPER)]
        if force_export:
            cmd.append("--force")
        log(f"Running: {' '.join(cmd)}")
        ret = subprocess.run(cmd, check=False)
        if ret.returncode != 0:
            raise RuntimeError(
                f"R helper failed with exit code {ret.returncode}")
    else:
        log("All cache files present; skipping R helper.")


def load_visium(sections: Iterable[str]) -> dict[str, ad.AnnData]:
    out = {}
    for sid in sections:
        path = CACHE_DIR / f"visium_{sid}.h5ad"
        log(f"Loading Visium AnnData: {path}")
        out[sid] = sc.read_h5ad(path)
    return out


def load_snrna() -> ad.AnnData:
    path = CACHE_DIR / "snrna_dlpfc.h5ad"
    log(f"Loading snRNA-seq reference AnnData: {path}")
    return sc.read_h5ad(path)


def attach_hssc_labels_inplace(adata: ad.AnnData, hssc_csv: Path) -> None:
    """Attach 'hssc_label_aligned' to adata.obs from the cache CSV.

    Joins on (sample_id, spot_idx_in_section).  Spots not in the L6
    HSSC table are marked 'not-L6'.
    """
    hssc = pd.read_csv(hssc_csv)
    hssc["sample_id"] = hssc["sample_id"].astype(str)
    hssc["key"] = (hssc["sample_id"] + "_"
                   + hssc["spot_idx_in_section"].astype(int).astype(str))
    lookup = hssc.set_index("key")["hssc_label"]

    sid_str = adata.obs["sample_id"].astype(str)
    key = sid_str + "_" + adata.obs["spot_idx_in_section"].astype(int).astype(str)
    labels = key.map(lookup).fillna("not-L6").astype(str)
    adata.obs["hssc_label_aligned"] = labels.values


def attach_hssc_labels(adatas: dict[str, ad.AnnData], hssc_csv: Path) -> None:
    for adata in adatas.values():
        attach_hssc_labels_inplace(adata, hssc_csv)


# ---- Reference signature (NB regression) -----------------------------------

def filter_reference_genes(adata_ref: ad.AnnData) -> ad.AnnData:
    from cell2location.utils.filtering import filter_genes
    sel = filter_genes(adata_ref, cell_count_cutoff=5,
                       cell_percentage_cutoff2=0.03,
                       nonz_mean_cutoff=1.12)
    n_kept = len(sel) if not hasattr(sel, "sum") or sel.dtype == object else int(sel.sum())
    log(f"Reference gene filter: kept {n_kept} / {adata_ref.n_vars}")
    return adata_ref[:, sel].copy()


def sanitize_reference_labels(adata_ref: ad.AnnData) -> ad.AnnData:
    """Sanitize reference labels so posterior means can be saved to HDF5.

    HDF5 treats "/" as a group-path separator.  The full-resolution
    `cellType_hc` labels currently do not contain slashes, but keeping this
    generic makes the script robust if upstream label names change.
    """
    if REFERENCE_LABEL_KEY not in adata_ref.obs:
        raise KeyError(f"Reference AnnData lacks {REFERENCE_LABEL_KEY!r}. "
                       f"Available obs columns: {list(adata_ref.obs.columns)}")
    raw = adata_ref.obs[REFERENCE_LABEL_KEY].astype(str)
    cleaned = raw.map(_sanitize_label)
    if (raw != cleaned).any():
        n_changed = int((raw != cleaned).sum())
        log(f"Sanitized {REFERENCE_LABEL_KEY} labels (replaced '/' with '_'): "
            f"affected {n_changed} cells across "
            f"{cleaned.nunique()} categories.")
    adata_ref.obs[REFERENCE_LABEL_KEY] = cleaned.astype("category")
    return adata_ref


def train_reference(adata_ref: ad.AnnData, max_epochs: int,
                    save_dir: Path,
                    n_posterior_samples: int = 1000) -> tuple[ad.AnnData,
                                                                pd.DataFrame]:
    from cell2location.models import RegressionModel
    save_dir.mkdir(parents=True, exist_ok=True)

    log("Setting up RegressionModel anndata: batch_key='Sample', "
        f"labels_key='{REFERENCE_LABEL_KEY}'.")
    RegressionModel.setup_anndata(
        adata=adata_ref,
        batch_key="Sample",
        labels_key=REFERENCE_LABEL_KEY,
    )
    model = RegressionModel(adata_ref)
    log(f"Training reference NB regression for {max_epochs} epochs "
        f"(accelerator={ACCELERATOR})...")
    model.train(max_epochs=max_epochs, accelerator=ACCELERATOR)

    log(f"Sampling {n_posterior_samples} posterior samples for cell-type "
        f"signatures...")
    adata_ref = model.export_posterior(
        adata_ref,
        sample_kwargs={"num_samples": n_posterior_samples,
                       "batch_size": 2500,
                       "accelerator": ACCELERATOR})

    model.save(str(save_dir), overwrite=True)
    adata_ref.write_h5ad(save_dir / "ref_signatures.h5ad", compression="gzip")

    if "means_per_cluster_mu_fg" in adata_ref.varm:
        inf_aver = adata_ref.varm["means_per_cluster_mu_fg"].copy()
    else:
        candidates = [k for k in adata_ref.varm.keys()
                      if "means_per_cluster_mu_fg" in k]
        if not candidates:
            raise RuntimeError(
                "Could not find cell-type signature varm in reference adata.")
        inf_aver = adata_ref.varm[candidates[0]].copy()

    inf_aver.columns = [c.replace("means_per_cluster_mu_fg_", "")
                        if c.startswith("means_per_cluster_mu_fg_") else c
                        for c in inf_aver.columns]

    inf_aver.to_csv(save_dir / "inf_aver_signatures.csv")
    log(f"Reference signature shape: {inf_aver.shape}")
    return adata_ref, inf_aver


# ---- Spatial cell2location --------------------------------------------------

def _make_periodic_save_callback(model, save_dir: Path,
                                 every_n_epochs: int):
    """Lightning callback that calls scvi's `model.save()` every N epochs.

    We use scvi's own save path (rather than Lightning's ModelCheckpoint)
    because the trainable parameters live in pyro's parameter store, which
    Lightning's ModelCheckpoint doesn't know about.  Each snapshot is a
    self-contained scvi model directory and can be reloaded with
    `Cell2location.load(<snapshot_dir>, adata)`.
    """
    import lightning.pytorch as pl

    snap_root = Path(save_dir) / "checkpoints"
    snap_root.mkdir(parents=True, exist_ok=True)

    class _PeriodicScviSave(pl.Callback):
        def on_train_epoch_end(self, trainer, pl_module):
            ep = int(trainer.current_epoch) + 1  # 1-indexed for clarity
            if every_n_epochs <= 0 or ep % every_n_epochs != 0:
                return
            snap = snap_root / f"epoch_{ep:05d}"
            try:
                model.save(str(snap), overwrite=True)
                log(f"Saved checkpoint snapshot: {snap}")
            except Exception as e:
                warnings.warn(f"Periodic save at epoch {ep} failed: "
                              f"{type(e).__name__}: {e}")

    return _PeriodicScviSave()


def train_spatial(adata_vis: ad.AnnData, inf_aver: pd.DataFrame,
                  max_iter: int, save_dir: Path,
                  n_posterior_samples: int = 1000,
                  batch_size: int | None = 2500,
                  posterior_batch_size: int | None = 2500,
                  checkpoint_every: int = 5000) -> ad.AnnData:
    """Train cell2location on Visium and export posterior abundances.

    Notes
    -----
    - The cell2location DLPFC tutorial uses full-batch training
      (``batch_size=None``).  That's fine on an A100 / 40+ GB card, but on a
      10 GB consumer GPU (e.g. RTX 3080) with ~17k spots it OOMs.  We default
      to mini-batched training (``batch_size=2500``) which closely matches
      the published workflow and fits comfortably in 10 GB.  Posterior export
      is also mini-batched for the same reason.
    - cell2location only persists a model on `model.save()` AFTER training
      completes, so a crash mid-training (e.g. host RAM OOM) loses everything.
      We attach a Lightning callback that snapshots the model every
      `checkpoint_every` epochs as a safety net.  Snapshots can be reloaded
      with ``Cell2location.load(<snapshot_dir>, adata)``.
    """
    from cell2location.models import Cell2location
    save_dir.mkdir(parents=True, exist_ok=True)

    shared = adata_vis.var_names.intersection(inf_aver.index)
    log(f"Shared genes between Visium and reference signature: {len(shared)}")
    adata_vis = adata_vis[:, shared].copy()
    inf_aver = inf_aver.loc[shared, :].copy()

    Cell2location.setup_anndata(adata=adata_vis, batch_key="sample_id")
    model = Cell2location(
        adata_vis,
        cell_state_df=inf_aver,
        N_cells_per_location=N_CELLS_PER_LOC,
        detection_alpha=DETECTION_ALPHA,
    )

    callbacks = []
    if checkpoint_every and checkpoint_every > 0:
        callbacks.append(
            _make_periodic_save_callback(model, save_dir, checkpoint_every)
        )
        log(f"Periodic snapshots enabled: every {checkpoint_every} epochs "
            f"into {save_dir / 'checkpoints'}")

    log(f"Training cell2location for {max_iter} iterations "
        f"(accelerator={ACCELERATOR}, batch_size={batch_size}, "
        f"n_obs={adata_vis.n_obs})...")
    model.train(max_epochs=max_iter,
                batch_size=batch_size,
                train_size=1,
                accelerator=ACCELERATOR,
                callbacks=callbacks if callbacks else None)

    log(f"Sampling {n_posterior_samples} posterior samples for cell-type "
        f"abundances (posterior_batch_size={posterior_batch_size})...")
    adata_vis = model.export_posterior(
        adata_vis,
        sample_kwargs={"num_samples": n_posterior_samples,
                       "batch_size": posterior_batch_size,
                       "accelerator": ACCELERATOR})

    model.save(str(save_dir), overwrite=True)
    adata_vis.write_h5ad(save_dir / "spatial_with_abundance.h5ad",
                         compression="gzip")
    return adata_vis


def extract_abundance_df(adata_vis: ad.AnnData) -> pd.DataFrame:
    candidates = [k for k in adata_vis.obsm.keys()
                  if k.startswith("means_cell_abundance_w_sf")
                  or k.startswith("q05_cell_abundance_w_sf")]
    means_keys = [k for k in candidates if k.startswith("means_")]
    if not means_keys:
        raise RuntimeError(
            "Could not locate posterior means in adata_vis.obsm (expected "
            "key starting with 'means_cell_abundance_w_sf').")
    key = means_keys[0]
    df = adata_vis.obsm[key]
    if isinstance(df, np.ndarray):
        # Older versions return ndarray; reconstruct columns from var.
        cell_types = [c for c in adata_vis.uns.get("mod", {})
                      .get("factor_names", [])]
        df = pd.DataFrame(df, index=adata_vis.obs_names,
                          columns=cell_types)
    else:
        df = df.copy()
    # Strip the long obsm-key prefix from column names so downstream
    # code can reference cell types by their bare names (e.g. "Excit_L6"
    # instead of "meanscell_abundance_w_sf_Excit_L6").  cell2location's
    # DataFrame columns can come back with either "means_cell_..." or
    # "meanscell_..." (the leading "_" between "means" and "cell" is
    # sometimes dropped); we tolerate both.
    df.columns = [
        re.sub(r"^means_?cell_abundance_w_sf_", "", str(c))
        for c in df.columns
    ]
    log(f"Abundance matrix shape: {df.shape} (key={key})")
    log(f"  cell-type columns (after prefix strip): "
        f"{list(df.columns)}")
    return df


# ---- Per-section processing ------------------------------------------------

def per_section_outputs(adata_vis: ad.AnnData,
                        abundance: pd.DataFrame,
                        sid: str,
                        out_dir: Path) -> pd.DataFrame:
    out_dir.mkdir(parents=True, exist_ok=True)
    sub_mask = adata_vis.obs["sample_id"].astype(str) == sid
    abu = abundance.loc[adata_vis.obs_names[sub_mask], :]
    obs_sub = adata_vis.obs.loc[sub_mask, :].copy()
    obs_sub = obs_sub.assign(x_pxl=adata_vis.obsm["spatial"][sub_mask, 0],
                             y_pxl=adata_vis.obsm["spatial"][sub_mask, 1])

    long = abu.copy()
    long.insert(0, "y_pxl", obs_sub["y_pxl"].values)
    long.insert(0, "x_pxl", obs_sub["x_pxl"].values)
    long.insert(0, "hssc_label", obs_sub["hssc_label_aligned"].values)
    long.insert(0, "spot_idx_in_section",
                obs_sub["spot_idx_in_section"].values)
    long.insert(0, "barcode", obs_sub["barcode"].values)
    long.insert(0, "sample_id", sid)
    long.to_csv(out_dir / "abundance_per_spot.csv", index=False)

    l6 = obs_sub["hssc_label_aligned"].isin(["superficial-L6", "deep-L6"])
    if l6.sum() == 0:
        log(f"  {sid}: no L6 spots with HSSC labels.")
        return pd.DataFrame()

    abu_l6 = abu.loc[l6.values, :]
    labels_l6 = obs_sub["hssc_label_aligned"].values[l6.values]
    means = (pd.DataFrame(abu_l6.values, columns=abu_l6.columns,
                          index=labels_l6)
             .groupby(level=0).mean()
             .reset_index().rename(columns={"index": "domain"}))
    means.to_csv(out_dir / "domain_means.csv", index=False)
    return means.assign(sample_id=sid)


# ---- Plotting helpers ------------------------------------------------------

def plot_a1_certified_panels(adatas: dict[str, ad.AnnData],
                             rds_meta: dict[str, dict],
                             out_path: Path) -> None:
    n = len(adatas)
    fig, axes = plt.subplots(n, 3, figsize=(13, 3.4 * n),
                             constrained_layout=True)
    if n == 1:
        axes = axes.reshape(1, -1)
    for r, sid in enumerate(adatas.keys()):
        adata = adatas[sid]
        coords = adata.obsm["spatial"]
        layers = adata.obs["layer_guess_reordered"].astype(str).values
        l6_mask = layers == "Layer6"

        # Col 1: manual layers + L6 outline
        ax = axes[r, 0]
        for lab, col in LAYER_PALETTE.items():
            sel = layers == lab
            if not sel.any():
                continue
            ax.scatter(coords[sel, 0], coords[sel, 1], s=4, c=col,
                       label=lab, edgecolors="none")
        ax.scatter(coords[l6_mask, 0], coords[l6_mask, 1],
                   s=18, facecolors="none", edgecolors="black", lw=0.4)
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set_title(f"{sid}: manual layers + L6 outline", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        if r == 0:
            ax.legend(fontsize=6, markerscale=1.4, loc="upper right",
                      frameon=False, ncol=2)

        # Col 2: BANKSY K=3
        ax = axes[r, 1]
        bs = rds_meta[sid]["bs_labels"]
        mask_idx = rds_meta[sid]["mask_global_idx"]  # 1-indexed
        coords_sub = rds_meta[sid]["coords_sub"]
        ax.scatter(coords[~np.isin(np.arange(coords.shape[0]),
                                   mask_idx - 1), 0],
                   coords[~np.isin(np.arange(coords.shape[0]),
                                   mask_idx - 1), 1],
                   s=4, c="#EEEEEE", edgecolors="none")
        for k in np.unique(bs):
            sel = bs == k
            ax.scatter(coords_sub[sel, 0], coords_sub[sel, 1], s=14,
                       label=f"BANKSY-{k}", edgecolors="none")
        ax.invert_yaxis(); ax.set_aspect("equal")
        ax.set_title(f"{sid}: BANKSY K=3 (L6)", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        if r == 0:
            ax.legend(fontsize=6, markerscale=1.4, loc="upper right",
                      frameon=False)

        # Col 3: HSSC certified split (aligned)
        ax = axes[r, 2]
        ax.scatter(coords[~np.isin(np.arange(coords.shape[0]),
                                   mask_idx - 1), 0],
                   coords[~np.isin(np.arange(coords.shape[0]),
                                   mask_idx - 1), 1],
                   s=4, c="#EEEEEE", edgecolors="none")
        labs_aligned = adata.obs["hssc_label_aligned"].astype(str).values
        sub_mask = (labs_aligned != "not-L6") & (labs_aligned != "nan")
        for lab, col in HSSC_PALETTE.items():
            sel = labs_aligned == lab
            if not sel.any():
                continue
            ax.scatter(coords[sel, 0], coords[sel, 1], s=14, c=col,
                       label=lab, edgecolors="none")
        ax.invert_yaxis(); ax.set_aspect("equal")
        ax.set_title(f"{sid}: HSSC-certified L6 split", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        if r == 0:
            ax.legend(fontsize=6, markerscale=1.4, loc="upper right",
                      frameon=False)

    fig.suptitle("Track A / Panel A1 - HSSC-certified L6 split",
                 fontsize=11)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    log(f"A1 saved: {out_path}")


def plot_a2_per_section(adatas: dict[str, ad.AnnData],
                        abundance: pd.DataFrame,
                        cell_types: list[str],
                        out_root: Path) -> None:
    cmap = LinearSegmentedColormap.from_list("absc", ["#FFFFCC", "#41B6C4",
                                                       "#225EA8", "#0C2C84"])
    for sid, adata in adatas.items():
        sub_mask = adata.obs_names
        abu_sub = abundance.loc[sub_mask, :]
        coords = adata.obsm["spatial"]
        labs = adata.obs["hssc_label_aligned"].astype(str).values
        ct_present = [c for c in cell_types if c in abu_sub.columns]
        if not ct_present:
            log(f"  {sid}: no priority cell types found in abundance.")
            continue
        ncol = len(ct_present)
        fig, axes = plt.subplots(1, ncol, figsize=(3.2 * ncol, 3.4),
                                 constrained_layout=True)
        if ncol == 1:
            axes = [axes]
        for ax, ct in zip(axes, ct_present):
            vals = abu_sub[ct].values
            vmax = max(np.percentile(vals, 99), 1e-3)
            ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=4,
                       cmap=cmap, vmin=0, vmax=vmax, edgecolors="none")
            for lab, col in HSSC_PALETTE.items():
                if lab == "unassigned":
                    continue
                sel = labs == lab
                if not sel.any():
                    continue
                ax.scatter(coords[sel, 0], coords[sel, 1],
                           s=20, facecolors="none", edgecolors=col, lw=0.5)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.set_title(f"{ct}", fontsize=9)
            ax.set_xticks([]); ax.set_yticks([])
        fig.suptitle(f"Track A / A2: cell2location abundance ({sid})",
                     fontsize=10)
        out_path = out_root / sid / "A2_abundance_maps.png"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=180)
        plt.close(fig)
        log(f"A2 saved: {out_path}")


def filter_by_abundance(domain_means_long: pd.DataFrame,
                        cell_types: list[str],
                        min_share: float) -> list[str]:
    """Keep cell types whose mean abundance share across all (sample_id,
    domain) rows is at least min_share.

    The "share" is the cell type's mean abundance divided by the sum of all
    candidate cell types' mean abundances (so the kept set is interpretable
    as "X% of total cell-type mass on average").  Logs each dropped cell
    type and its share so the filter is fully auditable.
    """
    cts = [c for c in cell_types if c in domain_means_long.columns]
    if not cts:
        log("[trackA][filter] no candidate cell types present in "
            "domain_means_long; nothing to filter.")
        return []
    means = domain_means_long[cts].mean(axis=0)
    total = float(means.sum())
    if total <= 0:
        log("[trackA][filter] total mean abundance is non-positive; "
            "skipping abundance filter.")
        return cts
    share = means / total
    keep = share[share >= min_share].sort_values(ascending=False).index.tolist()
    drop = share[share < min_share].sort_values()
    if len(drop):
        log(f"[trackA][filter] dropped {len(drop)} cell type(s) "
            f"(mean share < {min_share:.2%}):")
        for ct, s in drop.items():
            log(f"    {ct:>14s}  share={s:.2%}")
    log(f"[trackA][filter] kept {len(keep)} cell type(s) "
        f"(mean share >= {min_share:.2%}): {keep}")
    return keep


def plot_a3_heatmap(domain_means_long: pd.DataFrame,
                    cell_types: list[str], out_path: Path,
                    norm_mode: str = A3_NORM_DEFAULT) -> None:
    """A3: domain x cell-type heatmap.

    Layout choices (different from a vanilla z-score heatmap):
      * rows are grouped by *replicate*: each section contributes two
        adjacent rows (superficial-L6 then deep-L6), so the within-
        section contrast reads top-to-bottom in pairs and the
        across-replicate consistency reads vertically through the
        figure.
      * cell types are ordered along the x-axis by mean
        Delta(deep - superficial) computed in raw abundance space (so
        the ordering is identical regardless of norm_mode).
      * two thin colored strips on the y-axis tag each row:
          - inner strip (HSSC palette): superficial-L6 = green,
            deep-L6 = orange.
          - outer strip (Wes Anderson "Grand Budapest 1" palette): one
            colour per section, repeated across that section's two
            rows.
      * thin horizontal dividers separate adjacent replicates.

    Normalization modes
    -------------------
    prop_pct (default):
        Compositional proportion (%) of each cell type within each
        (sample_id, domain) row.  No z-score: each row is divided by
        its own sum so it sums to ~100%, and the heatmap entry is the
        cell type's share of the deconvolved cell-type mass in that
        domain.  Sequential colormap; text overlay shows the exact %.
    pair_zscore:
        Per-section-pair z-score, computed independently for each
        (sample_id, cell_type) pair across the 2 domain rows.  With
        n=2 this reduces to exactly +1/-1, so the figure becomes a
        clean *direction map*: red = higher in this domain than the
        other within the same section.  Consistency across replicates
        reads as column-uniformity.
    pair_center:
        Per-section-pair mean-centering (Delta/2 magnitude preserved,
        no scaling).  Useful when absolute Delta magnitudes matter.
    pair_logratio:
        Collapses each section pair to a single row showing
        log2((deep + eps) / (superficial + eps)).  4-row heatmap.
        Inner HSSC strip is omitted (each row spans both domains).
    """
    cell_types = [c for c in cell_types if c in domain_means_long.columns]
    df = domain_means_long.set_index(["sample_id", "domain"])[cell_types]

    # ---- Column ordering (always in raw abundance space) ------------------
    if {"superficial-L6", "deep-L6"}.issubset(
            df.index.get_level_values("domain")):
        delta_raw = (df.xs("deep-L6", level="domain").mean(axis=0)
                     - df.xs("superficial-L6", level="domain").mean(axis=0))
        col_order = delta_raw.sort_values().index.tolist()
    else:
        col_order = cell_types

    # ---- Apply normalization ----------------------------------------------
    annot_fmt = None
    cmap_name = "RdBu_r"
    if norm_mode == "prop_pct":
        # Compositional proportion within each (section, domain) row.
        # IMPORTANT: the proportion is computed using ONLY the cell types
        # that survived the abundance filter, so the row sums to 100% over
        # the kept set (not the full 13-cell-type set).  This keeps the
        # numbers interpretable for the columns shown in the heatmap.
        row_sum = df.sum(axis=1)
        row_sum = row_sum.replace(0, np.nan)
        z = df.div(row_sum, axis=0) * 100.0
        cbar_label = ("compositional proportion (%) within "
                      "(section, domain), kept cell types only")
        title_suffix = "compositional proportion (% within row)"
        absmax = float(np.nanmax(z.values)) if z.size else 100.0
        absmax = max(absmax, 5.0)
        vmin, vmax = 0.0, absmax
        cmap_name = "YlGnBu"
        annot_fmt = "{:.1f}"
    elif norm_mode == "pair_zscore":
        z = df.groupby(level="sample_id").transform(
            lambda x: (x - x.mean()) / (x.std(ddof=0) + 1e-12))
        cbar_label = "per-pair z-score (sign = direction; +1 = higher of pair)"
        title_suffix = "per-section-pair z-score (direction map)"
        vmin, vmax = -1.05, 1.05
    elif norm_mode == "pair_center":
        z = df.groupby(level="sample_id").transform(lambda x: x - x.mean())
        cbar_label = "deviation from section-pair mean (cell-abundance units)"
        title_suffix = "per-section-pair mean-centered"
        absmax = float(np.nanmax(np.abs(z.values))) if z.size else 1.0
        absmax = max(absmax, 1e-6)
        vmin, vmax = -absmax, absmax
    elif norm_mode == "pair_logratio":
        eps = 1e-3
        deep = df.xs("deep-L6", level="domain")
        sup = df.xs("superficial-L6", level="domain")
        common = deep.index.intersection(sup.index)
        deep = deep.loc[common]
        sup = sup.loc[common]
        z = np.log2((deep + eps) / (sup + eps))
        z.index = pd.MultiIndex.from_tuples(
            [(s, "deep / super") for s in z.index],
            names=["sample_id", "domain"])
        cbar_label = "log2(deep / superficial)"
        title_suffix = "log2 deep/superficial (per section)"
        absmax = float(np.nanmax(np.abs(z.values))) if z.size else 1.0
        absmax = max(absmax, 0.5)
        vmin, vmax = -absmax, absmax
    else:
        raise ValueError(f"Unknown norm_mode: {norm_mode!r}")

    z = z[col_order]

    # ---- Row ordering: per-replicate adjacent ------------------------------
    domain_rank = {"superficial-L6": 0, "deep-L6": 1, "deep / super": 0}
    z_idx = z.reset_index()
    z_idx["_drank"] = z_idx["domain"].map(domain_rank).fillna(99).astype(int)
    z_idx = z_idx.sort_values(["sample_id", "_drank"]).drop(columns=["_drank"])
    z = z_idx.set_index(["sample_id", "domain"])

    # ---- Render -----------------------------------------------------------
    n_cols = len(col_order)
    n_rows = len(z)
    sample_ids_ordered = []
    for (s, _) in z.index:
        if s not in sample_ids_ordered:
            sample_ids_ordered.append(s)
    sample_color_map = {
        s: WES_ANDERSON_GRANDBUDAPEST1[i % len(WES_ANDERSON_GRANDBUDAPEST1)]
        for i, s in enumerate(sample_ids_ordered)
    }
    show_hssc_strip = norm_mode != "pair_logratio"

    fig, ax = plt.subplots(figsize=(0.55 * n_cols + 4.0,
                                    0.45 * n_rows + 2.0))
    im = ax.imshow(z.values, aspect="auto", cmap=cmap_name,
                   vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(col_order, rotation=45, ha="right", fontsize=8)
    yticklabels = [f"{s}  {d}" for (s, d) in z.index]
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(yticklabels, fontsize=8)
    ax.set_xlabel("cell type (ordered by raw Delta = deep - superficial)",
                  fontsize=9)
    ax.set_title(f"Track A / A3: domain x cell-type abundance "
                 f"({title_suffix})",
                 fontsize=10)

    # Optional per-cell text annotations (used by prop_pct mode).
    if annot_fmt is not None:
        # Pick text color per-cell so it stays legible on the YlGnBu ramp:
        # dark text on the light end, white on the dark end.
        threshold = vmin + 0.55 * (vmax - vmin)
        for i in range(n_rows):
            for j in range(n_cols):
                v = z.values[i, j]
                if not np.isfinite(v):
                    continue
                txt = annot_fmt.format(v)
                tcol = "white" if v >= threshold else "black"
                ax.text(j, i, txt, ha="center", va="center",
                        fontsize=6.5, color=tcol)

    # Per-replicate divider lines (one per section boundary).
    samples_seq = [s for (s, _) in z.index]
    rep_boundaries = [i for i in range(1, n_rows)
                      if samples_seq[i] != samples_seq[i - 1]]
    for b in rep_boundaries:
        ax.axhline(b - 0.5, color="black", lw=0.7)

    # Side strips (HSSC domain + Wes Anderson section)
    strip_w = 0.35
    strip_gap = 0.08
    if show_hssc_strip:
        x_hssc = -0.5 - strip_w
        x_rep = x_hssc - strip_gap - strip_w
    else:
        x_hssc = None
        x_rep = -0.5 - strip_w
    for i, (s, d) in enumerate(z.index):
        if show_hssc_strip:
            ax.add_patch(plt.Rectangle(
                (x_hssc, i - 0.5), strip_w, 1.0,
                facecolor=HSSC_PALETTE.get(d, "#BDBDBD"),
                edgecolor="none", clip_on=False))
        ax.add_patch(plt.Rectangle(
            (x_rep, i - 0.5), strip_w, 1.0,
            facecolor=sample_color_map[s],
            edgecolor="none", clip_on=False))
    # Strip headers
    ax.text(x_rep + strip_w / 2.0, -0.85, "Section",
            ha="center", va="bottom", fontsize=7, color="black")
    if show_hssc_strip:
        ax.text(x_hssc + strip_w / 2.0, -0.85, "HSSC",
                ha="center", va="bottom", fontsize=7)
    ax.set_xlim(x_rep - 0.05, n_cols - 0.5)

    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02,
                        label=cbar_label)
    cbar.ax.tick_params(labelsize=8)

    # Compact section-color legend (Wes Anderson) below the colorbar.
    handles = [plt.Rectangle((0, 0), 1, 1,
                             facecolor=sample_color_map[s],
                             edgecolor="none",
                             label=s)
               for s in sample_ids_ordered]
    if show_hssc_strip:
        handles += [plt.Rectangle((0, 0), 1, 1,
                                  facecolor=HSSC_PALETTE["superficial-L6"],
                                  edgecolor="none",
                                  label="superficial-L6"),
                    plt.Rectangle((0, 0), 1, 1,
                                  facecolor=HSSC_PALETTE["deep-L6"],
                                  edgecolor="none",
                                  label="deep-L6")]
    ax.legend(handles=handles, loc="lower left",
              bbox_to_anchor=(0.0, -0.32),
              ncol=len(handles), fontsize=7, frameon=False,
              handlelength=1.0, handletextpad=0.4, columnspacing=1.0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

    out_csv = out_path.with_suffix(".csv")
    # Save the *re-ordered* z-matrix so the CSV matches the figure.
    z.reset_index().to_csv(out_csv, index=False)
    log(f"A3 saved: {out_path}, table: {out_csv}")


def plot_a3_heatmap_publication(domain_means_long: pd.DataFrame,
                                cell_types: list[str],
                                out_pdf: Path,
                                width_mm: float = 90.0) -> None:
    """Nature-style publication PDF of the A3 heatmap.

    Spec
    ----
    - Compositional proportion (% within each (section, domain) row,
      restricted to the kept cell types).  No z-score.
    - Default canvas 90 mm wide (= 1/2 * 180 mm); height auto-set to
      keep the heatmap panel square (aspect ratio 1, ggplot's
      `aspect.ratio = 1`).
    - All text at 8 pt; theme equivalent to `theme_bw()`.
    - No title.  No y-axis tick labels (the side colour strips encode
      both section and HSSC domain).
    - Colorbar is concise: label = "proportion".
    - Wes Anderson palette throughout:
        * heatmap fill   -> Zissou1 continuous (blue -> yellow -> red)
        * HSSC strip     -> Darjeeling1 teal (super) + orange (deep)
        * Section strip  -> Grand Budapest 1 (4 colours)
    """
    cell_types = [c for c in cell_types if c in domain_means_long.columns]
    if not cell_types:
        log("[trackA][A3-pub] no cell types to plot; skipping.")
        return
    df = domain_means_long.set_index(["sample_id", "domain"])[cell_types]

    # ---- Column ordering (raw Delta = deep - super) -----------------------
    domains_present = set(df.index.get_level_values("domain"))
    if {"superficial-L6", "deep-L6"}.issubset(domains_present):
        delta_raw = (df.xs("deep-L6", level="domain").mean(axis=0)
                     - df.xs("superficial-L6", level="domain").mean(axis=0))
        col_order = delta_raw.sort_values().index.tolist()
    else:
        col_order = cell_types

    # ---- Compositional proportion (0-1 scale, sums to ~1 per row) ---------
    row_sum = df.sum(axis=1).replace(0, np.nan)
    z = df.div(row_sum, axis=0)
    z = z[col_order]

    # ---- Per-replicate-adjacent row order ---------------------------------
    domain_rank = {"superficial-L6": 0, "deep-L6": 1}
    z_idx = z.reset_index()
    z_idx["_drank"] = z_idx["domain"].map(domain_rank).fillna(99).astype(int)
    z_idx = z_idx.sort_values(["sample_id", "_drank"]).drop(columns=["_drank"])
    z = z_idx.set_index(["sample_id", "domain"])

    n_cols = len(col_order)
    n_rows = len(z)
    sample_ids_ordered = []
    for (s, _) in z.index:
        if s not in sample_ids_ordered:
            sample_ids_ordered.append(s)
    sample_color_map = {
        s: WES_ANDERSON_GRANDBUDAPEST1[i % len(WES_ANDERSON_GRANDBUDAPEST1)]
        for i, s in enumerate(sample_ids_ordered)
    }
    hssc_pal = {
        "superficial-L6": WES_ANDERSON_DARJEELING1_TEAL,
        "deep-L6": WES_ANDERSON_DARJEELING1_ORANGE,
    }
    cmap = LinearSegmentedColormap.from_list(
        "Zissou1", WES_ANDERSON_ZISSOU1, N=256)

    vmax = float(np.nanmax(z.values)) if z.size else 1.0
    vmax = max(vmax, 0.05)

    # ---- Render -----------------------------------------------------------
    mm = 1.0 / 25.4
    fig_w_in = float(width_mm) * mm
    # Slightly taller than wide so rotated x-tick labels and the bottom
    # legend fit; tight bbox at save time still trims to the figure box.
    fig_h_in = fig_w_in * 1.0
    fig, ax = plt.subplots(figsize=(fig_w_in, fig_h_in))
    fig.patch.set_facecolor("white")

    im = ax.imshow(z.values, aspect="equal", cmap=cmap,
                   vmin=0, vmax=vmax, interpolation="nearest")

    # Per-cell numeric annotations (compositional proportion in [0, 1]).
    # Text colour is chosen per-cell so it stays legible across the
    # Zissou1 ramp (light text on the saturated red end, dark text on
    # the cool/blue end).
    text_threshold = 0.55 * vmax
    for i in range(n_rows):
        for j in range(n_cols):
            v = z.values[i, j]
            if not np.isfinite(v):
                continue
            txt = f"{v:.2f}"
            tcol = "white" if v >= text_threshold else "black"
            ax.text(j, i, txt, ha="center", va="center",
                    fontsize=6, color=tcol)

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(col_order, rotation=45, ha="right", fontsize=8)
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="both", which="major", labelsize=8,
                   length=2.0, width=0.5)
    for spine in ax.spines.values():
        spine.set_linewidth(0.5)

    # Per-replicate divider lines (thin black, between sections).
    samples_seq = [s for (s, _) in z.index]
    rep_boundaries = [i for i in range(1, n_rows)
                      if samples_seq[i] != samples_seq[i - 1]]
    for b in rep_boundaries:
        ax.axhline(b - 0.5, color="black", lw=0.4)

    # Two thin colour strips on the left (in data coordinates).
    strip_w = 0.30
    strip_gap = 0.06
    x_hssc = -0.5 - strip_w
    x_rep = x_hssc - strip_gap - strip_w
    for i, (s, d) in enumerate(z.index):
        ax.add_patch(plt.Rectangle((x_hssc, i - 0.5), strip_w, 1.0,
                                   facecolor=hssc_pal.get(d, "#BDBDBD"),
                                   edgecolor="none", clip_on=False))
        ax.add_patch(plt.Rectangle((x_rep, i - 0.5), strip_w, 1.0,
                                   facecolor=sample_color_map[s],
                                   edgecolor="none", clip_on=False))
    ax.set_xlim(x_rep - 0.05, n_cols - 0.5)

    # Concise colorbar labelled simply "proportion".
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, shrink=0.85)
    cbar.set_label("proportion", fontsize=8)
    cbar.ax.tick_params(labelsize=8, length=2.0, width=0.5)
    cbar.outline.set_linewidth(0.5)

    # Single combined legend at the bottom: section colours + HSSC colours.
    handles = [plt.Rectangle((0, 0), 1, 1,
                             facecolor=sample_color_map[s],
                             edgecolor="none", label=s)
               for s in sample_ids_ordered]
    handles += [plt.Rectangle((0, 0), 1, 1,
                              facecolor=WES_ANDERSON_DARJEELING1_TEAL,
                              edgecolor="none", label="super-L6"),
                plt.Rectangle((0, 0), 1, 1,
                              facecolor=WES_ANDERSON_DARJEELING1_ORANGE,
                              edgecolor="none", label="deep-L6")]
    ax.legend(handles=handles, loc="lower left",
              bbox_to_anchor=(0.0, -0.40),
              ncol=len(handles), fontsize=7, frameon=False,
              handlelength=0.8, handletextpad=0.3, columnspacing=0.7,
              borderpad=0.0)

    fig.savefig(out_pdf, format="pdf", bbox_inches="tight",
                pad_inches=0.02)
    plt.close(fig)
    log(f"A3 publication PDF saved: {out_pdf}")


def compute_contrasts(domain_means_long: pd.DataFrame,
                      cell_types: list[str]) -> pd.DataFrame:
    cell_types = [c for c in cell_types if c in domain_means_long.columns]
    rows = []
    for sid, df in domain_means_long.groupby("sample_id"):
        df = df.set_index("domain")
        if not {"superficial-L6", "deep-L6"}.issubset(df.index):
            continue
        diff = df.loc["deep-L6", cell_types] - df.loc["superficial-L6",
                                                       cell_types]
        for ct, v in diff.items():
            rows.append({"sample_id": sid, "cell_type": ct,
                         "delta_deep_minus_superficial": float(v),
                         "mean_deep": float(df.loc["deep-L6", ct]),
                         "mean_superficial": float(df.loc["superficial-L6",
                                                          ct])})
    return pd.DataFrame(rows)


def plot_a4_contrast(contrasts: pd.DataFrame, out_path: Path,
                     keep_cts: list[str] | None = None) -> None:
    if contrasts.empty or "cell_type" not in contrasts.columns:
        log("[trackA][A4] contrasts empty or missing 'cell_type' column; "
            "skipping plot.  This usually means PRIORITY_CELL_TYPES had "
            "no overlap with the abundance-matrix column names "
            "(check the 'cell-type columns' diagnostic line above).")
        out_path.write_bytes(b"")  # placeholder so pipeline state is visible
        return
    if keep_cts is not None:
        n_before = contrasts["cell_type"].nunique()
        contrasts = contrasts[contrasts["cell_type"].isin(keep_cts)].copy()
        n_after = contrasts["cell_type"].nunique()
        log(f"[trackA][A4] abundance filter applied: "
            f"{n_after}/{n_before} cell types retained for plotting.")
        if contrasts.empty:
            log("[trackA][A4] empty after abundance filter; skipping plot.")
            out_path.write_bytes(b"")
            return
        cell_types = [c for c in keep_cts
                      if c in set(contrasts["cell_type"])]
    else:
        cell_types = list(dict.fromkeys(contrasts["cell_type"].tolist()))
    fig, ax = plt.subplots(figsize=(0.5 * len(cell_types) + 3.5, 4.5))
    sids = sorted(contrasts["sample_id"].unique())
    cmap = plt.get_cmap("tab10")
    for i, sid in enumerate(sids):
        sub = contrasts[contrasts["sample_id"] == sid].set_index("cell_type"
                       ).reindex(cell_types)
        ax.plot(range(len(cell_types)),
                sub["delta_deep_minus_superficial"].values, "-o",
                color=cmap(i), label=sid, markersize=4, linewidth=0.8)
    if not contrasts.empty:
        avg = contrasts.groupby("cell_type"
                              )["delta_deep_minus_superficial"].mean(
                              ).reindex(cell_types)
        ax.plot(range(len(cell_types)), avg.values, "-D",
                color="black", label="mean", markersize=5, linewidth=1.4)
    ax.axhline(0, color="grey", lw=0.5, ls="--")
    ax.set_xticks(range(len(cell_types)))
    ax.set_xticklabels(cell_types, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel(r"$\Delta$ (deep $-$ superficial)")
    ax.set_title("Track A / A4: cross-section deep - superficial contrast",
                 fontsize=10)
    ax.legend(fontsize=7, frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    log(f"A4 saved: {out_path}")


def classify_pattern(contrasts: pd.DataFrame) -> str:
    if contrasts.empty or "cell_type" not in contrasts.columns:
        return ("no contrasts available "
                "(empty or missing 'cell_type' column).")
    means = (contrasts.groupby("cell_type")["delta_deep_minus_superficial"]
             .mean())
    msg_lines = ["[Pattern classification]"]
    pattern1 = means.get("Excit_L6", 0.0)
    pattern2 = max(means.get("Oligo", 0.0), means.get("OPC", 0.0))
    pattern3 = means.get("EndoMural", 0.0)
    msg_lines.append(f"  mean Delta(Excit_L6)         = {pattern1:+.3f}")
    msg_lines.append(f"  mean Delta(Oligo / OPC max)  = {pattern2:+.3f}")
    msg_lines.append(f"  mean Delta(EndoMural)        = {pattern3:+.3f}")

    if pattern1 < -0.05:
        msg_lines.append("  -> Pattern 1 (superficial L6 enriched in L6 neurons).")
    elif pattern1 > 0.05:
        msg_lines.append("  -> Pattern 1 (deep L6 enriched in L6 neurons).")
    if pattern2 > 0.05:
        msg_lines.append("  -> Pattern 2 (deep L6 enriched in glia / WM-adjacent).")
    if pattern3 > 0.02:
        msg_lines.append("  -> Pattern 3 (deep L6 enriched in vascular signal).")
    return "\n".join(msg_lines)


# ---- RDS metadata loader (small reticulate-free pyreadr usage) -------------

def load_rds_meta(sid: str) -> dict:
    """Loads bs_labels, hssc_cert, mask_global_idx, coords_sub from the
    Task3 RDS by shelling out to Rscript (we read CSVs that the Rscript
    writes one-time)."""
    cache_csv = CACHE_DIR / f"rdsmeta_{sid}.csv"
    if not cache_csv.exists():
        rds_path = (PROJECT_ROOT / "results" /
                    f"20260427_spaSigClustHC_DLPFC_{sid}_v0.2.3.2_Task3_Discovery_LAYER6_BANKSY_K=3" /
                    f"dlpfc_{sid}_task3_results.rds")
        rscript = (
            "args <- commandArgs(trailingOnly=TRUE);"
            f"r <- readRDS('{rds_path}');"
            "df <- data.frame(spot_idx_in_section = r$mask_global_idx,"
            "                 hssc_cert = as.integer(r$hssc_cert),"
            "                 bs_labels = as.integer(r$bs_labels),"
            "                 coords_sub_x = r$coords_sub[, 1],"
            "                 coords_sub_y = r$coords_sub[, 2]);"
            f"write.csv(df, '{cache_csv}', row.names=FALSE)"
        )
        ret = subprocess.run([RSCRIPT_BIN, "-e", rscript], check=False)
        if ret.returncode != 0:
            raise RuntimeError(f"Failed to extract RDS metadata for {sid}")
    df = pd.read_csv(cache_csv)
    return {
        "mask_global_idx": df["spot_idx_in_section"].values.astype(int),
        "bs_labels": df["bs_labels"].values.astype(int),
        "hssc_cert": df["hssc_cert"].values.astype(int),
        "coords_sub": df[["coords_sub_x", "coords_sub_y"]].values.astype(float),
    }


# ---- Main -------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--force-export", action="store_true")
    p.add_argument("--skip-train", action="store_true",
                   help="Reuse cached models if present.")
    p.add_argument("--quick", action="store_true",
                   help="Reduce reference epochs and spatial iterations for "
                        "smoke testing.")
    p.add_argument("--ref-subsample", type=int, default=None,
                   help="If set, randomly subsample the reference snRNA-seq to "
                        f"at most N cells per {REFERENCE_LABEL_KEY} "
                        "(smoke testing).")
    p.add_argument("--sections", nargs="+", default=DEFAULT_SECTIONS,
                   help="Subset of section IDs to process. Defaults to the "
                        "negative-control slice 151673 only.")
    p.add_argument("--spatial-batch-size", type=int, default=2500,
                   help="Mini-batch size for cell2location spatial training. "
                        "Reduce on small GPUs (e.g. 1024 for <8 GB). Use 0 "
                        "for full-batch (only safe on >=24 GB cards).")
    p.add_argument("--posterior-batch-size", type=int, default=2500,
                   help="Mini-batch size for posterior sampling.  Use 0 for "
                        "full-batch.")
    p.add_argument("--spatial-iters", type=int, default=N_ITER_SP,
                   help="Number of cell2location spatial training iterations. "
                        f"Default {N_ITER_SP}; the DLPFC ELBO is typically "
                        "well-converged by 15-20k iters.")
    p.add_argument("--checkpoint-every", type=int, default=5000,
                   help="Save a model snapshot every N spatial training "
                        "epochs.  0 disables periodic snapshots.")
    p.add_argument("--min-share", type=float, default=MIN_MEAN_SHARE_DEFAULT,
                   help="Drop cell types whose mean abundance share across "
                        "all (section, domain) rows is below this threshold "
                        "from A3/A4 figures.  CSV outputs keep all cell "
                        f"types.  Default {MIN_MEAN_SHARE_DEFAULT:.2f}.")
    p.add_argument("--a3-norm",
                   choices=["prop_pct", "pair_zscore", "pair_center",
                            "pair_logratio"],
                   default=A3_NORM_DEFAULT,
                   help="A3 normalization. prop_pct (default) plots the "
                        "compositional proportion (%%) of each cell type "
                        "within each (section, domain) row -- no z-score, "
                        "rows sum to ~100%%; pair_zscore is per-section-pair "
                        "z-score (with n=2 this is mathematically +/-1, a "
                        "direction map); pair_center subtracts the "
                        "section-pair mean and preserves Delta magnitude; "
                        "pair_logratio collapses to a 4-row "
                        "log2(deep/superficial) heatmap.")
    return p.parse_args()


def main() -> int:
    args = parse_args()

    sections = list(args.sections)
    for sid in sections:
        if sid not in SECTION_IDS:
            warnings.warn(f"Unknown section id: {sid}")

    n_epochs_ref = 30 if args.quick else N_EPOCHS_REF
    n_iter_sp = 800 if args.quick else int(args.spatial_iters)
    n_post_samples = 100 if args.quick else 1000

    TRACK_A_ROOT.mkdir(parents=True, exist_ok=True)
    MODELS_DIR.mkdir(parents=True, exist_ok=True)

    log(f"Sections: {sections}")
    log(f"Reference epochs: {n_epochs_ref} | Spatial iters: {n_iter_sp} "
        f"| N_cells/loc: {N_CELLS_PER_LOC} | detection_alpha: {DETECTION_ALPHA}")
    log(f"Output root: {TRACK_A_ROOT}")

    ensure_cache(force_export=args.force_export)

    # Reference signature
    ref_sig_path = MODELS_DIR / "reference" / "ref_signatures.h5ad"
    inf_aver_path = MODELS_DIR / "reference" / "inf_aver_signatures.csv"
    if args.skip_train and inf_aver_path.exists():
        log(f"Reusing cached reference signatures: {inf_aver_path}")
        inf_aver = pd.read_csv(inf_aver_path, index_col=0)
    else:
        adata_ref = load_snrna()
        if args.ref_subsample is not None:
            keep_idx = []
            rng = np.random.default_rng(0)
            for ct, sub in adata_ref.obs.groupby(REFERENCE_LABEL_KEY):
                if len(sub) <= args.ref_subsample:
                    keep_idx.extend(sub.index.tolist())
                else:
                    keep_idx.extend(rng.choice(sub.index.values,
                                               size=args.ref_subsample,
                                               replace=False).tolist())
            log(f"Subsampling reference: {len(keep_idx)} / "
                f"{adata_ref.n_obs} cells "
                f"(<= {args.ref_subsample} per {REFERENCE_LABEL_KEY})")
            adata_ref = adata_ref[keep_idx, :].copy()
        adata_ref = sanitize_reference_labels(adata_ref)
        adata_ref = filter_reference_genes(adata_ref)
        adata_ref, inf_aver = train_reference(
            adata_ref, max_epochs=n_epochs_ref,
            save_dir=MODELS_DIR / "reference",
            n_posterior_samples=n_post_samples)

    # Visium
    adatas = load_visium(sections)
    attach_hssc_labels(adatas, CACHE_DIR / "hssc_labels.csv")

    spatial_h5 = MODELS_DIR / "spatial" / "spatial_with_abundance.h5ad"
    if args.skip_train and spatial_h5.exists():
        log(f"Reusing cached spatial AnnData: {spatial_h5}")
        adata_vis = sc.read_h5ad(spatial_h5)
    else:
        adata_vis = ad.concat(adatas, label="sample_id_concat",
                              join="inner", merge="same")
        adata_vis.obs_names_make_unique()
        adata_vis.uns["spatial_sections"] = list(adatas.keys())
        spatial_bs = (None if args.spatial_batch_size in (0, None)
                      else int(args.spatial_batch_size))
        post_bs = (None if args.posterior_batch_size in (0, None)
                   else int(args.posterior_batch_size))
        adata_vis = train_spatial(adata_vis, inf_aver,
                                   max_iter=n_iter_sp,
                                   save_dir=MODELS_DIR / "spatial",
                                   n_posterior_samples=n_post_samples,
                                   batch_size=spatial_bs,
                                   posterior_batch_size=post_bs,
                                   checkpoint_every=int(args.checkpoint_every))

    abundance = extract_abundance_df(adata_vis)
    abundance.to_csv(TRACK_A_ROOT / "abundance_all_spots.csv")

    # Always (re-)attach HSSC labels onto adata_vis directly, in case the
    # cached spatial AnnData was saved before the labels were added.
    attach_hssc_labels_inplace(adata_vis, CACHE_DIR / "hssc_labels.csv")

    # Per-section CSVs and concatenation
    domain_means_all = []
    for sid in sections:
        out_dir = TRACK_A_ROOT / sid
        means = per_section_outputs(adata_vis, abundance, sid, out_dir)
        if not means.empty:
            domain_means_all.append(means)

    domain_means_long = (pd.concat(domain_means_all, ignore_index=True)
                         if domain_means_all else pd.DataFrame())
    if not domain_means_long.empty:
        domain_means_long.to_csv(TRACK_A_ROOT / "domain_means_long.csv",
                                 index=False)

    # A1: certified panels
    rds_meta = {sid: load_rds_meta(sid) for sid in sections}
    plot_a1_certified_panels(adatas, rds_meta,
                             TRACK_A_ROOT / "A1_certified_l6_panels.png")

    # A2: per-section maps
    plot_a2_per_section(adatas, abundance, A2_HIGHLIGHTED, TRACK_A_ROOT)

    # A3 / A4 / pattern classification
    if not domain_means_long.empty:
        cts = [c for c in PRIORITY_CELL_TYPES if c in
               domain_means_long.columns]
        if not cts:
            available = [c for c in domain_means_long.columns
                         if c not in ("sample_id", "domain")]
            log("[trackA][warn] none of PRIORITY_CELL_TYPES matched "
                "domain_means_long columns.")
            log(f"[trackA][warn]   PRIORITY_CELL_TYPES = {PRIORITY_CELL_TYPES}")
            log(f"[trackA][warn]   available columns   = {available}")
            log("[trackA][warn] downstream A3/A4 will be skipped or empty; "
                "update PRIORITY_CELL_TYPES (or extract_abundance_df) "
                "to fix the mismatch.")
        keep_cts = filter_by_abundance(domain_means_long, cts,
                                       min_share=float(args.min_share))
        plot_a3_heatmap(domain_means_long, keep_cts,
                        TRACK_A_ROOT / "A3_domain_celltype_heatmap.png",
                        norm_mode=str(args.a3_norm))
        # Nature publication-grade PDF (compositional proportion, Wes
        # Anderson palette, 90 mm wide).  Always emitted alongside the
        # diagnostic PNG; independent of --a3-norm.
        plot_a3_heatmap_publication(
            domain_means_long, keep_cts,
            TRACK_A_ROOT / "A3_domain_celltype_heatmap.pdf",
            width_mm=90.0)
        # Keep the full (unfiltered) contrast table on disk so no information
        # is lost; the filter only affects the A4 line plot.
        contrasts = compute_contrasts(domain_means_long, cts)
        contrasts.to_csv(TRACK_A_ROOT / "A4_contrast_table.csv", index=False)
        plot_a4_contrast(contrasts,
                         TRACK_A_ROOT / "A4_cross_section_contrast.png",
                         keep_cts=keep_cts)
        with open(TRACK_A_ROOT / "pattern_classification.txt", "w") as f:
            f.write(classify_pattern(contrasts) + "\n")

    log("Track A complete.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
