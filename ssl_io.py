"""Spatial SSL hand-off for the Ambystoma habitat project.

This module owns the geospatial side of the two-phase spatial SSL plan:
manifest/covariate loading, joint nodata + open-water masking, the fixed
14-class NLCD one-hot encoding, train-chunk normalization, streaming 64x64
patch sampling from 512x512 super-tiles, the point-centered Phase 2 patch
loader, the shared seam-buffer / Boyce helpers from MaxEnt.ipynb, and the
sliding-window GeoTIFF writer.  The model, masking, loss and training loop
belong in Maanav's notebooks.

The tensor-batch contract for pretraining is:

    patches    float32 [B, 21, 64, 64]  (or [B, 22, 64, 64] with valid mask)
    valid_mask bool    [B, 1, 64, 64]
    chunk_id   int64   [B]
    col_off    int64   [B]   top-left raster column of each 64x64 patch
    row_off    int64   [B]   top-left raster row of each 64x64 patch

Channels 0..6 are the z-scored continuous covariates in
CONTINUOUS_NAMES order; channels 7..20 are the fixed NLCD one-hot classes in
NLCD_CLASSES order; channel 21 (optional) is the validity mask.  Invalid
pixels are zeroed *after* standardization and one-hot encoding.
"""

from __future__ import annotations

import json
import os
import time
from contextlib import ExitStack
from datetime import datetime, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio as rio
from rasterio.transform import Affine
from rasterio.windows import Window
from rasterio.windows import transform as window_transform
from scipy.stats import spearmanr
import torch
from torch.utils.data import DataLoader, Dataset, Sampler

__all__ = [
    "PATCH_SIZE", "TOKEN_STRIDE", "SUPER_TILE",
    "CROPS_PER_TILE_MIN", "CROPS_PER_TILE_MAX", "MIN_VALID_FRACTION",
    "NLCD_CLASSES", "OPEN_WATER_CODE", "NODATA_UINT8", "NODATA_FLOAT",
    "CONTINUOUS_NAMES", "LAND_COVER_NAME", "N_CHANNELS",
    "N_CHANNELS_WITH_MASK", "BUFFER_M", "BOYCE_WINDOW", "BOYCE_STEPS",
    "NODATA",
    "load_manifest", "load_norm_stats", "norm_stats_arrays", "save_norm_stats",
    "joint_valid_mask", "assemble_patch", "valid_crop_offsets",
    "read_raw_window", "read_padded_window",
    "build_supertile_index", "load_supertile_index", "save_supertile_index",
    "fit_norm_stats",
    "PretrainPatchDataset", "ChunkBalancedTileSampler",
    "make_pretrain_dataloader",
    "assign_chunk_ids_to_points", "load_point_tables",
    "sample_valid_at_points", "PointPatchDataset", "make_point_dataloader",
    "raster_profile", "chunk_transform", "chunk_faces", "seam_buffer_mask",
    "boyce_index", "stitch_chunk_rasters", "write_suitability_geotiff",
]

# ---------------------------------------------------------------------------
# Constants shared with the rest of the plan / MaxEnt.ipynb
# ---------------------------------------------------------------------------
PATCH_SIZE = 64
TOKEN_STRIDE = 8                      # one token = 8 x 8 pixels = 240 m x 240 m
SUPER_TILE = 512
CROPS_PER_TILE_MIN = 4
CROPS_PER_TILE_MAX = 8
MIN_VALID_FRACTION = 0.90

# Fixed tensor channel order (plan section 3.2).
CONTINUOUS_NAMES = [
    "FctImp",
    "canopy_cover",
    "gnatsgo_aws0_150",
    "polaris_ph_mean_0_5",
    "polaris_ksat_mean_0_5_log10",
    "six_state_twi",
    "wetland_distance",
]
LAND_COVER_NAME = "land_cover"
NLCD_CLASSES = [21, 22, 23, 24, 31, 41, 42, 43, 52, 71, 81, 82, 90, 95]
OPEN_WATER_CODE = 11
NODATA_UINT8 = 255
NODATA_FLOAT = -9999.0

N_CONTINUOUS = len(CONTINUOUS_NAMES)
N_CHANNELS = N_CONTINUOUS + len(NLCD_CLASSES)      # 21
N_CHANNELS_WITH_MASK = N_CHANNELS + 1              # 22
REQUIRED_COVARIATES = CONTINUOUS_NAMES + [LAND_COVER_NAME]

# Downstream evaluation constants, matching MaxEnt.ipynb.
BUFFER_M = 10_000.0
BOYCE_WINDOW = 0.1
BOYCE_STEPS = 100
NODATA = -9999.0


# ---------------------------------------------------------------------------
# Manifest / covariates / normalization stats
# ---------------------------------------------------------------------------
def _clean_nodata(value):
    """Turn a manifest nodata entry (None, NaN, string) into a float or None."""
    if value is None:
        return None
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    if np.isnan(value):
        return None
    return value


def load_manifest(manifest_path):
    """Read the MaxEnt_data_prep hand-off and resolve the 8 covariate paths.

    Nothing is re-derived: the grid, chunk table, covariate order and point
    table names all come from the manifest and the CSV tables beside it.
    """
    with open(manifest_path) as fh:
        manifest = json.load(fh)
    prep_dir = os.path.dirname(os.path.abspath(manifest_path))
    chunks = pd.read_csv(os.path.join(prep_dir, manifest["chunks"]["table"]))
    covariates = pd.read_csv(os.path.join(prep_dir, manifest["covariates"]["table"]))

    cov_by_name = {str(row["name"]): row for _, row in covariates.iterrows()}
    missing = [name for name in REQUIRED_COVARIATES if name not in cov_by_name]
    if missing:
        raise ValueError(f"covariate(s) missing from covariates.csv: {missing}")

    layer_paths = {}
    nodata_by_name = {}
    for name in REQUIRED_COVARIATES:
        row = cov_by_name[name]
        path = str(row["path"])
        if not os.path.isabs(path):
            path = os.path.join(prep_dir, path)
        layer_paths[name] = path
        nodata_by_name[name] = _clean_nodata(row.get("nodata", np.nan))

    grid = manifest["grid"]
    width_px = int(grid["width_px"])
    height_px = int(grid["height_px"])
    bounds = [float(v) for v in grid["bounds"]]
    crs = manifest["crs"]
    for name, path in layer_paths.items():
        with rio.open(path) as src:
            if src.width != width_px or src.height != height_px:
                raise ValueError(
                    f"{name} is {src.width} x {src.height} px, "
                    f"manifest grid is {width_px} x {height_px}"
                )
            if str(src.crs) != str(crs):
                raise ValueError(f"{name} is {src.crs}, manifest is {crs}")
            if not np.allclose(src.bounds, bounds, rtol=0, atol=1.0):
                raise ValueError(f"{name} bounds do not match the manifest grid")

    chunks = chunks.copy()
    for column in ("chunk_id", "col_off", "row_off", "width_px", "height_px"):
        chunks[column] = chunks[column].astype(int)

    return {
        "manifest": manifest,
        "prep_dir": prep_dir,
        "chunks": chunks,
        "covariates": covariates,
        "layer_paths": layer_paths,
        "nodata_by_name": nodata_by_name,
        "grid": grid,
        "crs": crs,
        "transform": Affine(*grid["transform"]),
    }


def load_norm_stats(path):
    with open(path) as fh:
        return json.load(fh)


def norm_stats_arrays(norm_stats):
    """Return (means, stds) float64 arrays of length 7 from a stats dict/path."""
    if isinstance(norm_stats, (str, os.PathLike)):
        norm_stats = load_norm_stats(norm_stats)
    if not isinstance(norm_stats, dict):
        raise TypeError("norm_stats must be a dict or a path to norm_stats.json")

    mean_by_name = norm_stats.get("mean_by_name")
    std_by_name = norm_stats.get("std_by_name")
    if isinstance(mean_by_name, dict) and isinstance(std_by_name, dict):
        means = [mean_by_name[name] for name in CONTINUOUS_NAMES]
        stds = [std_by_name[name] for name in CONTINUOUS_NAMES]
    else:
        mean_value = norm_stats.get("mean", norm_stats.get("means"))
        std_value = norm_stats.get("std", norm_stats.get("stds"))
        if isinstance(mean_value, dict) and isinstance(std_value, dict):
            means = [mean_value[name] for name in CONTINUOUS_NAMES]
            stds = [std_value[name] for name in CONTINUOUS_NAMES]
        else:
            means = mean_value
            stds = std_value

    means = np.asarray(means, dtype=np.float64).reshape(-1)
    stds = np.asarray(stds, dtype=np.float64).reshape(-1)
    if means.size != N_CONTINUOUS or stds.size != N_CONTINUOUS:
        raise ValueError(
            f"norm_stats must hold {N_CONTINUOUS} continuous channels, "
            f"got means {means.shape}, stds {stds.shape}"
        )
    # A constant covariate has std 0; standardizing it by 1 keeps it finite
    # (the value stays zero) instead of producing NaNs.
    stds = np.where((stds > 0) & np.isfinite(stds), stds, 1.0)
    return means, stds


def save_norm_stats(stats, path):
    with open(path, "w") as fh:
        json.dump(stats, fh, indent=2)


# ---------------------------------------------------------------------------
# Joint validity mask, one-hot encoding, patch assembly
# ---------------------------------------------------------------------------
def joint_valid_mask(raw, nodata_by_name=None, inside=None):
    """True where all 8 layers hold valid land data (not nodata, not water).

    Rules from plan section 2.2 / 3.2:
      * land_cover: uint8, nodata 255; class 11 (open water) and any code
        outside the fixed 14-class list are invalid.
      * FctImp / canopy_cover: uint8, nodata 255.
      * the 5 continuous layers: finite and not -9999.0 (or src.nodata).
    """
    nodata_by_name = nodata_by_name or {}
    lc = np.asarray(raw[LAND_COVER_NAME])
    valid = np.isfinite(lc) if np.issubdtype(lc.dtype, np.floating) else np.ones(lc.shape, dtype=bool)
    lc_nodata = _clean_nodata(nodata_by_name.get(LAND_COVER_NAME))
    if lc_nodata is not None:
        valid &= lc != lc_nodata
    valid &= lc != OPEN_WATER_CODE
    valid &= lc != NODATA_UINT8
    valid &= np.isin(lc, NLCD_CLASSES)

    for name in ("FctImp", "canopy_cover"):
        arr = np.asarray(raw[name])
        nd = _clean_nodata(nodata_by_name.get(name))
        if nd is None:
            nd = NODATA_UINT8
        if np.issubdtype(arr.dtype, np.floating):
            valid &= np.isfinite(arr)
        valid &= arr != nd
        valid &= arr != NODATA_UINT8

    for name in CONTINUOUS_NAMES:
        arr = np.asarray(raw[name])
        nd = _clean_nodata(nodata_by_name.get(name))
        valid &= np.isfinite(arr)
        valid &= arr != NODATA_FLOAT
        if nd is not None:
            valid &= arr != nd

    if inside is not None:
        valid = valid & np.asarray(inside, dtype=bool)
    return np.asarray(valid, dtype=bool)


def assemble_patch(raw, valid, norm_stats, include_valid_channel=False):
    """Build the [21/22, H, W] float32 tensor from raw layer arrays.

    Continuous channels are z-scored with the training-chunk statistics and
    then zeroed wherever `valid` is false; the fixed 14-class NLCD one-hot is
    zeroed at invalid / non-listed / open-water pixels as well.  No nodata
    sentinel ever survives into the output.
    """
    valid = np.asarray(valid, dtype=bool)
    if valid.ndim != 2:
        raise ValueError(f"valid mask must be 2D, got shape {valid.shape}")
    height, width = valid.shape
    means, stds = norm_stats_arrays(norm_stats)

    patches = np.zeros((N_CHANNELS, height, width), dtype=np.float32)
    for index, name in enumerate(CONTINUOUS_NAMES):
        arr = np.asarray(raw[name]).astype(np.float32, copy=False)
        z = (arr - np.float32(means[index])) / np.float32(stds[index])
        patches[index] = np.where(valid, z, np.float32(0.0))

    lc = np.asarray(raw[LAND_COVER_NAME])
    offset = N_CONTINUOUS
    for class_index, code in enumerate(NLCD_CLASSES):
        patches[offset + class_index] = (
            (lc == code) & valid
        ).astype(np.float32)

    if include_valid_channel:
        patches = np.concatenate(
            [patches, valid.astype(np.float32)[None, :, :]], axis=0
        )
    return np.ascontiguousarray(patches, dtype=np.float32)


def valid_crop_offsets(valid_mask, patch_size=PATCH_SIZE,
                       min_fraction=MIN_VALID_FRACTION):
    """Every top-left (row, col) of a patch_size square with enough valid pixels.

    The 2D prefix sum makes the check vectorized over all offsets in one tile.
    """
    height, width = valid_mask.shape
    if height < patch_size or width < patch_size:
        return np.empty((0, 2), dtype=np.int64)
    integral = np.zeros((height + 1, width + 1), dtype=np.int32)
    integral[1:, 1:] = np.cumsum(
        np.cumsum(valid_mask.astype(np.int32), axis=0), axis=1
    )
    sums = (
        integral[patch_size:, patch_size:]
        - integral[:-patch_size, patch_size:]
        - integral[patch_size:, :-patch_size]
        + integral[:-patch_size, :-patch_size]
    )
    threshold = min_fraction * patch_size * patch_size
    rows, cols = np.nonzero(sums >= threshold - 1e-9)
    return np.ascontiguousarray(np.column_stack([rows, cols]).astype(np.int64))


def read_raw_window(srcs, window):
    """Read one band from each open source for a rasterio Window."""
    return {name: src.read(1, window=window) for name, src in srcs.items()}


def read_padded_window(srcs, col_off, row_off, patch_size=PATCH_SIZE,
                       nodata_by_name=None):
    """Read a patch_size square at (col_off, row_off), padding outside the grid.

    Padded pixels get the layer's nodata sentinel and are invalid, so the patch
    tensor stays finite while the validity mask says which pixels exist.
    """
    names = list(srcs.keys())
    if not names:
        raise ValueError("no source rasters")
    template = srcs[names[0]]
    full_width, full_height = template.width, template.height
    col_off, row_off = int(col_off), int(row_off)
    c0 = max(0, col_off)
    r0 = max(0, row_off)
    c1 = min(full_width, col_off + patch_size)
    r1 = min(full_height, row_off + patch_size)

    raw = {}
    for name, src in srcs.items():
        dtype = np.dtype(src.dtypes[0])
        fill = NODATA_FLOAT if np.issubdtype(dtype, np.floating) else NODATA_UINT8
        arr = np.full((patch_size, patch_size), fill, dtype=dtype)
        if c1 > c0 and r1 > r0:
            sub = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0))
            arr[r0 - row_off:r1 - row_off, c0 - col_off:c1 - col_off] = sub
        raw[name] = arr

    inside = np.zeros((patch_size, patch_size), dtype=bool)
    if c1 > c0 and r1 > r0:
        inside[r0 - row_off:r1 - row_off, c0 - col_off:c1 - col_off] = True
    valid = joint_valid_mask(raw, nodata_by_name, inside=inside)
    return raw, valid


# ---------------------------------------------------------------------------
# Super-tile index and training-chunk statistics
# ---------------------------------------------------------------------------
def build_supertile_index(handoff, chunk_ids=None, tile_size=SUPER_TILE,
                          patch_size=PATCH_SIZE, progress=True):
    """Index candidate super-tiles containing valid land from land_cover.

    Super-tiles are aligned to each chunk's own origin and clipped to the chunk
    so a tile assigned to one chunk never straddles an interior seam.  The
    returned table has chunk_id, col_off, row_off, width_px and height_px.
    """
    chunks = handoff["chunks"]
    src_path = handoff["layer_paths"][LAND_COVER_NAME]
    lc_nodata = _clean_nodata(
        handoff["nodata_by_name"].get(LAND_COVER_NAME)
    )
    if lc_nodata is None:
        lc_nodata = NODATA_UINT8

    rows = []
    started = time.perf_counter()
    with rio.open(src_path) as src:
        for chunk in chunks.itertuples():
            chunk_id = int(chunk.chunk_id)
            if chunk_ids is not None and chunk_id not in set(int(c) for c in chunk_ids):
                continue
            col_start = int(chunk.col_off)
            row_start = int(chunk.row_off)
            col_end = min(col_start + int(chunk.width_px), src.width)
            row_end = min(row_start + int(chunk.height_px), src.height)
            chunk_tiles = 0
            for row_off in range(row_start, row_end, tile_size):
                tile_h = min(tile_size, row_end - row_off)
                if tile_h < patch_size:
                    continue
                for col_off in range(col_start, col_end, tile_size):
                    tile_w = min(tile_size, col_end - col_off)
                    if tile_w < patch_size:
                        continue
                    lc = src.read(
                        1, window=Window(col_off, row_off, tile_w, tile_h)
                    )
                    valid = (
                        (lc != OPEN_WATER_CODE)
                        & (lc != lc_nodata)
                        & np.isin(lc, NLCD_CLASSES)
                    )
                    if valid.any():
                        rows.append((chunk_id, col_off, row_off, tile_w, tile_h))
                        chunk_tiles += 1
            if progress:
                print(
                    f"  chunk {chunk_id}: {chunk_tiles:,} candidate super-tiles "
                    f"({time.perf_counter() - started:.1f}s elapsed)",
                    flush=True,
                )

    columns = ["chunk_id", "col_off", "row_off", "width_px", "height_px"]
    index = pd.DataFrame(rows, columns=columns)
    if index.empty:
        raise ValueError("no candidate super-tiles with valid land were found")
    for column in columns:
        index[column] = index[column].astype(np.int64)
    if progress:
        print(
            f"supertile index: {len(index):,} tiles across "
            f"{index['chunk_id'].nunique()} chunks "
            f"({time.perf_counter() - started:.1f}s)",
            flush=True,
        )
    return index


def save_supertile_index(index, path):
    index.to_csv(path, index=False)


def load_supertile_index(path):
    index = pd.read_csv(path)
    for column in ("chunk_id", "col_off", "row_off", "width_px", "height_px"):
        if column in index.columns:
            index[column] = index[column].astype(np.int64)
    return index


def fit_norm_stats(handoff, index, train_chunk_ids=None,
                   validation_chunk_ids=(), n_samples=200_000, seed=0,
                   tiles_per_chunk=16, cap_factor=2.0, progress=True):
    """Fit mean/std of channels 0..6 on valid land pixels in train chunks only.

    A deterministic set of up to `tiles_per_chunk` random super-tiles is read
    per training chunk, valid pixels are randomly capped per tile so the draw
    is stratified across the landscape, and then downsampled to the requested
    per-chunk target.  No pixel from any chunk outside `train_chunk_ids` is
    ever read here.
    """
    chunks_available = sorted(int(c) for c in index["chunk_id"].unique())
    if train_chunk_ids is None:
        train_chunk_ids = chunks_available
    train_chunk_ids = sorted(int(c) for c in train_chunk_ids)
    if not train_chunk_ids:
        raise ValueError("train_chunk_ids is empty")
    unknown = set(train_chunk_ids) - set(chunks_available)
    if unknown:
        raise ValueError(f"training chunk ids not in supertile index: {sorted(unknown)}")
    missing_validation = set(int(c) for c in validation_chunk_ids) - set(chunks_available)
    if missing_validation:
        raise ValueError(
            f"validation chunk ids not in supertile index: {sorted(missing_validation)}"
        )

    rng = np.random.default_rng(seed)
    target_per_chunk = int(np.ceil(n_samples / len(train_chunk_ids)))
    per_chunk_samples = []
    samples_by_chunk = {}

    paths = [handoff["layer_paths"][name] for name in CONTINUOUS_NAMES]
    paths.append(handoff["layer_paths"][LAND_COVER_NAME])
    layer_order = CONTINUOUS_NAMES + [LAND_COVER_NAME]
    nodata_by_name = handoff["nodata_by_name"]

    started = time.perf_counter()
    with ExitStack() as stack:
        srcs = {
            name: stack.enter_context(rio.open(path))
            for name, path in zip(layer_order, paths)
        }
        for chunk_id in train_chunk_ids:
            tiles = index[index["chunk_id"] == chunk_id].reset_index(drop=True)
            if tiles.empty:
                raise ValueError(f"training chunk {chunk_id} has no super-tiles")
            n_tiles = len(tiles)
            n_draw = min(n_tiles, max(1, int(tiles_per_chunk)))
            cap = max(1, int(np.ceil(cap_factor * target_per_chunk / n_draw)))
            order = rng.permutation(n_tiles)
            pool = []
            pool_count = 0
            tiles_read = 0
            for position in order:
                if pool_count >= cap_factor * target_per_chunk and tiles_read >= n_draw:
                    break
                if tiles_read >= n_draw and pool_count >= target_per_chunk:
                    break
                tile = tiles.iloc[int(position)]
                window = Window(
                    int(tile["col_off"]), int(tile["row_off"]),
                    int(tile["width_px"]), int(tile["height_px"]),
                )
                raw = {
                    name: src.read(1, window=window)
                    for name, src in srcs.items()
                }
                valid = joint_valid_mask(raw, nodata_by_name)
                if not valid.any():
                    continue
                values = np.column_stack([
                    raw[name][valid].astype(np.float32)
                    for name in CONTINUOUS_NAMES
                ])
                if values.shape[0] > cap:
                    chosen = rng.choice(values.shape[0], size=cap, replace=False)
                    values = values[chosen]
                pool.append(values)
                pool_count += values.shape[0]
                tiles_read += 1

            if not pool:
                raise ValueError(
                    f"no valid land pixels found in training chunk {chunk_id}"
                )
            pool = np.concatenate(pool, axis=0)
            if pool.shape[0] > target_per_chunk:
                chosen = rng.choice(
                    pool.shape[0], size=target_per_chunk, replace=False
                )
                samples = pool[chosen]
            else:
                samples = pool
            per_chunk_samples.append(samples)
            samples_by_chunk[str(chunk_id)] = int(samples.shape[0])
            if progress:
                print(
                    f"  chunk {chunk_id}: {samples.shape[0]:,} valid pixels "
                    f"from {tiles_read} tiles "
                    f"({time.perf_counter() - started:.1f}s elapsed)",
                    flush=True,
                )

    all_samples = np.concatenate(per_chunk_samples, axis=0)
    means = all_samples.mean(axis=0, dtype=np.float64)
    stds = all_samples.std(axis=0, dtype=np.float64)
    safe_stds = np.where((stds > 0) & np.isfinite(stds), stds, 1.0)

    stats = {
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source_notebook": "SSL_data_prep.ipynb",
        "continuous_covariates": list(CONTINUOUS_NAMES),
        "land_cover_classes": [int(c) for c in NLCD_CLASSES],
        "nlcd_classes": [int(c) for c in NLCD_CLASSES],
        "class_list": [int(c) for c in NLCD_CLASSES],
        "train_chunk_ids": [int(c) for c in train_chunk_ids],
        "chunk_ids": [int(c) for c in train_chunk_ids],
        "validation_chunk_ids": [int(c) for c in validation_chunk_ids],
        "mean": [float(v) for v in means],
        "std": [float(v) for v in safe_stds],
        "means": [float(v) for v in means],
        "stds": [float(v) for v in safe_stds],
        "mean_by_name": {
            name: float(means[i]) for i, name in enumerate(CONTINUOUS_NAMES)
        },
        "std_by_name": {
            name: float(safe_stds[i]) for i, name in enumerate(CONTINUOUS_NAMES)
        },
        "n_samples": int(all_samples.shape[0]),
        "samples_by_chunk": samples_by_chunk,
        "seed": int(seed),
    }
    if progress:
        print(f"norm stats: {stats['n_samples']:,} valid pixels, "
              f"train chunks {stats['train_chunk_ids']}", flush=True)
    return stats


# ---------------------------------------------------------------------------
# Pretraining dataset / sampler / DataLoader
# ---------------------------------------------------------------------------
class PretrainPatchDataset(Dataset):
    """Streaming 64x64 patches from indexed 512x512 super-tiles.

    Each super-tile is read once into worker RAM and 4-8 random 64x64 crops
    are drawn from it before moving on.  Crops with less than 90% valid pixels
    are never returned (a tile with none is skipped to the next usable tile in
    the same chunk).
    """

    def __init__(self, index, layer_paths, nodata_by_name, norm_stats,
                 chunk_ids=None, include_valid_channel=False,
                 crops_per_tile=(CROPS_PER_TILE_MIN, CROPS_PER_TILE_MAX),
                 seed=0, min_valid_fraction=MIN_VALID_FRACTION,
                 patch_size=PATCH_SIZE):
        if isinstance(index, (str, os.PathLike)):
            index = load_supertile_index(index)
        if not isinstance(index, pd.DataFrame):
            raise TypeError("index must be a supertile DataFrame or CSV path")
        index = index.copy()
        for column in ("chunk_id", "col_off", "row_off"):
            if column not in index.columns:
                raise ValueError(f"supertile index is missing column {column}")
        if chunk_ids is not None:
            wanted = set(int(c) for c in chunk_ids)
            index = index[index["chunk_id"].astype(int).isin(wanted)]
        index = index.reset_index(drop=True)
        if index.empty:
            raise ValueError("no super-tiles selected for the requested chunks")
        if "width_px" not in index.columns:
            index["width_px"] = SUPER_TILE
        if "height_px" not in index.columns:
            index["height_px"] = SUPER_TILE

        if isinstance(norm_stats, (str, os.PathLike)):
            norm_stats = load_norm_stats(norm_stats)
        self.layer_paths = dict(layer_paths)
        self.nodata_by_name = dict(nodata_by_name or {})
        self.norm_stats = norm_stats
        self.include_valid_channel = bool(include_valid_channel)
        self.patch_size = int(patch_size)
        self.min_valid_fraction = float(min_valid_fraction)
        self.seed = int(seed)

        self.tile_chunk_id = index["chunk_id"].astype(np.int64).to_numpy()
        self.tile_col_off = index["col_off"].astype(np.int64).to_numpy()
        self.tile_row_off = index["row_off"].astype(np.int64).to_numpy()
        self.tile_width = index["width_px"].astype(np.int64).to_numpy()
        self.tile_height = index["height_px"].astype(np.int64).to_numpy()

        low, high = int(crops_per_tile[0]), int(crops_per_tile[1])
        if low < 1 or high < low:
            raise ValueError("crops_per_tile must be (low, high) with 1 <= low <= high")
        rng = np.random.default_rng(self.seed)
        self.crops_per_tile = rng.integers(low, high + 1, size=len(index))
        self._tile_starts = np.concatenate(
            [[0], np.cumsum(self.crops_per_tile, dtype=np.int64)]
        )
        self._sample_tile = np.repeat(
            np.arange(len(index), dtype=np.int64), self.crops_per_tile
        )

        self._chunk_to_tiles = {}
        for tile_index, chunk_id in enumerate(self.tile_chunk_id):
            self._chunk_to_tiles.setdefault(int(chunk_id), []).append(tile_index)
        self.chunk_ids_present = sorted(self._chunk_to_tiles)

        self._srcs = None
        self._pid = None
        self._rng = np.random.default_rng(self.seed + 0x5EED)
        self._cache_tile = None
        self._cache = None
        # Tile lookup per chunk for the no-valid-crop fallback.
        self._chunk_tiles_array = {
            cid: np.asarray(tiles, dtype=np.int64)
            for cid, tiles in self._chunk_to_tiles.items()
        }

    # -- worker-local resources ------------------------------------------------
    def _ensure_worker_state(self):
        pid = os.getpid()
        if self._pid == pid and self._srcs is not None:
            return
        self._close_sources()
        self._srcs = {
            name: rio.open(path) for name, path in self.layer_paths.items()
        }
        self._pid = pid
        # Different workers get different crop draws.
        self._rng = np.random.default_rng(
            (self.seed + 0x5EED) ^ (pid * 2654435761 & 0xFFFFFFFF)
        )
        self._cache_tile = None
        self._cache = None

    def _close_sources(self):
        if self._srcs:
            for src in self._srcs.values():
                try:
                    src.close()
                except Exception:
                    pass
        self._srcs = None

    def close(self):
        self._close_sources()

    def __del__(self):
        try:
            self._close_sources()
        except Exception:
            pass

    def _load_tile(self, tile_index):
        if self._cache_tile == tile_index and self._cache is not None:
            return self._cache
        self._ensure_worker_state()
        col_off = int(self.tile_col_off[tile_index])
        row_off = int(self.tile_row_off[tile_index])
        width = int(self.tile_width[tile_index])
        height = int(self.tile_height[tile_index])
        template = next(iter(self._srcs.values()))
        width = min(width, template.width - col_off)
        height = min(height, template.height - row_off)
        if width < self.patch_size or height < self.patch_size:
            cache = {
                "raw": None, "valid": None,
                "candidates": np.empty((0, 2), dtype=np.int64),
                "width": width, "height": height,
                "chunk_id": int(self.tile_chunk_id[tile_index]),
                "col_off": col_off, "row_off": row_off,
            }
            self._cache_tile = tile_index
            self._cache = cache
            return cache

        window = Window(col_off, row_off, width, height)
        raw = read_raw_window(self._srcs, window)
        valid = joint_valid_mask(raw, self.nodata_by_name)
        candidates = valid_crop_offsets(
            valid,
            patch_size=self.patch_size,
            min_fraction=self.min_valid_fraction,
        )
        cache = {
            "raw": raw,
            "valid": valid,
            "candidates": candidates,
            "width": width,
            "height": height,
            "chunk_id": int(self.tile_chunk_id[tile_index]),
            "col_off": col_off,
            "row_off": row_off,
        }
        self._cache_tile = tile_index
        self._cache = cache
        return cache

    def _usable_tile(self, start_tile):
        """Return (tile_index, cache) with at least one valid crop, else raise."""
        chunk_id = int(self.tile_chunk_id[start_tile])
        tiles = self._chunk_tiles_array[chunk_id]
        start_pos = int(np.where(tiles == start_tile)[0][0])
        for step in range(len(tiles)):
            trial_tile = int(tiles[(start_pos + step) % len(tiles)])
            cache = self._load_tile(trial_tile)
            if cache["candidates"].shape[0] > 0:
                return trial_tile, cache
        raise RuntimeError(
            f"chunk {chunk_id} has no super-tile with a >= "
            f"{self.min_valid_fraction:.0%} valid 64x64 crop"
        )

    # -- indexing helpers for the chunk-balanced sampler -----------------------
    def __len__(self):
        return int(self._sample_tile.shape[0])

    def tile_sample_indices(self, tile_index):
        start = int(self._tile_starts[tile_index])
        stop = int(self._tile_starts[tile_index + 1])
        return np.arange(start, stop, dtype=np.int64)

    def __getitem__(self, sample_index):
        if sample_index < 0 or sample_index >= len(self):
            raise IndexError(sample_index)
        tile_index = int(self._sample_tile[int(sample_index)])
        tile_index, cache = self._usable_tile(tile_index)
        candidates = cache["candidates"]
        choice = int(self._rng.integers(candidates.shape[0]))
        crop_r, crop_c = (int(v) for v in candidates[choice])

        raw_crop = {}
        for name, arr in cache["raw"].items():
            raw_crop[name] = arr[
                crop_r:crop_r + self.patch_size,
                crop_c:crop_c + self.patch_size,
            ]
        valid_crop = cache["valid"][
            crop_r:crop_r + self.patch_size,
            crop_c:crop_c + self.patch_size,
        ]
        patches = assemble_patch(
            raw_crop, valid_crop, self.norm_stats,
            include_valid_channel=self.include_valid_channel,
        )
        col_off = cache["col_off"] + crop_c
        row_off = cache["row_off"] + crop_r
        return {
            "patches": torch.from_numpy(patches),
            "valid_mask": torch.from_numpy(valid_crop.astype(bool))[None, :, :],
            "chunk_id": torch.tensor(cache["chunk_id"], dtype=torch.int64),
            "col_off": torch.tensor(col_off, dtype=torch.int64),
            "row_off": torch.tensor(row_off, dtype=torch.int64),
        }


class ChunkBalancedTileSampler(Sampler):
    """Shuffle tiles across training chunks, interleaving distant chunks.

    Tiles are shuffled within each chunk and then yielded round-robin across
    chunks (with a fresh chunk order every round), so a batch mixes landscapes
    across the whole 3x2 grid instead of streaming down one strip.  Crops from
    the same super-tile stay adjacent so the dataset's tile cache is reused.
    """

    def __init__(self, dataset, shuffle=True, seed=0):
        self.dataset = dataset
        self.shuffle = bool(shuffle)
        self.seed = int(seed)
        self._epoch = 0

    def __len__(self):
        return len(self.dataset)

    def __iter__(self):
        rng = np.random.default_rng(self.seed + self._epoch)
        self._epoch += 1
        queues = []
        for chunk_id in self.dataset.chunk_ids_present:
            tiles = list(self.dataset._chunk_to_tiles[chunk_id])
            if self.shuffle:
                rng.shuffle(tiles)
            groups = [self.dataset.tile_sample_indices(int(t)) for t in tiles]
            if not self.shuffle:
                # Keep supplied order for testing, but still interleave chunks.
                pass
            queues.append(groups)

        active = [i for i, queue in enumerate(queues) if queue]
        while active:
            order = rng.permutation(active) if self.shuffle else list(active)
            next_active = []
            for queue_index in order:
                groups = queues[int(queue_index)]
                if not groups:
                    continue
                group = groups.pop(0)
                for sample_index in group:
                    yield int(sample_index)
                if groups:
                    next_active.append(int(queue_index))
            active = sorted(set(next_active))


def make_pretrain_dataloader(index, layer_paths, nodata_by_name, norm_stats,
                             chunk_ids=None, batch_size=256, num_workers=0,
                             include_valid_channel=False, seed=0,
                             shuffle=True, pin_memory=False,
                             persistent_workers=None, **dataset_kwargs):
    dataset = PretrainPatchDataset(
        index=index,
        layer_paths=layer_paths,
        nodata_by_name=nodata_by_name,
        norm_stats=norm_stats,
        chunk_ids=chunk_ids,
        include_valid_channel=include_valid_channel,
        seed=seed,
        **dataset_kwargs,
    )
    sampler = ChunkBalancedTileSampler(dataset, shuffle=shuffle, seed=seed)
    if persistent_workers is None:
        persistent_workers = bool(num_workers)
    return DataLoader(
        dataset,
        batch_size=int(batch_size),
        sampler=sampler,
        num_workers=int(num_workers),
        pin_memory=bool(pin_memory),
        persistent_workers=bool(persistent_workers) and int(num_workers) > 0,
    )


# ---------------------------------------------------------------------------
# Point-centered Phase 2 loader
# ---------------------------------------------------------------------------
def assign_chunk_ids_to_points(xs, ys, chunks):
    """Assign every point to its manifest chunk; -1 outside the chunk grid.

    Uses the same half-open rectangle rule as MaxEnt_data_prep.ipynb so a point
    on a shared edge falls in exactly one chunk.
    """
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    chunk_ids = np.full(len(xs), -1, dtype=np.int64)
    for chunk in chunks.itertuples():
        mask = (
            (xs >= float(chunk.left)) & (xs < float(chunk.right))
            & (ys > float(chunk.bottom)) & (ys <= float(chunk.top))
        )
        chunk_ids[mask] = int(chunk.chunk_id)
    return chunk_ids


def load_point_tables(handoff):
    """Read presences_chunked.gpkg and target_group_locations.gpkg.

    Presences keep their prep-assigned chunk_id; target-group locations are
    unique pond-breeding records and get their chunk_id from chunks.csv.  The
    duplicated background_chunked.gpkg is deliberately not read.
    """
    manifest = handoff["manifest"]
    prep_dir = handoff["prep_dir"]
    crs = handoff["crs"]

    presences_path = os.path.join(prep_dir, manifest["points"]["presences"])
    target_path = os.path.join(
        prep_dir, manifest["background"]["locations_file"]
    )
    presences = gpd.read_file(presences_path)
    target_group = gpd.read_file(target_path)
    for label, table in (("presences", presences), ("target_group", target_group)):
        if table.crs is None:
            raise ValueError(f"{label} has no CRS")
        if str(table.crs) != str(crs):
            raise ValueError(f"{label} CRS {table.crs} does not match manifest {crs}")

    if "chunk_id" not in presences.columns:
        presences = presences.copy()
        presences["chunk_id"] = assign_chunk_ids_to_points(
            presences.geometry.x.to_numpy(),
            presences.geometry.y.to_numpy(),
            handoff["chunks"],
        )
    else:
        presences = presences.copy()
        presences["chunk_id"] = presences["chunk_id"].astype(np.int64)

    target_group = target_group.copy()
    target_group["chunk_id"] = assign_chunk_ids_to_points(
        target_group.geometry.x.to_numpy(),
        target_group.geometry.y.to_numpy(),
        handoff["chunks"],
    )
    return {"presences": presences, "target_group": target_group}


def sample_valid_at_points(layer_paths, nodata_by_name, xs, ys):
    """Joint validity mask sampled at point coordinates."""
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    n_points = len(xs)
    raw = {}
    inside = None
    with ExitStack() as stack:
        for name, path in layer_paths.items():
            src = stack.enter_context(rio.open(path))
            if inside is None:
                bounds = src.bounds
                inside = (
                    (xs >= bounds.left) & (xs < bounds.right)
                    & (ys > bounds.bottom) & (ys <= bounds.top)
                )
            dtype = np.dtype(src.dtypes[0])
            fill = NODATA_FLOAT if np.issubdtype(dtype, np.floating) else NODATA_UINT8
            values = np.full(n_points, fill, dtype=dtype)
            idx = np.flatnonzero(inside)
            if idx.size:
                samples = np.array(
                    [sample[0] for sample in src.sample(zip(xs[idx], ys[idx]))],
                    dtype=dtype,
                )
                values[idx] = samples
            raw[name] = values
    return joint_valid_mask(raw, nodata_by_name, inside=inside)


class PointPatchDataset(Dataset):
    """Point-centered 64x64 patches for presences or target-group background.

    The point lies in pixel (32, 32) of the 64x64 patch; the center 2x2 token
    block is rows/cols 3:5.  Patches near shorelines may have low overall
    validity, but the center 30 m pixel must be valid when
    `require_center_valid=True` (points that fail are excluded up front).
    """

    def __init__(self, points, layer_paths, nodata_by_name, norm_stats,
                 is_presence, include_valid_channel=False,
                 require_center_valid=True, patch_size=PATCH_SIZE):
        if not isinstance(points, gpd.GeoDataFrame):
            raise TypeError("points must be a GeoDataFrame")
        if "chunk_id" not in points.columns:
            raise ValueError("points need a chunk_id column (assign it from chunks.csv)")
        if isinstance(norm_stats, (str, os.PathLike)):
            norm_stats = load_norm_stats(norm_stats)
        self.layer_paths = dict(layer_paths)
        self.nodata_by_name = dict(nodata_by_name or {})
        self.norm_stats = norm_stats
        self.include_valid_channel = bool(include_valid_channel)
        self.patch_size = int(patch_size)
        self.patch_half = self.patch_size // 2

        table = points.reset_index(drop=True)
        self.n_input = len(table)
        xs = table.geometry.x.to_numpy(dtype=np.float64)
        ys = table.geometry.y.to_numpy(dtype=np.float64)
        chunk_ids = table["chunk_id"].to_numpy(dtype=np.int64)
        keep = chunk_ids >= 0
        if require_center_valid:
            center_ok = sample_valid_at_points(
                self.layer_paths, self.nodata_by_name, xs, ys
            )
            keep &= center_ok
        self.n_dropped_chunk = int(np.count_nonzero(~(chunk_ids >= 0)))
        self.n_kept = int(keep.sum())
        self.n_dropped_center = int(self.n_input - self.n_dropped_chunk - self.n_kept)
        if self.n_kept == 0:
            raise ValueError("no point has a valid center pixel in the selected tables")

        self.xs = xs[keep]
        self.ys = ys[keep]
        self.chunk_ids = chunk_ids[keep]
        self.is_presence = np.full(self.n_kept, int(is_presence), dtype=np.int64)

        self._srcs = None
        self._pid = None
        self._transform = None
        self._width = None
        self._height = None

    def _ensure_worker_state(self):
        pid = os.getpid()
        if self._pid == pid and self._srcs is not None:
            return
        self._close_sources()
        self._srcs = {
            name: rio.open(path) for name, path in self.layer_paths.items()
        }
        template = next(iter(self._srcs.values()))
        self._transform = template.transform
        self._width = template.width
        self._height = template.height
        self._pid = pid

    def _close_sources(self):
        if self._srcs:
            for src in self._srcs.values():
                try:
                    src.close()
                except Exception:
                    pass
        self._srcs = None

    def close(self):
        self._close_sources()

    def __del__(self):
        try:
            self._close_sources()
        except Exception:
            pass

    def __len__(self):
        return int(self.n_kept)

    def __getitem__(self, index):
        if index < 0 or index >= len(self):
            raise IndexError(index)
        self._ensure_worker_state()
        x = float(self.xs[index])
        y = float(self.ys[index])
        row, col = rio.transform.rowcol(self._transform, x, y)
        row, col = int(row), int(col)
        col_off = col - self.patch_half
        row_off = row - self.patch_half
        raw, valid = read_padded_window(
            self._srcs, col_off, row_off, self.patch_size,
            nodata_by_name=self.nodata_by_name,
        )
        patches = assemble_patch(
            raw, valid, self.norm_stats,
            include_valid_channel=self.include_valid_channel,
        )
        center_r = row - row_off
        center_c = col - col_off
        center_valid = bool(valid[center_r, center_c])
        return {
            "patches": torch.from_numpy(patches),
            "valid_mask": torch.from_numpy(valid.astype(bool))[None, :, :],
            "chunk_id": torch.tensor(int(self.chunk_ids[index]), dtype=torch.int64),
            "col_off": torch.tensor(int(col_off), dtype=torch.int64),
            "row_off": torch.tensor(int(row_off), dtype=torch.int64),
            "x": torch.tensor(x, dtype=torch.float64),
            "y": torch.tensor(y, dtype=torch.float64),
            "is_presence": torch.tensor(int(self.is_presence[index]), dtype=torch.int64),
            "center_valid": torch.tensor(center_valid, dtype=torch.bool),
        }


def make_point_dataloader(points, layer_paths, nodata_by_name, norm_stats,
                          is_presence, batch_size=64, num_workers=0,
                          include_valid_channel=False, require_center_valid=True,
                          shuffle=False, pin_memory=False, **dataset_kwargs):
    dataset = PointPatchDataset(
        points=points,
        layer_paths=layer_paths,
        nodata_by_name=nodata_by_name,
        norm_stats=norm_stats,
        is_presence=is_presence,
        include_valid_channel=include_valid_channel,
        require_center_valid=require_center_valid,
        **dataset_kwargs,
    )
    persistent_workers = bool(num_workers) and not shuffle
    return DataLoader(
        dataset,
        batch_size=int(batch_size),
        shuffle=bool(shuffle),
        num_workers=int(num_workers),
        pin_memory=bool(pin_memory),
        persistent_workers=persistent_workers,
    )


# ---------------------------------------------------------------------------
# Exact reuse of MaxEnt.ipynb evaluation helpers (cell 4)
# ---------------------------------------------------------------------------
def raster_profile(width, height, transform, crs, nodata=NODATA, dtype="float32"):
    """A GeoTIFF profile fit for a 2-billion-pixel output.

    Tiled and deflated so the writer streams, BigTIFF when the size demands it.
    """
    predictor = 3 if np.issubdtype(np.dtype(dtype), np.floating) else 2
    return {
        "driver": "GTiff", "dtype": dtype, "nodata": nodata, "count": 1,
        "width": int(width), "height": int(height), "crs": crs,
        "transform": transform, "tiled": True,
        "blockxsize": 512, "blockysize": 512,
        "compress": "deflate", "predictor": predictor, "bigtiff": "if_safer",
    }


def chunk_transform(chunk, grid_transform):
    """The transform of a chunk's own raster, i.e. its corner of the full grid."""
    window = Window(
        int(chunk.col_off), int(chunk.row_off),
        int(chunk.width_px), int(chunk.height_px),
    )
    return window_transform(window, grid_transform)


def chunk_faces(chunk, chunks, tol=1.0):
    """Which sides of a chunk touch another chunk, i.e. are a train/test seam."""
    faces = set()
    for other in chunks.itertuples():
        if other.chunk_id == chunk.chunk_id:
            continue
        if abs(other.right - chunk.left) < tol:
            faces.add("left")
        if abs(other.left - chunk.right) < tol:
            faces.add("right")
        if abs(other.bottom - chunk.top) < tol:
            faces.add("top")
        if abs(other.top - chunk.bottom) < tol:
            faces.add("bottom")
    return faces


def seam_buffer_mask(xs, ys, chunk, chunks, buffer_m=BUFFER_M):
    """True for points inside the band along a chunk's interior seams."""
    faces = chunk_faces(chunk, chunks)
    mask = np.zeros(len(xs), dtype=bool)
    if "left" in faces:
        mask |= (xs - chunk.left) < buffer_m
    if "right" in faces:
        mask |= (chunk.right - xs) < buffer_m
    if "top" in faces:
        mask |= (chunk.top - ys) < buffer_m
    if "bottom" in faces:
        mask |= (ys - chunk.bottom) < buffer_m
    return mask


def boyce_index(presence_pred, background_pred,
                window_fraction=BOYCE_WINDOW, n_steps=BOYCE_STEPS):
    """Continuous Boyce index: does suitability track where presences cluster?"""
    presence_pred = np.asarray(presence_pred, dtype="float64")
    background_pred = np.asarray(background_pred, dtype="float64")
    if presence_pred.size == 0 or background_pred.size == 0:
        return np.nan

    low = float(min(presence_pred.min(), background_pred.min()))
    high = float(max(presence_pred.max(), background_pred.max()))
    width = window_fraction * float(np.ptp(background_pred))
    if width <= 0:
        return np.nan

    ratios, positions = [], []
    for start in np.linspace(low, high - width, n_steps + 1):
        stop = start + width
        in_presence = np.count_nonzero(
            (presence_pred >= start) & (presence_pred <= stop)
        )
        in_background = np.count_nonzero(
            (background_pred >= start) & (background_pred <= stop)
        )
        if in_background == 0:
            continue
        ratios.append((in_presence / presence_pred.size)
                      / (in_background / background_pred.size))
        positions.append(start)
    if len(ratios) < 3:
        return np.nan

    ratios = np.asarray(ratios)
    positions = np.asarray(positions)
    unique = np.r_[True, ratios[1:] != ratios[:-1]]
    if unique.sum() < 3:
        return np.nan
    return float(spearmanr(ratios[unique], positions[unique]).correlation)


def stitch_chunk_rasters(dst_path, chunks, chunk_raster_paths,
                         grid_width, grid_height, grid_transform, crs,
                         nodata=NODATA, dtype="float32"):
    """Stitch chunk-sized fold rasters into one full-grid GeoTIFF.

    `chunk_raster_paths` may be a directory containing chunk_{k:02d}.tif or a
    mapping {chunk_id: path}.
    """
    if isinstance(chunk_raster_paths, (str, os.PathLike)):
        folder = str(chunk_raster_paths)

        def path_for(chunk_id):
            return os.path.join(folder, f"chunk_{int(chunk_id):02d}.tif")
    else:
        def path_for(chunk_id):
            return str(chunk_raster_paths[int(chunk_id)])

    profile = raster_profile(
        grid_width, grid_height, grid_transform, crs,
        nodata=nodata, dtype=dtype,
    )
    with rio.open(dst_path, "w", **profile) as dst:
        for chunk in chunks.itertuples():
            k = int(chunk.chunk_id)
            col_off, row_off = int(chunk.col_off), int(chunk.row_off)
            with rio.open(path_for(k)) as src:
                if (src.width, src.height) != (int(chunk.width_px), int(chunk.height_px)):
                    raise ValueError(f"fold raster for chunk {k} is not chunk-sized")
                for _, window in src.block_windows(1):
                    dst.write(
                        src.read(1, window=window), 1,
                        window=Window(
                            int(window.col_off) + col_off,
                            int(window.row_off) + row_off,
                            int(window.width), int(window.height),
                        ),
                    )


# ---------------------------------------------------------------------------
# Sliding-window suitability GeoTIFF writer
# ---------------------------------------------------------------------------
def _scores_to_blocks(scores, batch_size, patch_size=PATCH_SIZE):
    """Normalize predictor output to float32 [B, patch_size, patch_size].

    Accepted shapes: [B], [B,1], [B,8,8], [B,64], [B,1,8,8], [B,64,64],
    [B,1,64,64].  Token grids are upsampled by repeating each token to its
    8x8 pixel block (240 m x 240 m).
    """
    if hasattr(scores, "detach"):
        scores = scores.detach().cpu().numpy()
    arr = np.asarray(scores, dtype=np.float32)
    if arr.ndim == 4 and arr.shape[0] == batch_size and arr.shape[1] == 1:
        arr = arr[:, 0]
    if arr.ndim == 3 and arr.shape[0] == batch_size and arr.shape[1] == 1 and arr.shape[2] == 1:
        arr = arr[:, 0, 0]
    if arr.ndim == 1:
        if arr.shape[0] != batch_size:
            raise ValueError(f"predictor returned {arr.shape}, expected batch {batch_size}")
        return np.broadcast_to(
            arr[:, None, None], (batch_size, patch_size, patch_size)
        ).astype(np.float32).copy()
    if arr.ndim == 2:
        if arr.shape[0] != batch_size:
            raise ValueError(f"predictor returned {arr.shape}, expected batch {batch_size}")
        if arr.shape[1] == 1:
            return np.broadcast_to(
                arr[:, 0, None, None], (batch_size, patch_size, patch_size)
            ).astype(np.float32).copy()
        if arr.shape[1] == TOKEN_STRIDE * TOKEN_STRIDE:
            arr = arr.reshape(batch_size, TOKEN_STRIDE, TOKEN_STRIDE)
        elif arr.shape[1] == patch_size * patch_size:
            arr = arr.reshape(batch_size, patch_size, patch_size)
        else:
            raise ValueError(f"cannot interpret predictor output shape {arr.shape}")
    if arr.ndim != 3 or arr.shape[0] != batch_size:
        raise ValueError(f"cannot interpret predictor output shape {arr.shape}")
    if arr.shape[1:] == (TOKEN_STRIDE, TOKEN_STRIDE):
        factor = patch_size // TOKEN_STRIDE
        return np.repeat(np.repeat(arr, factor, axis=1), factor, axis=2).astype(np.float32)
    if arr.shape[1:] == (patch_size, patch_size):
        return arr.astype(np.float32)
    raise ValueError(f"cannot interpret predictor output shape {arr.shape}")


def _window_origins(extent, stride):
    if extent <= PATCH_SIZE:
        return [0]
    last = int(np.ceil((extent - PATCH_SIZE) / stride)) * stride
    return list(range(0, last + 1, stride))


def _run_predictor(predict_fn, patch_list, device=None):
    tensor = torch.from_numpy(np.stack(patch_list, axis=0))
    if device is not None:
        tensor = tensor.to(device)
    with torch.no_grad():
        scores = predict_fn(tensor)
    return _scores_to_blocks(scores, len(patch_list), PATCH_SIZE)


def _open_all(layer_paths):
    stack = ExitStack()
    srcs = {
        name: stack.enter_context(rio.open(path))
        for name, path in layer_paths.items()
    }
    return stack, srcs


def write_suitability_geotiff(
    path, width, height, transform, crs, predict_fn,
    layer_paths, nodata_by_name, norm_stats,
    include_valid_channel=False, stride=PATCH_SIZE, batch_size=128,
    device=None, nodata=NODATA, dtype="float32",
    col_origin=0, row_origin=0, progress_every=0,
):
    """Predict a suitability GeoTIFF in streaming windows.

    The output uses MaxEnt.ipynb's exact raster_profile.  `predict_fn` takes a
    torch float32 tensor [B, C, 64, 64] and returns one of the shapes accepted
    by `_scores_to_blocks`.  With stride=64 windows are non-overlapping and
    each 8x8 token prediction fills its 240 m block; token-aligned smaller
    strides (multiples of 8) overlap windows and average their predictions.
    Output pixels whose input validity mask is false are written as nodata.

    `col_origin` / `row_origin` let a chunk-sized output read from its own
    corner of the full-grid covariates; use 0,0 for the full grid.
    """
    width, height = int(width), int(height)
    col_origin, row_origin = int(col_origin), int(row_origin)
    if stride <= 0 or stride > PATCH_SIZE or (
        stride != PATCH_SIZE and stride % TOKEN_STRIDE != 0
    ):
        raise ValueError(
            f"stride must be {PATCH_SIZE} or a positive multiple of "
            f"{TOKEN_STRIDE} up to {PATCH_SIZE}, got {stride}"
        )

    if isinstance(norm_stats, (str, os.PathLike)):
        norm_stats = load_norm_stats(norm_stats)
    profile = raster_profile(
        width, height, transform, crs, nodata=nodata, dtype=dtype
    )
    started = time.perf_counter()
    stack, srcs = _open_all(layer_paths)
    try:
        with rio.open(path, "w", **profile) as dst:
            if stride == PATCH_SIZE:
                _write_nonoverlapping(
                    dst, width, height, srcs, nodata_by_name, norm_stats,
                    predict_fn, include_valid_channel, batch_size, device,
                    nodata, col_origin, row_origin, progress_every,
                )
            else:
                _write_overlapping(
                    dst, width, height, srcs, nodata_by_name, norm_stats,
                    predict_fn, include_valid_channel, batch_size, device,
                    nodata, stride, col_origin, row_origin, progress_every,
                )
    finally:
        stack.close()
    if progress_every:
        print(
            f"wrote {path} ({width:,} x {height:,} px) in "
            f"{time.perf_counter() - started:.1f}s",
            flush=True,
        )
    return path


def _strip_raw(srcs, col_origin, row_origin, width, height):
    """Read a full-width strip of all layers, padded with nodata sentinels."""
    raw = {}
    for name, src in srcs.items():
        dtype = np.dtype(src.dtypes[0])
        fill = NODATA_FLOAT if np.issubdtype(dtype, np.floating) else NODATA_UINT8
        arr = np.full((height, width), fill, dtype=dtype)
        c0 = max(0, col_origin)
        r0 = max(0, row_origin)
        c1 = min(src.width, col_origin + width)
        r1 = min(src.height, row_origin + height)
        if c1 > c0 and r1 > r0:
            arr[
                r0 - row_origin:r1 - row_origin,
                c0 - col_origin:c1 - col_origin,
            ] = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0))
        raw[name] = arr
    return raw


def _write_nonoverlapping(dst, width, height, srcs, nodata_by_name, norm_stats,
                          predict_fn, include_valid_channel, batch_size,
                          device, nodata, col_origin, row_origin,
                          progress_every):
    col_origins = _window_origins(width, PATCH_SIZE)
    for y0 in range(0, height, PATCH_SIZE):
        band_h = min(PATCH_SIZE, height - y0)
        strip = _strip_raw(
            srcs, col_origin, row_origin + y0, width, band_h
        )
        band_pred = np.full((band_h, width), nodata, dtype=np.float32)
        batch_patches, batch_items = [], []

        def flush():
            if not batch_items:
                return
            blocks = _run_predictor(predict_fn, batch_patches, device)
            for block, (x0, w_sub, valid_sub) in zip(blocks, batch_items):
                block = np.where(np.isfinite(block), block, nodata)
                sub = block[:band_h, :w_sub]
                mask = valid_sub[:band_h, :w_sub]
                out = band_pred[:, x0:x0 + w_sub]
                out[mask] = sub[mask]
            batch_patches.clear()
            batch_items.clear()

        for x0 in col_origins:
            w_sub = min(PATCH_SIZE, width - x0)
            raw_window = {}
            for name, strip_arr in strip.items():
                dtype = np.dtype(strip_arr.dtype)
                fill = NODATA_FLOAT if np.issubdtype(dtype, np.floating) else NODATA_UINT8
                window_arr = np.full(
                    (PATCH_SIZE, PATCH_SIZE), fill, dtype=dtype
                )
                window_arr[:band_h, :w_sub] = strip_arr[:band_h, x0:x0 + w_sub]
                raw_window[name] = window_arr
            inside = np.zeros((PATCH_SIZE, PATCH_SIZE), dtype=bool)
            inside[:band_h, :w_sub] = True
            valid = joint_valid_mask(raw_window, nodata_by_name, inside=inside)
            patches = assemble_patch(
                raw_window, valid, norm_stats,
                include_valid_channel=include_valid_channel,
            )
            batch_patches.append(patches)
            batch_items.append((x0, w_sub, valid))
            if len(batch_patches) >= batch_size:
                flush()
        flush()
        dst.write(band_pred.astype(dtype_for_profile(dst)), 1, window=Window(0, y0, width, band_h))
        if progress_every and ((y0 // PATCH_SIZE) % progress_every == 0):
            print(f"  rows {y0:,}/{height:,}", flush=True)


def dtype_for_profile(dst):
    return np.dtype(dst.dtypes[0])


def _write_overlapping(dst, width, height, srcs, nodata_by_name, norm_stats,
                       predict_fn, include_valid_channel, batch_size,
                       device, nodata, stride, col_origin, row_origin,
                       progress_every):
    col_origins = _window_origins(width, stride)
    row_origins = _window_origins(height, stride)
    out_dtype = dtype_for_profile(dst)
    for y0 in range(0, height, PATCH_SIZE):
        band_h = min(PATCH_SIZE, height - y0)
        band_end = y0 + band_h
        sum_band = np.zeros((band_h, width), dtype=np.float64)
        count_band = np.zeros((band_h, width), dtype=np.float32)
        batch_patches, batch_items = [], []

        def flush():
            if not batch_items:
                return
            blocks = _run_predictor(predict_fn, batch_patches, device)
            for block, (wx, wy, valid_window) in zip(blocks, batch_items):
                oy0 = max(y0, wy)
                oy1 = min(band_end, wy + PATCH_SIZE)
                ox0 = max(0, wx)
                ox1 = min(width, wx + PATCH_SIZE)
                if oy1 <= oy0 or ox1 <= ox0:
                    continue
                block_rows = slice(oy0 - wy, oy1 - wy)
                block_cols = slice(ox0 - wx, ox1 - wx)
                valid_sub = valid_window[block_rows, block_cols]
                block_sub = block[block_rows, block_cols]
                block_sub = np.where(np.isfinite(block_sub), block_sub, 0.0)
                dst_slice = (
                    slice(oy0 - y0, oy1 - y0),
                    slice(ox0, ox1),
                )
                sum_band[dst_slice] += np.where(valid_sub, block_sub, 0.0)
                count_band[dst_slice] += valid_sub.astype(np.float32)
            batch_patches.clear()
            batch_items.clear()

        active_rows = [
            wy for wy in row_origins
            if wy < band_end and wy + PATCH_SIZE > y0
        ]
        for wy in active_rows:
            for wx in col_origins:
                raw, valid = read_padded_window(
                    srcs, col_origin + wx, row_origin + wy,
                    PATCH_SIZE, nodata_by_name=nodata_by_name,
                )
                patches = assemble_patch(
                    raw, valid, norm_stats,
                    include_valid_channel=include_valid_channel,
                )
                batch_patches.append(patches)
                batch_items.append((wx, wy, valid))
                if len(batch_patches) >= batch_size:
                    flush()
        flush()
        band = np.full((band_h, width), nodata, dtype=np.float32)
        seen = count_band > 0
        band[seen] = (sum_band[seen] / count_band[seen]).astype(np.float32)
        dst.write(band.astype(out_dtype), 1, window=Window(0, y0, width, band_h))
        if progress_every and ((y0 // PATCH_SIZE) % progress_every == 0):
            print(f"  rows {y0:,}/{height:,}", flush=True)
