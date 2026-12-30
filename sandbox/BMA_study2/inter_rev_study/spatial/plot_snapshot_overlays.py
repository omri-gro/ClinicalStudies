import os
import io
import json
from typing import Dict, Optional, Tuple
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from PIL import Image
from shapely.geometry import box
from shapely.affinity import affine_transform
from google.cloud import storage

try:
    import yaml
except ImportError:
    yaml = None

THUMBNAIL_PYRAMID_SCALE = 256.0


# ==========================================
# 1. Rigid Alignment Utilities (Target = Snapshot Scan)
# ==========================================
def get_rigid_transform(src_row, target_row) -> Tuple[np.ndarray, np.ndarray]:
    """
    Computes 2D rigid transform (R, t) mapping src_row -> target_row coordinates (in mm).
    Works for ANY target_row in the Barcode group (even if target_row was not originally
    marked `is_reference=True` in suggested_landmarks.csv).
    """
    if pd.isna(src_row.p1_x) or pd.isna(target_row.p1_x):
        return np.eye(2), np.zeros(2)

    p1_src = np.array([float(src_row.p1_x), float(src_row.p1_y)])
    p1_tgt = np.array([float(target_row.p1_x), float(target_row.p1_y)])

    has_p2 = (
        pd.notna(src_row.p2_x) and pd.notna(src_row.p2_y)
        and pd.notna(target_row.p2_x) and pd.notna(target_row.p2_y)
    )
    if has_p2:
        v_src = np.array([float(src_row.p2_x), float(src_row.p2_y)]) - p1_src
        v_tgt = np.array([float(target_row.p2_x), float(target_row.p2_y)]) - p1_tgt
        if np.linalg.norm(v_src) > 1e-6 and np.linalg.norm(v_tgt) > 1e-6:
            angle = float(np.arctan2(v_tgt[1], v_tgt[0]) - np.arctan2(v_src[1], v_src[0]))
        else:
            angle = 0.0
    else:
        angle = 0.0

    c, s = np.cos(angle), np.sin(angle)
    R = np.array([[c, -s], [s, c]])
    t = p1_tgt - R @ p1_src
    return R, t


def detect_thumbnail_scale(
    thumb_img: Image.Image,
    bounding_rect: Optional[dict],
    default_scale: float = THUMBNAIL_PYRAMID_SCALE,
) -> float:
    """
    Verifies the downsampling factor between full-resolution pyramid pixels and
    `scan_thumbnail.jpg` (standard value = 256 = 2^8). If `bounding_rect` is present
    in `meta.yml`, checks whether another power-of-2 pyramid level (e.g., 128 or 512)
    better matches the non-white tissue rectangle in the thumbnail.
    """
    if not isinstance(bounding_rect, dict) or "width" not in bounding_rect:
        return default_scale

    arr = np.asarray(thumb_img)
    if arr.ndim == 3:
        non_white = np.any(arr[:, :, :3] < 245, axis=2)
    else:
        non_white = arr < 245

    col_frac = np.mean(non_white, axis=0)
    row_frac = np.mean(non_white, axis=1)
    valid_cols = np.where(col_frac > 0.15)[0]
    valid_rows = np.where(row_frac > 0.15)[0]
    if len(valid_cols) < 10 or len(valid_rows) < 10:
        return default_scale

    obs_w = float(valid_cols.max() - valid_cols.min() + 1)
    obs_h = float(valid_rows.max() - valid_rows.min() + 1)
    est_scale = 0.5 * (bounding_rect["width"] / obs_w + bounding_rect["height"] / obs_h)

    candidates = [64.0, 128.0, 256.0, 512.0, 1024.0]
    nearest_pow2 = min(candidates, key=lambda s: abs(s - est_scale))
    if abs(nearest_pow2 - est_scale) / nearest_pow2 <= 0.08:
        return nearest_pow2
    return default_scale


# ==========================================
# 2. Serving Bucket Snapshot Loader
# ==========================================
def parse_meta_content(text: str) -> dict:
    """Parses meta.yml (formatted as JSON or YAML)."""
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        if yaml is not None:
            return yaml.safe_load(text)
        raise


def fetch_first_available_snapshot(
    bucket: Optional[storage.Bucket],
    prefix_root: str,
    group_scans_df: pd.DataFrame,
    local_serving_dir: Optional[str] = None,
) -> Optional[dict]:
    """
    Iterates through the scans of one Barcode in order and returns the first scan
    that has `scan_thumbnail.jpg` (and optional `meta.yml`) in:
      gs://<bucket>/<prefix_root>/<scan_id>/scan_thumbnail.jpg
    """
    prefix_root = prefix_root.strip("/")

    for row in group_scans_df.itertuples(index=False):
        scan_id = str(row.scan_id).strip()
        reviewer = str(row.Reviewer).strip()

        # 1. Optional local directory override for testing
        if local_serving_dir:
            local_thumb = os.path.join(local_serving_dir, scan_id, "scan_thumbnail.jpg")
            local_meta = os.path.join(local_serving_dir, scan_id, "meta.yml")
            if os.path.exists(local_thumb):
                img = Image.open(local_thumb).convert("RGB")
                meta = {}
                if os.path.exists(local_meta):
                    with open(local_meta, "r") as f_meta:
                        meta = parse_meta_content(f_meta.read())
                return {
                    "scan_id": scan_id,
                    "reviewer_id": reviewer,
                    "image": img,
                    "meta": meta,
                }

        # 2. GCS lookup in scopio_serving_scans_prod_eur/webroot/union/<scan_id>/
        if bucket is not None:
            thumb_blob = bucket.blob(f"{prefix_root}/{scan_id}/scan_thumbnail.jpg")
            if thumb_blob.exists():
                img_bytes = thumb_blob.download_as_bytes()
                img = Image.open(io.BytesIO(img_bytes)).convert("RGB")

                meta = {}
                meta_blob = bucket.blob(f"{prefix_root}/{scan_id}/meta.yml")
                if meta_blob.exists():
                    meta = parse_meta_content(meta_blob.download_as_text())

                print(f"  Found snapshot on scan_id={scan_id} (Reviewer {reviewer})")
                return {
                    "scan_id": scan_id,
                    "reviewer_id": reviewer,
                    "image": img,
                    "meta": meta,
                }

    return None


# ==========================================
# 3. Side-by-Side Snapshot Overlay Plotting
# ==========================================
def plot_snapshot_overlays_for_barcode(
    barcode: str,
    snapshot_info: dict,
    landmarks_grp: pd.DataFrame,
    particles_grp: pd.DataFrame,
    regions_grp: pd.DataFrame,
    slides_grp: pd.DataFrame,
    out_dir: str,
    crop_to_smear: bool = True,
):
    """
    Creates a side-by-side figure on the chosen scan_thumbnail.jpg:
      - Left panel: Aligned particle bounding boxes from ALL scans in the Barcode group.
      - Right panel: Aligned chosen analysis areas (ROIs) from ALL scans in the Barcode group.
    """
    os.makedirs(out_dir, exist_ok=True)

    target_scan_id = snapshot_info["scan_id"]
    target_rev = snapshot_info["reviewer_id"]
    thumb_img = snapshot_info["image"]
    meta = snapshot_info["meta"] or {}

    # Resolve um_per_pixel for the snapshot scan (prefer meta.yml, fallback to slides.csv)
    um_per_pixel = meta.get("hr_um_per_pixel")
    if not um_per_pixel and len(slides_grp) > 0:
        match_sl = slides_grp[slides_grp["scan_id"].astype(str) == target_scan_id]
        if len(match_sl) > 0:
            um_per_pixel = float(match_sl.iloc[0]["um_per_pixel"])
    um_per_pixel = float(um_per_pixel or 0.2016)

    pyramid_scale = detect_thumbnail_scale(thumb_img, meta.get("bounding_rect"))
    mm_to_thumb_px = 1000.0 / (um_per_pixel * pyramid_scale)

    W_img, H_img = thumb_img.size
    thumb_extent_mm = [0.0, W_img / mm_to_thumb_px, H_img / mm_to_thumb_px, 0.0]

    # Build rigid transforms mapping EVERY scan in this Barcode group -> target_scan_id's mm frame
    target_lm_rows = landmarks_grp[landmarks_grp["scan_id"].astype(str) == target_scan_id]
    if len(target_lm_rows) == 0:
        raise ValueError(f"Snapshot scan_id={target_scan_id} not found in landmarks CSV for Barcode={barcode}.")
    target_lm = target_lm_rows.iloc[0]

    scan_to_shapely_mat: Dict[str, list] = {}
    for row in landmarks_grp.itertuples(index=False):
        R, t = get_rigid_transform(row, target_lm)
        scan_to_shapely_mat[str(row.scan_id)] = [R[0, 0], R[0, 1], R[1, 0], R[1, 1], t[0], t[1]]

    rev_colors = {"A": "#1f77b4", "B": "#d62728", "C": "#2ca02c", "D": "#9467bd"}
    fallback_palette = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e"]

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 9.5))
    ax_part, ax_roi = axes

    for ax in axes:
        ax.imshow(thumb_img, extent=thumb_extent_mm, aspect="equal")
        br = meta.get("bounding_rect")
        if isinstance(br, dict) and "x" in br:
            px_to_mm = um_per_pixel / 1000.0
            ax.add_patch(patches.Rectangle(
                (br["x"] * px_to_mm, br["y"] * px_to_mm),
                br["width"] * px_to_mm,
                br["height"] * px_to_mm,
                fill=False, edgecolor="#333333", linestyle="--", linewidth=0.9, alpha=0.7,
                label="Scanned Area (bounding_rect)",
            ))

    # --- Left Panel: Aligned Particles from All Scans ---
    if len(particles_grp) > 0:
        for idx_r, (rev_id, p_sub) in enumerate(particles_grp.groupby("reviewer_id", sort=True)):
            col = rev_colors.get(str(rev_id), fallback_palette[idx_r % len(fallback_palette)])
            for idx_p, p in enumerate(p_sub.itertuples(index=False)):
                mat = scan_to_shapely_mat.get(str(p.scan_id), [1, 0, 0, 1, 0, 0])
                poly_mm = affine_transform(box(float(p.x_min), float(p.y_min), float(p.x_max), float(p.y_max)), mat)
                xs, ys = poly_mm.exterior.xy
                ax_part.plot(
                    xs, ys, color=col, linewidth=1.7, alpha=0.9,
                    label=f"Rev {rev_id} ({len(p_sub)} particles)" if idx_p == 0 else None,
                )
                ax_part.fill(xs, ys, facecolor=col, alpha=0.10)

    ax_part.set_title(
        f"Aligned Particles Overlay (All Scans)\nBackground: Rev {target_rev} ({target_scan_id[:8]}...)",
        fontsize=10.5, weight="bold",
    )
    ax_part.set_xlabel("X (mm)")
    ax_part.set_ylabel("Y (mm)")
    ax_part.legend(loc="upper right", fontsize=8.5, framealpha=0.9)

    # --- Right Panel: Aligned Chosen Analysis Areas (ROIs) from All Scans ---
    if len(regions_grp) > 0:
        for idx_r, (rev_id, r_sub) in enumerate(regions_grp.groupby("reviewer_id", sort=True)):
            col = rev_colors.get(str(rev_id), fallback_palette[idx_r % len(fallback_palette)])
            for idx_reg, r in enumerate(r_sub.itertuples(index=False)):
                mat = scan_to_shapely_mat.get(str(r.scan_id), [1, 0, 0, 1, 0, 0])
                poly_mm = affine_transform(box(float(r.x_min), float(r.y_min), float(r.x_max), float(r.y_max)), mat)
                xs, ys = poly_mm.exterior.xy
                is_dss = bool(getattr(r, "is_dss_suggested", True))
                ls = "-" if is_dss else ":"
                ax_roi.fill(xs, ys, facecolor=col, alpha=0.22)
                ax_roi.plot(
                    xs, ys, color=col, linewidth=1.9, linestyle=ls, alpha=0.95,
                    label=f"Rev {rev_id} ({len(r_sub)} ROIs)" if idx_reg == 0 else None,
                )

    ax_roi.set_title(
        "Aligned Chosen Analysis Areas (All Scans)\nSolid = DSS Suggested | Dotted = User Added",
        fontsize=10.5, weight="bold",
    )
    ax_roi.set_xlabel("X (mm)")
    ax_roi.legend(loc="upper right", fontsize=8.5, framealpha=0.9)

    # Crop white canvas margins around the scanned smear (+1.5 mm padding)
    if crop_to_smear and isinstance(meta.get("bounding_rect"), dict):
        br = meta["bounding_rect"]
        px_to_mm = um_per_pixel / 1000.0
        pad_mm = 1.5
        x0 = max(0.0, br["x"] * px_to_mm - pad_mm)
        x1 = min(thumb_extent_mm[1], (br["x"] + br["width"]) * px_to_mm + pad_mm)
        y0 = max(0.0, br["y"] * px_to_mm - pad_mm)
        y1 = min(thumb_extent_mm[2], (br["y"] + br["height"]) * px_to_mm + pad_mm)
        for ax in axes:
            ax.set_xlim(x0, x1)
            ax.set_ylim(y1, y0)

    fig.suptitle(
        f"Barcode: {barcode} — Snapshot Verification of Particles & Analysis Regions",
        fontsize=12.5, weight="bold",
    )
    plt.tight_layout()
    out_path = os.path.join(out_dir, f"{barcode}_snapshot_overlay.png")
    plt.savefig(out_path, dpi=220)
    plt.close(fig)
    print(f"  Saved overlay -> {out_path}")


# ==========================================
# 4. Main Orchestration
# ==========================================
def run_snapshot_overlays(
    mapping_csv: str = "inter_rev_scans_mapping.csv",
    regions_csv: str = "regions.csv",
    particles_csv: str = "all_extracted_particles.csv",
    landmarks_csv: str = "suggested_landmarks.csv",
    slides_csv: str = "slides.csv",
    serving_bucket_name: str = "scopio_serving_scans_prod_eur",
    serving_prefix: str = "webroot/union",
    local_serving_dir: Optional[str] = None,
    out_dir: str = "snapshot_overlays",
    crop_to_smear: bool = True,
):
    mapping_df = pd.read_csv(mapping_csv).sort_values(["Barcode", "Reviewer"]).reset_index(drop=True)
    regions_df = pd.read_csv(regions_csv)
    particles_df = pd.read_csv(particles_csv) if os.path.exists(particles_csv) else pd.DataFrame()
    landmarks_df = pd.read_csv(landmarks_csv)
    slides_df = pd.read_csv(slides_csv) if os.path.exists(slides_csv) else pd.DataFrame()

    client = storage.Client() if local_serving_dir is None else None
    bucket = client.bucket(serving_bucket_name) if client is not None else None

    for barcode, map_grp in mapping_df.groupby("Barcode", sort=False):
        barcode_str = str(barcode).strip()
        print(f"\n=== Processing Barcode: {barcode_str} ===")

        snapshot_info = fetch_first_available_snapshot(
            bucket=bucket,
            prefix_root=serving_prefix,
            group_scans_df=map_grp,
            local_serving_dir=local_serving_dir,
        )
        if snapshot_info is None:
            print(
                f"  -> WARNING: No scan_thumbnail.jpg found in {serving_bucket_name}/{serving_prefix} "
                f"for any scan of {barcode_str}. Skipping."
            )
            continue

        lm_grp = landmarks_df[landmarks_df["sample_id"].astype(str) == barcode_str]
        part_grp = (
            particles_df[particles_df["sample_id"].astype(str) == barcode_str]
            if len(particles_df) > 0 else pd.DataFrame()
        )
        reg_grp = regions_df[regions_df["sample_id"].astype(str) == barcode_str]
        sl_grp = (
            slides_df[slides_df["sample_id"].astype(str) == barcode_str]
            if len(slides_df) > 0 else pd.DataFrame()
        )

        plot_snapshot_overlays_for_barcode(
            barcode=barcode_str,
            snapshot_info=snapshot_info,
            landmarks_grp=lm_grp,
            particles_grp=part_grp,
            regions_grp=reg_grp,
            slides_grp=sl_grp,
            out_dir=out_dir,
            crop_to_smear=crop_to_smear,
        )


if __name__ == "__main__":
    run_snapshot_overlays(
        mapping_csv="inter_rev_scans_mapping.csv",
        regions_csv="regions.csv",
        particles_csv="all_extracted_particles.csv",
        landmarks_csv="suggested_landmarks.csv",
        slides_csv="slides.csv",
        serving_bucket_name="scopio_serving_scans_prod_eur",
        serving_prefix="webroot/union",
        local_serving_dir=None,
        out_dir="spatial/snapshot_overlays",
        crop_to_smear=True,
    )
