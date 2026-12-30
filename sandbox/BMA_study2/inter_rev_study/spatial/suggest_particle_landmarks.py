import os
import io
import base64
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from PIL import Image
from shapely.geometry import box
from shapely.affinity import affine_transform
from scipy.ndimage import rotate as nd_rotate
from scipy.signal import fftconvolve
from scipy.optimize import linear_sum_assignment
from google.cloud import storage

# Reuse GCS/local file resolution from extract_mapped_regions.py
from extract_mapped_regions import resolve_scan_files, find_first_key


# ==========================================
# 1. Particle & Heatmap Extraction
# ==========================================
def extract_particles_and_heatmap(events: List[dict]) -> dict:
    """
    Extracts slide bounds (mm), particle bounding boxes (mm), and the optional
    low-resolution specimen density heatmap from an events list.
    """
    um_per_pixel = float(
        find_first_key(events, "hr_um_per_pixel")
        or find_first_key(events, "um_per_pixel")
        or 0.2016
    )
    px_to_mm = um_per_pixel / 1000.0

    pyr_roi = find_first_key(events, "scanned_roi_pyramid")
    stage_roi = find_first_key(events, "scanned_roi_stage") or find_first_key(events, "stage_scan_roi")

    if isinstance(pyr_roi, dict):
        sx_min_px, sx_max_px = pyr_roi["xs"], pyr_roi["xe"]
        sy_min_px, sy_max_px = pyr_roi["ys"], pyr_roi["ye"]
    else:
        b = find_first_key(events, "bounding_rect") or {"x": 0, "y": 0, "width": 50000, "height": 150000}
        sx_min_px, sy_min_px = b["x"], b["y"]
        sx_max_px, sy_max_px = b["x"] + b["width"], b["y"] + b["height"]

    slide_bounds_mm = (
        sx_min_px * px_to_mm,
        sx_max_px * px_to_mm,
        sy_min_px * px_to_mm,
        sy_max_px * px_to_mm,
    )

    particles_mm: List[dict] = []
    heatmap_data: Optional[dict] = None

    # Primary source: SPECIMEN_ANALYSIS_COMPLETED (already in pyramid pixel space)
    spec_ev = next((e for e in events if e.get("event_type") == "SPECIMEN_ANALYSIS_COMPLETED"), None)
    if spec_ev:
        payload = spec_ev.get("payload", {})
        for idx, p in enumerate(payload.get("particles", []), start=1):
            b = p.get("bounds")
            if not b:
                continue
            x1 = b["xleft"] * px_to_mm
            x2 = (b["xleft"] + b["width"]) * px_to_mm
            y1 = b["ytop"] * px_to_mm
            y2 = (b["ytop"] + b["height"]) * px_to_mm
            particles_mm.append({
                "p_idx": idx,
                "particle_id": p.get("particle_id", f"p_{idx}"),
                "x_min": min(x1, x2),
                "x_max": max(x1, x2),
                "y_min": min(y1, y2),
                "y_max": max(y1, y2),
                "cx": (x1 + x2) / 2.0,
                "cy": (y1 + y2) / 2.0,
                "w": abs(x2 - x1),
                "h": abs(y2 - y1),
                "area": abs((x2 - x1) * (y2 - y1)),
            })

        hm = payload.get("heatmap")
        if isinstance(hm, dict) and hm.get("mask") and hm.get("bounds"):
            b64_part = hm["mask"].split(",")[-1]
            arr = np.array(Image.open(io.BytesIO(base64.b64decode(b64_part))), dtype=np.float32)
            hb = hm["bounds"]
            scale = float(hm.get("scale", 256))
            heatmap_data = {
                "arr": arr,
                "x_min": hb["xleft"] * px_to_mm,
                "x_max": (hb["xleft"] + hb["width"]) * px_to_mm,
                "y_min": hb["ytop"] * px_to_mm,
                "y_max": (hb["ytop"] + hb["height"]) * px_to_mm,
                "pixel_size_mm": scale * px_to_mm,
            }

    # Fallback source: feature_detection_results in SCAN_STATUS_CHANGED (stage um -> pyramid mm)
    if not particles_mm and isinstance(stage_roi, dict):
        s_xe = stage_roi.get("xe") or stage_roi.get("x_end")
        s_ys = stage_roi.get("ys") or stage_roi.get("y_start")
        for e in reversed(events):
            try:
                raw_parts = (
                    e["payload"]["analysis"]["cv_params"]["feature_detection_results"]
                    ["analysis_data"]["region_data"]["particles"]
                )
                if isinstance(raw_parts, list) and raw_parts:
                    for idx, p in enumerate(raw_parts, start=1):
                        sb = p["bounds"]["stage"]
                        st_x_min, st_x_max = min(sb["x_start"], sb["x_end"]), max(sb["x_start"], sb["x_end"])
                        st_y_min, st_y_max = min(sb["y_start"], sb["y_end"]), max(sb["y_start"], sb["y_end"])
                        # Stage X runs opposite to pyramid X; stage units are micrometers
                        x1 = sx_min_px * px_to_mm + (s_xe - st_x_max) / 1000.0
                        x2 = sx_min_px * px_to_mm + (s_xe - st_x_min) / 1000.0
                        y1 = sy_min_px * px_to_mm + (st_y_min - s_ys) / 1000.0
                        y2 = sy_min_px * px_to_mm + (st_y_max - s_ys) / 1000.0
                        particles_mm.append({
                            "p_idx": idx,
                            "particle_id": p.get("particle_id", f"p_{idx}"),
                            "x_min": min(x1, x2),
                            "x_max": max(x1, x2),
                            "y_min": min(y1, y2),
                            "y_max": max(y1, y2),
                            "cx": (x1 + x2) / 2.0,
                            "cy": (y1 + y2) / 2.0,
                            "w": abs(x2 - x1),
                            "h": abs(y2 - y1),
                            "area": abs((x2 - x1) * (y2 - y1)),
                        })
                    break
            except (KeyError, TypeError):
                continue

    return {
        "um_per_pixel": um_per_pixel,
        "slide_bounds_mm": slide_bounds_mm,
        "particles_mm": particles_mm,
        "heatmap": heatmap_data,
    }


# ==========================================
# 2. Rigid Registration & Landmark Suggestion
# ==========================================
def rasterize_particles_grid(
    particles_mm: List[dict],
    slide_bounds_mm: Tuple[float, float, float, float],
    res_mm: float = 0.0516096,
) -> Tuple[Optional[np.ndarray], float, float]:
    """Rasterizes particle boxes onto a 2D binary grid (in mm) for FFT cross-correlation."""
    if not particles_mm:
        return None, 0.0, 0.0

    x0 = min(slide_bounds_mm[0], min(p["x_min"] for p in particles_mm)) - 0.5
    x1 = max(slide_bounds_mm[1], max(p["x_max"] for p in particles_mm)) + 0.5
    y0 = min(slide_bounds_mm[2], min(p["y_min"] for p in particles_mm)) - 0.5
    y1 = max(slide_bounds_mm[3], max(p["y_max"] for p in particles_mm)) + 0.5

    w = max(10, int(np.ceil((x1 - x0) / res_mm)))
    h = max(10, int(np.ceil((y1 - y0) / res_mm)))
    grid = np.zeros((h, w), dtype=np.float32)

    for p in particles_mm:
        c0 = max(0, int(np.floor((p["x_min"] - x0) / res_mm)))
        c1 = min(w, int(np.ceil((p["x_max"] - x0) / res_mm)))
        r0 = max(0, int(np.floor((p["y_min"] - y0) / res_mm)))
        r1 = min(h, int(np.ceil((p["y_max"] - y0) / res_mm)))
        grid[r0:r1, c0:c1] = 1.0

    return grid, x0, y0


def estimate_rigid_transform_2d(
    ref_scan: dict,
    src_scan: dict,
    angle_range_deg: Tuple[float, float] = (-3.0, 3.0),
    angle_step_deg: float = 0.25,
    res_mm: float = 0.0516096,
) -> Tuple[np.ndarray, np.ndarray, float, str]:
    """
    Estimates 2D rigid transform (R, t, angle_deg) mapping src -> ref coordinates (mm).
    Uses 2D FFT cross-correlation over binary particle masks, or falls back to the
    specimen density heatmap when <= 1 particle is detected.
    """
    ref_parts, src_parts = ref_scan["particles_mm"], src_scan["particles_mm"]
    ref_hm, src_hm = ref_scan["heatmap"], src_scan["heatmap"]

    use_heatmap = (
        ref_hm is not None
        and src_hm is not None
        and (len(ref_parts) <= 1 or len(src_parts) <= 1)
    )

    if use_heatmap:
        g_ref = np.maximum(0.0, ref_hm["arr"] - np.percentile(ref_hm["arr"], 60))
        g_src = np.maximum(0.0, src_hm["arr"] - np.percentile(src_hm["arr"], 60))
        x0_ref, y0_ref = ref_hm["x_min"], ref_hm["y_min"]
        x0_src, y0_src = src_hm["x_min"], src_hm["y_min"]
        step_mm = ref_hm["pixel_size_mm"]
        method = "heatmap_xcorr"
    else:
        step_mm = res_mm
        g_ref, x0_ref, y0_ref = rasterize_particles_grid(ref_parts, ref_scan["slide_bounds_mm"], step_mm)
        g_src, x0_src, y0_src = rasterize_particles_grid(src_parts, src_scan["slide_bounds_mm"], step_mm)
        method = "particle_mask_xcorr"

    if g_ref is None or g_src is None or g_ref.sum() == 0 or g_src.sum() == 0:
        return np.eye(2), np.zeros(2), 0.0, "identity_fallback"

    h_s, w_s = g_src.shape
    center_src_mm = np.array([x0_src + (w_s / 2.0) * step_mm, y0_src + (h_s / 2.0) * step_mm])

    best_score = -np.inf
    best_R = np.eye(2)
    best_t = np.zeros(2)
    best_angle = 0.0

    for ang_deg in np.arange(angle_range_deg[0], angle_range_deg[1] + 1e-6, angle_step_deg):
        rot_src = nd_rotate(g_src, angle=-ang_deg, reshape=True, order=1, mode="constant", cval=0.0)
        corr = fftconvolve(g_ref, rot_src[::-1, ::-1], mode="full")
        max_idx = np.unravel_index(np.argmax(corr), corr.shape)
        score = float(corr[max_idx])

        if score > best_score:
            best_score = score
            best_angle = float(ang_deg)

            h_rot, w_rot = rot_src.shape
            shift_r = max_idx[0] - (h_rot - 1)
            shift_c = max_idx[1] - (w_rot - 1)

            center_ref_mm = np.array([
                x0_ref + (shift_c + w_rot / 2.0) * step_mm,
                y0_ref + (shift_r + h_rot / 2.0) * step_mm,
            ])

            rad = np.deg2rad(best_angle)
            c, s = np.cos(rad), np.sin(rad)
            R = np.array([[c, -s], [s, c]])
            best_R = R
            best_t = center_ref_mm - R @ center_src_mm

    return best_R, best_t, best_angle, method


def match_particles_to_reference(
    ref_parts: List[dict],
    src_parts: List[dict],
    R: np.ndarray,
    t: np.ndarray,
    max_dist_mm: float = 2.5,
    min_iou: float = 0.05,
) -> Dict[int, dict]:
    """
    1-to-1 bipartite matching (Hungarian algorithm) between reference particles and
    rigid-aligned source particles. Returns {ref_idx: match_dict}.
    """
    if not ref_parts or not src_parts:
        return {}

    shapely_mat = [R[0, 0], R[0, 1], R[1, 0], R[1, 1], t[0], t[1]]
    ref_polys = [box(p["x_min"], p["y_min"], p["x_max"], p["y_max"]) for p in ref_parts]
    src_polys_aligned = [
        affine_transform(box(p["x_min"], p["y_min"], p["x_max"], p["y_max"]), shapely_mat)
        for p in src_parts
    ]

    cost = np.full((len(ref_parts), len(src_parts)), 1e6, dtype=np.float64)
    ious = np.zeros_like(cost)
    dists = np.zeros_like(cost)

    for i, rp in enumerate(ref_polys):
        rc = np.array([ref_parts[i]["cx"], ref_parts[i]["cy"]])
        for j, sp in enumerate(src_polys_aligned):
            sc = np.array([sp.centroid.x, sp.centroid.y])
            dist = float(np.linalg.norm(rc - sc))
            union_area = rp.union(sp).area
            iou = (rp.intersection(sp).area / union_area) if union_area > 0 else 0.0
            ious[i, j] = iou
            dists[i, j] = dist
            if iou >= min_iou or dist <= max_dist_mm:
                cost[i, j] = dist - 3.0 * iou

    row_ind, col_ind = linear_sum_assignment(cost)
    matches = {}
    for r_i, c_j in zip(row_ind, col_ind):
        if cost[r_i, c_j] < 1e5:
            matches[r_i] = {
                "ref_idx": r_i,
                "src_idx": c_j,
                "src_part": src_parts[c_j],
                "aligned_poly": src_polys_aligned[c_j],
                "iou": float(ious[r_i, c_j]),
                "residual_mm": float(dists[r_i, c_j]),
            }
    return matches


def suggest_group_landmarks(scans_group: List[dict]) -> Tuple[List[dict], dict]:
    """
    Given the scans for one Barcode (index 0 = reference scan), estimates pairwise
    rigid transforms, finds particles shared across ALL scans in the group, and selects
    the best widely-separated pair (P1, P2) for landmarks.csv.
    """
    ref_scan = scans_group[0]
    ref_parts = ref_scan["particles_mm"]

    transforms = {0: (np.eye(2), np.zeros(2), 0.0, "reference")}
    matches_by_scan = {
        0: {i: {"src_part": p, "iou": 1.0, "residual_mm": 0.0} for i, p in enumerate(ref_parts)}
    }

    for k in range(1, len(scans_group)):
        R, t, ang, method = estimate_rigid_transform_2d(ref_scan, scans_group[k])
        transforms[k] = (R, t, ang, method)
        matches_by_scan[k] = match_particles_to_reference(ref_parts, scans_group[k]["particles_mm"], R, t)

    # Reference particles matched across ALL scans in this barcode group
    common_ref_indices = [
        i for i in range(len(ref_parts))
        if all(i in matches_by_scan[k] for k in range(1, len(scans_group)))
    ]

    chosen_ref_indices: List[int] = []
    if len(common_ref_indices) == 1:
        chosen_ref_indices = [common_ref_indices[0]]
    elif len(common_ref_indices) >= 2:
        # Maximize (physical distance between P1 & P2) * (0.25 + mean cross-scan IoU)
        best_pair_score = -np.inf
        best_pair = (common_ref_indices[0], common_ref_indices[1])
        for idx_a in range(len(common_ref_indices)):
            for idx_b in range(idx_a + 1, len(common_ref_indices)):
                i, j = common_ref_indices[idx_a], common_ref_indices[idx_b]
                pi, pj = ref_parts[i], ref_parts[j]
                sep_mm = float(np.hypot(pi["cx"] - pj["cx"], pi["cy"] - pj["cy"]))
                mean_iou = float(np.mean([
                    0.5 * (matches_by_scan[k][i]["iou"] + matches_by_scan[k][j]["iou"])
                    for k in range(1, len(scans_group))
                ]))
                pair_score = sep_mm * (0.25 + mean_iou)
                if pair_score > best_pair_score:
                    best_pair_score = pair_score
                    best_pair = (i, j)
        chosen_ref_indices = list(best_pair)

    # Build landmark rows (compatible with landmarks.csv & align_regions.py)
    landmark_rows = []
    for k, sc in enumerate(scans_group):
        R, t, ang, method = transforms[k]
        R_inv = R.T
        t_inv = -R_inv @ t

        row = {
            "sample_id": sc["sample_id"],
            "scan_id": sc["scan_id"],
            "reviewer_id": sc["reviewer_id"],
            "PU": sc["PU"],
            "is_reference": (k == 0),
            "p1_x": np.nan,
            "p1_y": np.nan,
            "p2_x": np.nan,
            "p2_y": np.nan,
            "p1_particle_idx": None,
            "p2_particle_idx": None,
            "est_shift_x_mm": round(float(t[0]), 4),
            "est_shift_y_mm": round(float(t[1]), 4),
            "est_angle_deg": round(float(ang), 3),
            "mean_match_iou": np.nan,
            "alignment_source": "",
        }

        if len(chosen_ref_indices) >= 1:
            i1 = chosen_ref_indices[0]
            p1_part = matches_by_scan[k][i1]["src_part"]
            row["p1_x"] = round(float(p1_part["cx"]), 6)
            row["p1_y"] = round(float(p1_part["cy"]), 6)
            row["p1_particle_idx"] = p1_part["p_idx"]
            ious = [matches_by_scan[k][i1]["iou"]]

            if len(chosen_ref_indices) >= 2:
                i2 = chosen_ref_indices[1]
                p2_part = matches_by_scan[k][i2]["src_part"]
                row["p2_x"] = round(float(p2_part["cx"]), 6)
                row["p2_y"] = round(float(p2_part["cy"]), 6)
                row["p2_particle_idx"] = p2_part["p_idx"]
                ious.append(matches_by_scan[k][i2]["iou"])
                row["alignment_source"] = "2_matched_particles"
            else:
                row["alignment_source"] = "1_matched_particle"

            row["mean_match_iou"] = round(float(np.mean(ious)), 3)

        elif method != "identity_fallback":
            # Fallback: project two virtual anchor points from the global FFT transform
            bx0, bx1, by0, by1 = ref_scan["slide_bounds_mm"]
            anchor1_ref = np.array([(bx0 + bx1) / 2.0, by0 + 0.25 * (by1 - by0)])
            anchor2_ref = np.array([(bx0 + bx1) / 2.0, by0 + 0.75 * (by1 - by0)])
            a1_src = anchor1_ref if k == 0 else (R_inv @ anchor1_ref + t_inv)
            a2_src = anchor2_ref if k == 0 else (R_inv @ anchor2_ref + t_inv)
            row["p1_x"], row["p1_y"] = round(float(a1_src[0]), 6), round(float(a1_src[1]), 6)
            row["p2_x"], row["p2_y"] = round(float(a2_src[0]), 6), round(float(a2_src[1]), 6)
            row["alignment_source"] = f"virtual_from_{method}"

        else:
            row["alignment_source"] = "manual_needed"

        landmark_rows.append(row)

    debug_info = {
        "transforms": transforms,
        "matches_by_scan": matches_by_scan,
        "common_ref_indices": common_ref_indices,
        "chosen_ref_indices": chosen_ref_indices,
        "landmark_rows": landmark_rows,
    }
    return landmark_rows, debug_info


# ==========================================
# 3. Side-by-Side QC Visualization
# ==========================================
def plot_barcode_particle_maps(barcode: str, scans_group: List[dict], debug_info: dict, out_dir: str):
    """
    Generates (N_scans + 1) side-by-side panels:
      - Panels 1..N: Individual scan particle maps with #index labels & P1/P2 stars.
      - Final Panel: Overlay of all scans' particles transformed into the reference frame.
    """
    os.makedirs(out_dir, exist_ok=True)
    n_scans = len(scans_group)
    fig, axes = plt.subplots(1, n_scans + 1, figsize=(4.2 * (n_scans + 1), 8.5), squeeze=False)
    axes = axes[0]

    chosen_refs = debug_info["chosen_ref_indices"]
    common_refs = set(debug_info["common_ref_indices"])
    matches_by_scan = debug_info["matches_by_scan"]
    landmark_rows = debug_info["landmark_rows"]
    transforms = debug_info["transforms"]
    scan_colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]

    all_x = [b for sc in scans_group for b in sc["slide_bounds_mm"][:2]]
    all_y = [b for sc in scans_group for b in sc["slide_bounds_mm"][2:]]
    pad = 1.0
    x_lim = (min(all_x) - pad, max(all_x) + pad)
    y_lim = (max(all_y) + pad, min(all_y) - pad)  # Top of slide at top of plot

    for k, sc in enumerate(scans_group):
        ax = axes[k]
        sx0, sx1, sy0, sy1 = sc["slide_bounds_mm"]

        hm = sc["heatmap"]
        if hm is not None:
            ax.imshow(
                hm["arr"],
                extent=[hm["x_min"], hm["x_max"], hm["y_max"], hm["y_min"]],
                cmap="Greys",
                alpha=0.30,
                aspect="equal",
            )

        ax.add_patch(patches.Rectangle(
            (sx0, sy0), sx1 - sx0, sy1 - sy0,
            fill=False, edgecolor="black", linestyle="--", linewidth=1.0
        ))

        src_to_ref = {m["src_part"]["p_idx"]: ref_i for ref_i, m in matches_by_scan[k].items()}

        for p in sc["particles_mm"]:
            ref_i = src_to_ref.get(p["p_idx"])
            is_chosen = ref_i in chosen_refs
            is_common = ref_i in common_refs

            edge_c = "#d62728" if is_chosen else ("#1f77b4" if is_common else "#888888")
            face_c = "#ff9896" if is_chosen else ("#aec7e8" if is_common else "#dddddd")
            lw = 2.0 if is_chosen else 1.2

            ax.add_patch(patches.Rectangle(
                (p["x_min"], p["y_min"]), p["w"], p["h"],
                facecolor=face_c, edgecolor=edge_c, alpha=0.55, linewidth=lw
            ))
            ax.text(
                p["cx"], p["cy"], f"#{p['p_idx']}",
                fontsize=7.5, ha="center", va="center", color="#111111", weight="bold"
            )

        lm = landmark_rows[k]
        if pd.notna(lm["p1_x"]):
            ax.scatter([lm["p1_x"]], [lm["p1_y"]], c="#d62728", marker="*", s=160, zorder=6)
            ax.annotate("P1", (lm["p1_x"], lm["p1_y"]), xytext=(5, -5), textcoords="offset points",
                        color="#d62728", weight="bold", fontsize=9)
        if pd.notna(lm["p2_x"]):
            ax.scatter([lm["p2_x"]], [lm["p2_y"]], c="#ff7f0e", marker="^", s=110, zorder=6)
            ax.annotate("P2", (lm["p2_x"], lm["p2_y"]), xytext=(5, 5), textcoords="offset points",
                        color="#d95f02", weight="bold", fontsize=9)

        role = (
            "REFERENCE"
            if k == 0
            else f"dx={lm['est_shift_x_mm']:+.2f}, dy={lm['est_shift_y_mm']:+.2f}mm, {lm['est_angle_deg']:+.2f}°"
        )
        ax.set_title(f"Rev {sc['reviewer_id']} ({sc['PU']})\n{sc['scan_id'][:8]}... [{role}]", fontsize=9.5)
        ax.set_xlim(*x_lim)
        ax.set_ylim(*y_lim)
        ax.set_aspect("equal")
        ax.set_xlabel("X (mm)")
        if k == 0:
            ax.set_ylabel("Y (mm)")
        ax.grid(True, linestyle=":", alpha=0.4)

    # Final Panel: Post-Alignment Verification Overlay
    ax_ov = axes[-1]
    ref_sx0, ref_sx1, ref_sy0, ref_sy1 = scans_group[0]["slide_bounds_mm"]
    ax_ov.add_patch(patches.Rectangle(
        (ref_sx0, ref_sy0), ref_sx1 - ref_sx0, ref_sy1 - ref_sy0,
        fill=False, edgecolor="black", linestyle="--", linewidth=1.0
    ))

    for k, sc in enumerate(scans_group):
        R, t, _, _ = transforms[k]
        shapely_mat = [R[0, 0], R[0, 1], R[1, 0], R[1, 1], t[0], t[1]]
        col = scan_colors[k % len(scan_colors)]

        for idx_p, p in enumerate(sc["particles_mm"]):
            poly = affine_transform(box(p["x_min"], p["y_min"], p["x_max"], p["y_max"]), shapely_mat)
            xs, ys = poly.exterior.xy
            ax_ov.plot(
                xs, ys, color=col, linewidth=1.6, alpha=0.85,
                label=f"Rev {sc['reviewer_id']}" if idx_p == 0 else None
            )

    ax_ov.set_title("Post-Alignment Overlay\n(All Scans Transformed to Ref)", fontsize=9.5)
    ax_ov.set_xlim(*x_lim)
    ax_ov.set_ylim(*y_lim)
    ax_ov.set_aspect("equal")
    ax_ov.set_xlabel("X (mm)")
    ax_ov.grid(True, linestyle=":", alpha=0.4)
    ax_ov.legend(loc="upper right", fontsize=8)

    fig.suptitle(f"Barcode: {barcode} — Particle Maps & Suggested Landmarks", fontsize=12, weight="bold")
    plt.tight_layout()
    out_path = os.path.join(out_dir, f"{barcode}_particle_alignment.png")
    plt.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"  Saved QC map -> {out_path}")


# ==========================================
# 4. Main Pipeline
# ==========================================
def run_particle_landmark_suggestion(
    mapping_csv_path: str,
    bucket_name: str,
    base_dir: str = "events",
    local_events_dir: Optional[str] = None,
    out_plots_dir: str = "particle_alignment_qc",
    out_landmarks_csv: str = "suggested_landmarks.csv",
    out_particles_csv: str = "all_extracted_particles.csv",
):
    mapping_df = pd.read_csv(mapping_csv_path)
    mapping_df = mapping_df.sort_values(["Barcode", "Reviewer"]).reset_index(drop=True)

    client = storage.Client()
    bucket = client.bucket(bucket_name)

    all_landmark_rows = []
    all_particle_rows = []

    for barcode, group_df in mapping_df.groupby("Barcode", sort=False):
        print(f"\n=== Aligning Barcode: {barcode} ({len(group_df)} scans) ===")
        scans_group = []

        for row in group_df.itertuples(index=False):
            pu = str(row.PU).strip()
            reviewer = str(row.Reviewer).strip()
            scan_id = str(row.scan_id).strip()
            case_id = str(row.case_id).strip() if pd.notna(row.case_id) else None

            try:
                events_data, _ = resolve_scan_files(
                    bucket=bucket,
                    base_dir=base_dir,
                    pu=pu,
                    scan_id=scan_id,
                    case_id=case_id,
                    local_events_dir=local_events_dir,
                )
                pdata = extract_particles_and_heatmap(events_data)
                scans_group.append({
                    "sample_id": str(barcode).strip(),
                    "reviewer_id": reviewer,
                    "PU": pu,
                    "scan_id": scan_id,
                    "case_id": case_id,
                    **pdata,
                })
                for p in pdata["particles_mm"]:
                    all_particle_rows.append({
                        "sample_id": str(barcode).strip(),
                        "reviewer_id": reviewer,
                        "scan_id": scan_id,
                        **p,
                    })
                print(f"  Rev {reviewer} ({scan_id[:8]}...): {len(pdata['particles_mm'])} particles extracted.")
            except Exception as e:
                print(f"  -> ERROR loading scan_id={scan_id}: {e}")

        if len(scans_group) < 2:
            print(f"  Skipping {barcode}: fewer than 2 valid scans loaded.")
            continue

        lm_rows, debug_info = suggest_group_landmarks(scans_group)
        all_landmark_rows.extend(lm_rows)
        plot_barcode_particle_maps(str(barcode).strip(), scans_group, debug_info, out_plots_dir)

    pd.DataFrame(all_particle_rows).to_csv(out_particles_csv, index=False)
    landmarks_df = pd.DataFrame(all_landmark_rows)
    landmarks_df.to_csv(out_landmarks_csv, index=False)
    print(f"\nSaved {len(landmarks_df)} scan rows to {out_landmarks_csv} and particle catalog to {out_particles_csv}.")
    return landmarks_df


if __name__ == "__main__":
    run_particle_landmark_suggestion(
        mapping_csv_path="inter_rev_scans_mapping.csv",
        bucket_name="scopio_event_sync_hematology_prod",
        base_dir="events",
        local_events_dir=None,
        out_plots_dir="particle_alignment_qc",
        out_landmarks_csv="suggested_landmarks.csv",
    )
