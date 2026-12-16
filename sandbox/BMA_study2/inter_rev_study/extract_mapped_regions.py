import os
import json
from typing import Dict, List, Optional, Set, Tuple
import pandas as pd
from google.cloud import storage

try:
    import yaml
except ImportError:
    yaml = None


# ==========================================
# 1. Class Mapping (for NDC cell counts)
# ==========================================
def load_differential_class_ids(yml_path: Optional[str]) -> Optional[Set[int]]:
    """
    Returns integer class_ids where `in_differential: true` in label_classes.yml.
    Falls back to excluding known non-NDC classes (Megakaryocyte=5003, Artifact=5037, Stripped=5038)
    if label_classes.yml is unavailable.
    """
    if not yml_path or not os.path.exists(yml_path) or yaml is None:
        print("INFO: label_classes.yml not loaded; using fallback exclusion {5003, 5037, 5038}.")
        return None

    with open(yml_path, "r") as f:
        data = yaml.safe_load(f)

    return {
        int(cls["id"])
        for cls in data
        if cls.get("id") is not None and cls.get("in_differential") is True
    }


# ==========================================
# 2. Targeted GCS / Local File Resolution
# ==========================================
def resolve_scan_files(
    bucket: storage.Bucket,
    base_dir: str,
    pu: str,
    scan_id: str,
    case_id: Optional[str] = None,
    local_events_dir: Optional[str] = None,
    events_folder: str = "SIGN_OFF",
    labels_fallback_folder: str = "SCAN_READY",
) -> Tuple[List[dict], Optional[dict]]:
    """
    Loads the events list and labels dict for a single `scan_id` on machine `pu`.
    Matches `<scan_id>.json` (locally or in GCS) or `<scan_id>/<events_folder>/<latest_dt>/events.json`.
    """
    base_dir = base_dir.strip("/")
    events_data: Optional[List[dict]] = None
    labels_data: Optional[dict] = None
    matched_dt_prefix: Optional[str] = None

    # --- A. Load Events ---
    # 1. Optional local folder containing `<scan_id>.json`
    if local_events_dir:
        for path in (
            os.path.join(local_events_dir, f"{scan_id}.json"),
            os.path.join(local_events_dir, f"{pu}_events", f"{scan_id}.json"),
        ):
            if os.path.exists(path):
                with open(path, "r") as f:
                    events_data = json.load(f)
                print(f"  Loaded local events: {path}")
                break

    # 2. Targeted GCS lookup under events/<PU>/
    if events_data is None:
        direct_blob = bucket.blob(f"{base_dir}/{pu}/{scan_id}.json")
        if direct_blob.exists():
            events_data = json.loads(direct_blob.download_as_text())
            print(f"  Loaded GCS events: gs://{bucket.name}/{direct_blob.name}")
        else:
            scan_prefix = f"{base_dir}/{pu}/{scan_id}/"
            scan_blobs = list(bucket.list_blobs(prefix=scan_prefix))

            # Priority 1: Filename matching `<scan_id>.json`
            named_matches = sorted(
                [b for b in scan_blobs if b.name.endswith(f"/{scan_id}.json")],
                key=lambda b: b.name,
            )
            if named_matches:
                chosen = named_matches[-1]
                events_data = json.loads(chosen.download_as_text())
                matched_dt_prefix = chosen.name.rsplit("/", 1)[0] + "/"
                print(f"  Loaded GCS events: gs://{bucket.name}/{chosen.name}")
            else:
                # Priority 2: `<scan_id>/SIGN_OFF/<latest_dt>/events.json`
                folder_prefix = f"{scan_prefix}{events_folder}/"
                ev_matches = sorted(
                    [b for b in scan_blobs if b.name.startswith(folder_prefix) and b.name.endswith("/events.json")],
                    key=lambda b: b.name,
                )
                if not ev_matches:
                    ev_matches = sorted(
                        [b for b in scan_blobs if b.name.endswith("/events.json")],
                        key=lambda b: b.name,
                    )
                if ev_matches:
                    chosen = ev_matches[-1]
                    events_data = json.loads(chosen.download_as_text())
                    matched_dt_prefix = chosen.name.rsplit("/", 1)[0] + "/"
                    print(f"  Loaded GCS events: gs://{bucket.name}/{chosen.name}")

            # Fallback: check `<case_id>/` if `<scan_id>.json` was archived under case folder
            if events_data is None and pd.notna(case_id) and str(case_id).strip():
                case_prefix = f"{base_dir}/{pu}/{str(case_id).strip()}/"
                case_matches = sorted(
                    [b for b in bucket.list_blobs(prefix=case_prefix) if b.name.endswith(f"/{scan_id}.json")],
                    key=lambda b: b.name,
                )
                if case_matches:
                    chosen = case_matches[-1]
                    events_data = json.loads(chosen.download_as_text())
                    matched_dt_prefix = chosen.name.rsplit("/", 1)[0] + "/"
                    print(f"  Loaded GCS events: gs://{bucket.name}/{chosen.name}")

    if not events_data:
        raise FileNotFoundError(f"No events file found for PU={pu}, scan_id={scan_id}")

    # Keep only events whose aggregate_id matches scan_id
    scan_events = [e for e in events_data if e.get("aggregate_id") == scan_id]
    if not scan_events:
        raise ValueError(f"Events file loaded, but no events match aggregate_id={scan_id}")

    # Ensure reverse-chronological ordering (highest seq_number first)
    scan_events.sort(key=lambda e: e.get("seq_number", 0), reverse=True)

    # --- B. Load Labels (`labels.json`) for per-ROI cell counts ---
    if matched_dt_prefix:
        sibling_lbl = bucket.blob(f"{matched_dt_prefix}labels.json")
        if sibling_lbl.exists():
            labels_data = json.loads(sibling_lbl.download_as_text())

    if labels_data is None:
        for folder in (events_folder, labels_fallback_folder):
            lbl_prefix = f"{base_dir}/{pu}/{scan_id}/{folder}/"
            lbl_blobs = sorted(
                [b for b in bucket.list_blobs(prefix=lbl_prefix) if b.name.endswith("/labels.json")],
                key=lambda b: b.name,
            )
            if lbl_blobs:
                labels_data = json.loads(lbl_blobs[-1].download_as_text())
                break

    return scan_events, labels_data


# ==========================================
# 3. Event Parsing & ROI Cell Counting
# ==========================================
def find_first_key(obj, key):
    if isinstance(obj, dict):
        if key in obj and obj[key] is not None:
            return obj[key]
        for v in obj.values():
            res = find_first_key(v, key)
            if res is not None:
                return res
    elif isinstance(obj, list):
        for item in obj:
            res = find_first_key(item, key)
            if res is not None:
                return res
    return None


def get_signoff_index(events: List[dict], require_signoff: bool = False) -> int:
    sign_off_idx = next(
        (
            i for i, e in enumerate(events)
            if e.get("event_type") == "SESSION_PROGRESS_UPDATED"
            and e.get("payload", {}).get("step") == "SIGN_OFF"
        ),
        None,
    )
    if sign_off_idx is None:
        if require_signoff:
            raise ValueError("No SIGN_OFF event found in events file.")
        return 0
    return sign_off_idx


def extract_slide_geometry(events: List[dict]) -> dict:
    """Extracts um_per_pixel and whole-slide pyramid coordinate limits."""
    um_per_pixel = float(
        find_first_key(events, "hr_um_per_pixel")
        or find_first_key(events, "um_per_pixel")
        or 0.2016
    )

    pyramid_bounds = find_first_key(events, "scanned_roi_pyramid")
    x_min_px = x_max_px = y_min_px = y_max_px = None

    if isinstance(pyramid_bounds, dict):
        x_min_px = pyramid_bounds.get("xs")
        x_max_px = pyramid_bounds.get("xe")
        y_min_px = pyramid_bounds.get("ys")
        y_max_px = pyramid_bounds.get("ye")
    else:
        b_rect = find_first_key(events, "bounding_rect")
        if isinstance(b_rect, dict) and "x" in b_rect:
            x_min_px = b_rect["x"]
            y_min_px = b_rect["y"]
            x_max_px = b_rect["x"] + b_rect["width"]
            y_max_px = b_rect["y"] + b_rect["height"]

    px_to_mm = um_per_pixel / 1000.0
    return {
        "um_per_pixel": um_per_pixel,
        "slide_x_min": round(x_min_px * px_to_mm, 6) if x_min_px is not None else None,
        "slide_x_max": round(x_max_px * px_to_mm, 6) if x_max_px is not None else None,
        "slide_y_min": round(y_min_px * px_to_mm, 6) if y_min_px is not None else None,
        "slide_y_max": round(y_max_px * px_to_mm, 6) if y_max_px is not None else None,
        "slide_x_min_px": x_min_px,
        "slide_x_max_px": x_max_px,
        "slide_y_min_px": y_min_px,
        "slide_y_max_px": y_max_px,
        "units": "mm",
    }


def extract_selected_nucleated_rois(events: List[dict], sign_off_idx: int) -> List[dict]:
    """
    Filters strictly for ROIs with `selection_status == 'SELECTED'` and `cell_type == 'nucleated'`,
    excluding full-slide `BLANK` background placeholders.
    """
    relevant_events = events[sign_off_idx:]

    selected_roi_map: Dict[str, Optional[int]] = {}
    for event in relevant_events:
        if event.get("event_type") == "SELECTED_REGIONS_UPDATED":
            payload = event.get("payload", {})
            if payload.get("cell_type") == "nucleated":
                for item in payload.get("selection", []):
                    if item.get("selection_status") == "SELECTED":
                        selected_roi_map[item["roi_id"]] = item.get("roi_index")
                break

    if not selected_roi_map:
        raise ValueError("No SELECTED_REGIONS_UPDATED event (cell_type='nucleated') with SELECTED ROIs found.")

    rois_by_id: Dict[str, dict] = {}
    for event in relevant_events:
        if event.get("event_type") == "ANALYSIS_REGION_UPDATED":
            payload = event.get("payload", {})
            roi_id = payload.get("roi_id")
            if not roi_id or roi_id not in selected_roi_map or roi_id in rois_by_id:
                continue

            cell_type = payload.get("cell_type")
            roi_type = payload.get("params", {}).get("roi_type")
            bounds = payload.get("bounds")

            if cell_type != "nucleated" or roi_type == "BLANK" or not bounds:
                continue

            x1 = bounds["xleft"]
            x2 = x1 + bounds["width"]
            y1 = bounds["ytop"]
            y2 = y1 + bounds["height"]

            rois_by_id[roi_id] = {
                "roi_uuid": roi_id,
                "roi_index": selected_roi_map[roi_id],
                "x_min_px": min(x1, x2),
                "x_max_px": max(x1, x2),
                "y_min_px": min(y1, y2),
                "y_max_px": max(y1, y2),
                "is_dss_suggested": bool(payload.get("auto_suggested") is True),
                "analysis_id": payload.get("analysis_id"),
            }

    return list(rois_by_id.values())


def get_reclassifications(events: List[dict], sign_off_idx: int) -> Dict[str, int]:
    reclassifications: Dict[str, int] = {}
    for event in events[sign_off_idx:]:
        if event.get("event_type") == "REGION_LABELS_USER_UPDATED":
            for label in event.get("payload", {}).get("labels", []):
                blob_id = label.get("blob_id")
                class_id = label.get("extra", {}).get("class_id")
                if blob_id and class_id is not None and blob_id not in reclassifications:
                    reclassifications[blob_id] = int(class_id)
    return reclassifications


def count_cells_per_roi(
    rois: List[dict],
    labels_data: Optional[dict],
    reclassifications: Dict[str, int],
    diff_class_ids: Optional[Set[int]],
    events: List[dict],
) -> Dict[str, Tuple[int, int]]:
    NON_DIFF_FALLBACK = {5003, 5037, 5038}  # Megakaryocyte, Artifact, Stripped

    if labels_data is None:
        analysis_num_labels = {}
        for e in events:
            if e.get("event_type") == "ANALYSIS_COMPLETED":
                p = e.get("payload", {})
                aid = p.get("analysis_id")
                if aid and aid not in analysis_num_labels:
                    analysis_num_labels[aid] = p.get("num_labels", 0)
        return {
            r["roi_uuid"]: (analysis_num_labels.get(r["analysis_id"], 0), analysis_num_labels.get(r["analysis_id"], 0))
            for r in rois
        }

    ndc_counts = {r["roi_uuid"]: 0 for r in rois}
    raw_counts = {r["roi_uuid"]: 0 for r in rois}

    for cells in labels_data.values():
        if not isinstance(cells, list):
            continue
        for cell in cells:
            cx, cy = cell.get("center_x"), cell.get("center_y")
            orig_cls = cell.get("extra", {}).get("class_id")
            if cx is None or cy is None or orig_cls is None or int(orig_cls) == 5003:
                continue

            final_cls = reclassifications.get(cell.get("blob_id"), int(orig_cls))
            is_in_ndc = (
                (final_cls in diff_class_ids)
                if diff_class_ids is not None
                else (final_cls not in NON_DIFF_FALLBACK)
            )

            for r in rois:
                if r["x_min_px"] <= cx <= r["x_max_px"] and r["y_min_px"] <= cy <= r["y_max_px"]:
                    raw_counts[r["roi_uuid"]] += 1
                    if is_in_ndc:
                        ndc_counts[r["roi_uuid"]] += 1
                    break

    return {roi_id: (ndc_counts[roi_id], raw_counts[roi_id]) for roi_id in ndc_counts}


# ==========================================
# 4. Main Table-Driven Pipeline
# ==========================================
def run_mapped_extraction(
    mapping_csv_path: str,
    bucket_name: str,
    base_dir: str = "events",
    classes_yml_path: Optional[str] = "label_classes.yml",
    local_events_dir: Optional[str] = None,
    require_signoff: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    mapping_df = pd.read_csv(mapping_csv_path)
    required_cols = {"PU", "Reviewer", "Barcode", "scan_id", "case_id"}
    missing = required_cols - set(mapping_df.columns)
    if missing:
        raise ValueError(f"Mapping CSV is missing required columns: {missing}")

    diff_class_ids = load_differential_class_ids(classes_yml_path)
    client = storage.Client()
    bucket = client.bucket(bucket_name)

    slide_rows = []
    region_rows = []

    for row in mapping_df.itertuples(index=False):
        pu = str(row.PU).strip()
        reviewer = str(row.Reviewer).strip()
        barcode = str(row.Barcode).strip()
        scan_id = str(row.scan_id).strip()
        case_id = str(row.case_id).strip() if pd.notna(row.case_id) else None

        print(f"Processing Barcode={barcode} | Reviewer={reviewer} | PU={pu} | scan_id={scan_id}...")
        try:
            events_data, labels_data = resolve_scan_files(
                bucket=bucket,
                base_dir=base_dir,
                pu=pu,
                scan_id=scan_id,
                case_id=case_id,
                local_events_dir=local_events_dir,
            )

            sign_off_idx = get_signoff_index(events_data, require_signoff=require_signoff)
            slide_geom = extract_slide_geometry(events_data)
            rois = extract_selected_nucleated_rois(events_data, sign_off_idx)
            reclass = get_reclassifications(events_data, sign_off_idx)
            roi_counts = count_cells_per_roi(rois, labels_data, reclass, diff_class_ids, events_data)

            slide_rows.append({
                "sample_id": barcode,
                "reviewer_id": reviewer,
                "PU": pu,
                "scan_id": scan_id,
                "case_id": case_id,
                **slide_geom,
            })

            px_to_mm = slide_geom["um_per_pixel"] / 1000.0
            rois_sorted = sorted(
                rois,
                key=lambda r: (r["roi_index"] is None, r["roi_index"] or 999, r["roi_uuid"]),
            )

            for idx, r in enumerate(rois_sorted, start=1):
                ndc_count, total_blobs = roi_counts.get(r["roi_uuid"], (0, 0))
                region_rows.append({
                    "sample_id": barcode,
                    "reviewer_id": reviewer,
                    "PU": pu,
                    "scan_id": scan_id,
                    "case_id": case_id,
                    "region_id": idx,
                    "roi_uuid": r["roi_uuid"],
                    "x_min": round(r["x_min_px"] * px_to_mm, 6),
                    "x_max": round(r["x_max_px"] * px_to_mm, 6),
                    "y_min": round(r["y_min_px"] * px_to_mm, 6),
                    "y_max": round(r["y_max_px"] * px_to_mm, 6),
                    "x_min_px": r["x_min_px"],
                    "x_max_px": r["x_max_px"],
                    "y_min_px": r["y_min_px"],
                    "y_max_px": r["y_max_px"],
                    "cell_count": ndc_count,
                    "raw_blob_count": total_blobs,
                    "is_dss_suggested": r["is_dss_suggested"],
                })

        except Exception as e:
            print(f"  -> ERROR on scan_id={scan_id} (Barcode={barcode}, Reviewer={reviewer}): {e}")

    return pd.DataFrame(slide_rows), pd.DataFrame(region_rows)


if __name__ == "__main__":
    MAPPING_CSV = "inter_rev_scans_mapping.csv"
    BUCKET = "scopio_event_sync_hematology_prod"
    BASE_DIR = "events"
    CLASSES_FILE = "label_classes.yml"

    # Set LOCAL_EVENTS_DIR (e.g. "./local_events") only if <scan_id>.json files were pre-downloaded locally;
    # leave as None to pull everything directly from GCS.
    LOCAL_EVENTS_DIR = None

    slides_df, regions_df = run_mapped_extraction(
        mapping_csv_path=MAPPING_CSV,
        bucket_name=BUCKET,
        base_dir=BASE_DIR,
        classes_yml_path=CLASSES_FILE,
        local_events_dir=LOCAL_EVENTS_DIR,
        require_signoff=False,  # Set True if you want to fail scans missing a SIGN_OFF step
    )

    slides_df.to_csv("slides.csv", index=False)
    regions_df.to_csv("regions.csv", index=False)
    print(f"\nDone: wrote {len(slides_df)} scans to slides.csv and {len(regions_df)} regions to regions.csv.")
