"""Route native centers and recompute metrics on a common projected area."""
import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter
from scipy.spatial import cKDTree

MODES = ("A", "JOINT", "BLUE", "NIR")
STATUS = "rc4_density_status"
SHAPES = [
    "rc4_display_bubble_eq_diameter_mm_median",
    "rc4_display_bubble_area_mm2_median",
    "rc4_display_bubble_elongation_median",
    "rc4_display_O_orientation_strength",
    "O_orientation_angle_deg_from_vertical",
    "O_orientation_bubble_count",
]


def route_support(support):
    routes = {}
    used = np.zeros_like(support["A"])
    for mode in MODES:
        mask = support.get(mode)
        if mask is not None:
            routes[mode] = mask & ~used
            used |= mask
    return routes, used


def routed_objects(routes, support, bubbles, objects, patch_radius):
    """Retain exact route ownership, then resolve plausible cross-source duplicates.

    Two centers at most two pixels apart must also have reciprocal mask
    evidence. Only a selected higher-priority census object can suppress a
    candidate, and it can suppress at most one candidate per lower route.
    """
    retained = []
    removed = []
    for mode, route in routes.items():
        frame = objects[mode].copy()
        y, x = frame[["row_px", "col_px"]].to_numpy(dtype=int).T
        if np.any(y < 0) or np.any(x < 0) or np.any(y >= route.shape[0]) or np.any(x >= route.shape[1]):
            raise ValueError(f"{mode} object outside native ROI")
        frame = frame.loc[route[y, x] & frame.rc4_valid_census_object.eq(True)].copy()
        frame["detector_route"] = mode
        current = frame[["row_px", "col_px"]].to_numpy(dtype=int)
        y, x = current.T
        intact = minimum_filter(support[mode], size=2 * patch_radius + 1,
                                mode="constant", cval=0)
        frame["shape_patch_supported"] = intact[y, x]
        keep = np.ones(len(frame), dtype=bool)
        if retained and len(current):
            previous = pd.concat(retained, ignore_index=True)
            coords = previous[["row_px", "col_px"]].to_numpy(dtype=int)
            names = previous.detector_route.to_numpy()
            edges = []
            for i, neighbors in enumerate(cKDTree(coords).query_ball_point(current, 2)):
                for j in neighbors:
                    if bubbles[mode][tuple(coords[j])] and bubbles[names[j]][tuple(current[i])]:
                        delta = current[i] - coords[j]
                        edges.append((int(delta @ delta), *current[i], *coords[j], i, j))
            used = set()
            for distance, *_, i, j in sorted(edges):
                if keep[i] and j not in used:
                    keep[i] = False
                    used.add(j)
                    removed.append((mode, *current[i], names[j], *coords[j], np.sqrt(distance)))
        retained.append(frame.iloc[keep])
    rejected = pd.DataFrame(removed, columns=["detector_route", "row_px", "col_px",
                                              "kept_route", "kept_row_px", "kept_col_px", "distance_px"])
    return pd.concat(retained, ignore_index=True), rejected


def make_profile(base, support, bubbles, objects, d0, d1, pitch, margins, patch_radius=4,
                 min_shape=5, min_orientation=5):
    from bubble_area import quantify

    routes, union = route_support(support)
    census, duplicates = routed_objects(routes, support, bubbles, objects, patch_radius)
    routed_mask = np.logical_or.reduce([route & bubbles[mode] for mode, route in routes.items()])
    legacy = base[[c for c in base if not c.startswith("rc4_")]].copy()
    result, census = quantify(legacy, census, union, routed_mask, d0, d1, pitch, margins)

    # The binary mosaic measures covered pixels. Shape statistics are restricted
    # to objects whose full shape neighborhood is in their detector support.
    # The volume proxy requires complete shape coverage for the window.
    result["rc4_volume_proxy_mm3_per_cm2"] = np.nan
    for column in SHAPES:
        result[column] = np.nan
    depth = d0 + np.arange(union.shape[0]) * (d1 - d0) / union.shape[0]
    by_depth = census.sort_values("rc4_seed_depth_m").reset_index(drop=True)
    center_depth = by_depth.rc4_seed_depth_m.to_numpy()
    cumulative = {
        mode: np.r_[0, np.cumsum(route.sum(axis=1), dtype=np.int64)]
        for mode, route in routes.items()
    }
    for mode in MODES:
        result[f"support_pixels_{mode}"] = 0
        result[f"objects_{mode}"] = 0
    result["shape_supported_objects"] = 0
    result["shape_support_fraction"] = np.nan

    for i, row in enumerate(result.itertuples(index=False)):
        bounds = np.array([row.depth_left_m, row.depth_right_m]) - 1e-10
        first, last = np.searchsorted(depth, bounds)
        a, b = np.searchsorted(center_depth, bounds)
        group = by_depth.iloc[a:b]
        good = group[group.shape_patch_supported]
        for mode, pixels in cumulative.items():
            result.at[i, f"support_pixels_{mode}"] = pixels[last] - pixels[first]
        for mode, count in group.detector_route.value_counts().items():
            result.at[i, f"objects_{mode}"] = count
        result.at[i, "shape_supported_objects"] = len(good)
        if len(group):
            result.at[i, "shape_support_fraction"] = len(good) / len(group)
        if row.rc4_density_status != "PASS":
            continue
        if len(good) == len(group) and (len(good) == 0 or len(good) >= min_shape):
            result.at[i, "rc4_volume_proxy_mm3_per_cm2"] = (
                good.rc4_sphere_equivalent_volume_proxy_mm3.sum() / row.rc4_usable_projected_area_cm2
            )
        if len(good) >= min_shape:
            # Preserve the nominal-size convention of the existing profile columns.
            area = good.get("rc3_area_mm2", good.rc3_area_px * (pitch / 1000) ** 2)
            diameter = good.get("rc3_eq_diameter_mm", 2 * np.sqrt(area / np.pi))
            result.at[i, SHAPES[0]] = diameter.median()
            result.at[i, SHAPES[1]] = area.median()
            result.at[i, SHAPES[2]] = good.rc3_elongation.median()
        oriented = good.loc[good.rc3_valid_for_orientation.eq(True)]
        angles = oriented.rc3_orientation_deg_from_vertical.to_numpy(float)
        elongation = oriented.rc3_elongation.to_numpy(float)
        weight = oriented.rc3_area_px.to_numpy(float) * (elongation - 1) / (elongation + 1)
        valid = np.isfinite(angles) & np.isfinite(weight) & (weight > 0)
        result.at[i, SHAPES[5]] = valid.sum()
        if valid.sum() >= min_orientation:
            axial = np.average(np.exp(2j * np.deg2rad(angles[valid])), weights=weight[valid])
            result.at[i, SHAPES[3]] = abs(axial)
            result.at[i, SHAPES[4]] = (np.rad2deg(np.angle(axial)) / 2 + 90) % 180 - 90
    return result, census, duplicates, routes, routed_mask


def merge_scan(baseline, routed):
    """Only replace geometry values on original LOW_SUPPORT + routed PASS rows."""
    baseline = baseline.reset_index(drop=True)
    out = baseline.copy()
    out["RC4_original_density_status"] = out[STATUS]
    out["RC4_original_center_support_fraction"] = out.rc4_center_support_fraction
    out["RC4_detector_source"] = out[STATUS].map({
        "PASS": "A_V13", "LOW_SUPPORT": "MISSING", "EDGE_EXCLUDED": "EDGE_EXCLUDED",
    })
    if routed is None:
        return out
    routed = routed.reset_index(drop=True)
    if len(routed) != len(out) or not np.allclose(out.depth_center_m, routed.depth_center_m, atol=1e-10, rtol=0):
        raise ValueError("Routed grid differs from frozen depth grid")
    if not out[STATUS].eq("EDGE_EXCLUDED").equals(routed[STATUS].eq("EDGE_EXCLUDED")):
        raise ValueError("Routed edge flags differ from frozen edge flags")
    recover = out[STATUS].eq("LOW_SUPPORT") & routed[STATUS].eq("PASS")
    update = [c for c in baseline if c in routed and c != "depth_center_m"]
    for col in update:
        out[col] = out[col].where(~recover, routed[col])
    diagnostics = [c for c in routed if c.startswith(("support_pixels_", "objects_", "shape_"))]
    for col in diagnostics + SHAPES:
        if col not in out:
            out[col] = routed[col].where(recover)
    out.loc[recover, "RC4_detector_source"] = "BLUE_NIR_ROUTED_PROVISIONAL"
    pd.testing.assert_frame_equal(baseline.loc[~recover], out.loc[~recover, baseline.columns],
                                  check_exact=True, check_dtype=False)
    return out
