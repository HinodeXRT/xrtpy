"""Private helpers for the plotting methods of `~xrtpy.xrt_dem_iterative.XRTDEMIterative`."""

__all__: list[str] = []


def _build_filter_str(filters, max_filters=6):
    """
    Return a filter subtitle string, truncating gracefully if there are many filters.
    """
    if not filters:
        return None
    if len(filters) <= max_filters:
        return ", ".join(filters)
    shown = ", ".join(filters[:max_filters])
    return f"{shown}, ... (+{len(filters) - max_filters} more)"


def _uncertainty_note(solver):
    """
    Return a small footnote string if the default uncertainty model is active,
    or None if the user supplied their own uncertainties.
    """
    if getattr(solver, "_intensity_uncertainties", None) is not None:
        return None
    rel = getattr(solver, "relative_uncertainty", 0.03)
    floor = getattr(solver, "min_observational_uncertainty", None)
    floor_val = floor.value if floor is not None else 2.0
    return (
        f"Uncertainties: default model — "
        f"max({int(rel * 100)}% \u00d7 I,  {floor_val:.1f} DN/s)"
    )
