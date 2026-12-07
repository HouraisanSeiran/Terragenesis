"""Revisit residual depressions on the physical bed and water surface."""

import numpy as np
from numba import njit

from .drainage import flood_route_arrays, pool_labels
from .planning_basin_sediment import (
    ROCK_TO_SEDIMENT,
    FanForcing,
    _group_cells,
    process_basins,
    start_sediment,
)
from .planning_residual_breach import breach_residual

MAX_RESIDUAL_PASSES = 3


def water_surface(work):
    return np.where(np.isfinite(work.stage) & work.cover, np.maximum(work.stage, work.bed), work.bed)


def _residual(work, surface, outlets, cause):
    mesh = work.mesh
    filled, *_ = flood_route_arrays(surface, outlets, mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices)
    labels, _ = pool_labels(surface, filled, mesh.indptr, mesh.indices)
    classes = ("opened_pool", "inland_above_stage", "other")
    detail = {name: {"count": 0, "cells": 0} for name in classes}
    pools = _group_cells(labels)
    for cells in pools:
        counts = np.bincount(cause[cells], minlength=3)
        detail[classes[counts.argmax()]]["count"] += 1
        for name, count in zip(classes, counts, strict=True):
            detail[name]["cells"] += int(count)
    result = {"count": len(pools), "cells": int((labels >= 0).sum()), "causes": detail}
    return labels >= 0, result


def settle_planning_pools(terrain, original, mesh, closed, classify, params, log):
    work, available, slope = start_sediment(original, terrain.land, terrain.outlets, mesh, params)
    sinks, first, available = process_basins(work, terrain.erodibility, closed, params, available, slope)
    classes = np.full(len(closed.records) + 1, 2, dtype=np.uint8)
    for record, row in zip(closed.records, first["records"], strict=True):
        if row["opening_path"]:
            classes[record.basin_id] = 0
        elif record.endorheic:
            classes[record.basin_id] = 1
    cause = classes[closed.network.labels]
    cause[work.cut > 0.] = 0
    passes = [first]
    history = []
    for index in range(MAX_RESIDUAL_PASSES + 1):
        surface = water_surface(work)
        terminal = terrain.outlets.ravel() | sinks
        cause[np.isfinite(work.stage) & (cause == 1)] = 2
        gap, report = _residual(work, surface, terminal, cause)
        history.append(report)
        if log:
            log({"event": "residual_pits", "passes_completed": index, **report})
        if not report["count"] or index == MAX_RESIDUAL_PASSES:
            break
        work.fixed = terminal
        added = classify(surface.reshape(mesh.shape), terminal.reshape(mesh.shape))
        added_sinks, ledger, available = process_basins(work, terrain.erodibility, added, params, available, slope)
        sinks |= added_sinks
        passes.append(ledger)
    ledger = _ledger(passes, history)
    if isinstance(params, FanForcing):
        cut_before = work.cut.copy()
        channels = breach_residual(work, terminal, water_surface)
        gap, after = _residual(work, water_surface(work), terminal, cause)
        ledger["residual_before_breach"] = history[-1]
        ledger["residual_after_breach"] = after
        ledger["breach_channels"] = channels
        _account_breaches(ledger["summary"], channels)
        work.breach = work.cut - cut_before
        if log:
            log({"event": "residual_after_breach", "channels": len(channels), **after})
    return work, sinks, gap, ledger


def _account_breaches(summary, channels):
    summary["breach_rock_m3"] = sum(row["rock_m3"] for row in channels)
    summary["breach_m3"] = summary["breach_rock_m3"] * ROCK_TO_SEDIMENT
    for row in channels:
        row["sediment_m3"] = row["rock_m3"] * ROCK_TO_SEDIMENT
        terminal = row["export"]
        summary["stored_m3" if terminal == "inland" else f"{terminal}_m3"] += row["sediment_m3"]
    summary["residual_m3"] = sum(summary[name] for name in ("local_m3", "opening_m3", "breach_m3")) - sum(
        summary[name] for name in ("deposited_m3", "stored_m3", "marine_m3", "frame_m3"))


def _ledger(passes, history):
    summary = {name: sum(stage["summary"][name] for stage in passes)
               for name in ("deposited_m3", "stored_m3", "opening_m3", "opening_rock_m3")}
    summary["local_m3"] = passes[0]["summary"]["local_m3"]
    for terminal in ("marine_m3", "frame_m3"):
        summary[terminal] = passes[-1]["summary"][terminal]
    summary["existing_inland_m3"] = sum(stage["summary"]["existing_inland_m3"] for stage in passes)
    summary["stored_m3"] += summary["existing_inland_m3"]
    summary["residual_m3"] = sum(summary[name] for name in ("local_m3", "opening_m3")) - sum(
        summary[name] for name in ("deposited_m3", "stored_m3", "marine_m3", "frame_m3"))
    return {"records": passes[0]["records"], "summary": summary, "residual_passes": passes[1:],
            "original_pass_summary": passes[0]["summary"], "residual_history": history}


@njit(cache=True)
def unresolved_terminals(surface, outlets, gap, offsets, neighbors):
    """Route a failed draft to its actual minima, retaining the failed gate."""
    visited = np.zeros(surface.size, np.bool_)
    terminals = np.zeros(surface.size, np.bool_)
    queue = np.empty(surface.size, np.int64)
    for start in np.flatnonzero(gap):
        if visited[start]:
            continue
        head, tail = 0, 1
        queue[0] = start
        visited[start] = True
        drains = False
        while head < tail:
            cell = queue[head]
            head += 1
            drains |= outlets[cell]
            for edge in range(offsets[cell], offsets[cell + 1]):
                target = neighbors[edge]
                if surface[target] < surface[cell]:
                    drains = True
                elif surface[target] == surface[cell] and not visited[target]:
                    queue[tail] = target
                    tail += 1
                    visited[target] = True
        if not drains:
            terminals[start] = True
    return terminals
