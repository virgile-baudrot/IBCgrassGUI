"""Rebuild the IBC-grass grid as rasters from the plant log of a run (numpy only).

Same rules and layers as ibc_rasters.R (see that file and the README):
  Plants_<RunID>.txt, ZOI_<RunID>.txt and, if logged, Seeds_<RunID>.txt.
A plant covers above ground the first nAbove cells of ZOI_ around its stem
cell (x, y), below ground the first nBelow cells, on a torus (CoverCells()).
Arrays are indexed [x, y] (model coordinates, from 0). Cells are 1 cm.

Usage:
    from ibc_rasters import read_cell_log, rasterise_week
    lg = read_cell_log("path/to/run_dir")
    w = rasterise_week(lg, 301, pft=["Poa_pratensis_aggr"])
    w["above"], w["below"], w["stems"], w["stem_pft"], w["seeds"], w["above_pft"]
Command line (one .npz file per logged week):
    python3 ibc_rasters.py path/to/run_dir out_dir
"""
import csv
import glob
import os
import sys

import numpy as np


def _read_tsv(path, numeric):
    with open(path, newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    head, body = rows[0], rows[1:]
    cols = {}
    for j, name in enumerate(head):
        v = [r[j] for r in body]
        cols[name] = np.array(v, dtype=float) if name in numeric else np.array(v)
    return cols


def read_cell_log(run_dir, run_id=None):
    if run_id is None:
        f = glob.glob(os.path.join(run_dir, "Plants_*.txt"))
        if len(f) != 1:
            raise ValueError(f"give run_id: {len(f)} Plants_ files in {run_dir}")
        run_id = os.path.basename(f[0])[len("Plants_"):-len(".txt")]
    p = lambda k: os.path.join(run_dir, f"{k}_{run_id}.txt")
    plant_num = {"Time", "ID", "genet", "x", "y", "dead", "age", "generation", "mshoot",
                 "mroot", "mrepro", "Auptake", "Buptake", "stress", "nAbove", "nBelow"}
    plants = _read_tsv(p("Plants"), plant_num)
    zoi = _read_tsv(p("ZOI"), {"rank", "dx", "dy"})
    seeds = _read_tsv(p("Seeds"), {"Time", "x", "y", "n"}) if os.path.exists(p("Seeds")) else None
    n = int(round(np.sqrt(len(zoi["rank"]))))
    if n * n != len(zoi["rank"]):
        raise ValueError("ZOI file is not N x N")
    names = set(plants["PFT"].tolist())
    if seeds is not None:
        names |= set(seeds["PFT"].tolist()) - {"all"}
    for d in (plants, zoi) + ((seeds,) if seeds is not None else ()):
        for k, v in d.items():
            if v.dtype.kind == "f":
                d[k] = v.astype(np.int64) if np.all(v == np.round(v)) else v
    return {"plants": plants, "zoi": zoi, "seeds": seeds, "N": n,
            "pft": sorted(names), "id": run_id}


def _zoi_cells(x, y, n, zoi, N):
    """flat indices x*N + y of the first n[i] ZOI cells of each plant, and the plant index"""
    keep = n > 0
    idx = np.nonzero(keep)[0]
    n = n[keep]
    if n.size == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    owner = np.repeat(idx, n)
    starts = np.repeat(np.cumsum(n) - n, n)
    rank = np.arange(n.sum()) - starts          # 0..n-1 for each plant
    cx = (x[owner] + zoi["dx"][rank]) % N
    cy = (y[owner] + zoi["dy"][rank]) % N
    return cx * N + cy, owner


def _count(cells, N):
    return np.bincount(cells, minlength=N * N).reshape(N, N)


def rasterise_week(lg, time, pft=None):
    N, P = lg["N"], lg["plants"]
    sel = P["Time"] == time
    seeds = lg["seeds"]
    ssel = seeds["Time"] == time if seeds is not None else np.zeros(0, bool)
    if not sel.any() and not ssel.any():
        raise ValueError(f"week {time} was not logged")
    x, y = P["x"][sel], P["y"][sel]
    dead, name = P["dead"][sel], P["PFT"][sel]
    out = {}
    alive = dead == 0
    out["stems"] = np.zeros((N, N), np.int32)
    out["stems"][x[alive], y[alive]] = 1
    code = {k: i + 1 for i, k in enumerate(lg["pft"])}  # 1-based, 0 = no stem
    out["stem_pft"] = np.zeros((N, N), np.int32)
    out["stem_pft"][x[alive], y[alive]] = [code[k] for k in name[alive]]
    a_cells, a_own = _zoi_cells(x, y, P["nAbove"][sel], lg["zoi"], N)
    b_cells, b_own = _zoi_cells(x, y, P["nBelow"][sel], lg["zoi"], N)
    out["above"] = _count(a_cells, N)
    out["below"] = _count(b_cells, N)
    if pft is not None:
        is_p = np.isin(name, pft)
        out["above_pft"] = _count(a_cells[is_p[a_own]], N)
        out["below_pft"] = _count(b_cells[is_p[b_own]], N)
    if seeds is not None:
        sx, sy, sn, sp = (seeds[k][ssel] for k in ("x", "y", "n", "PFT"))
        if pft is not None and not np.all(sp == "all"):
            k = np.isin(sp, pft)
            sx, sy, sn = sx[k], sy[k], sn[k]
        out["seeds"] = np.bincount(sx * N + sy, weights=sn, minlength=N * N).reshape(N, N).astype(np.int64)
    return out


if __name__ == "__main__":
    run_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    lg = read_cell_log(run_dir)
    times = lg["plants"]["Time"]
    if lg["seeds"] is not None:
        times = np.concatenate([times, lg["seeds"]["Time"]])
    times = np.unique(times)
    for t in times:
        np.savez_compressed(os.path.join(out_dir, f"grid_T{int(t):05d}.npz"), **rasterise_week(lg, t))
    print(f"{len(times)} weeks written to {out_dir} (PFT codes of stem_pft: 1 = {lg['pft'][0]}, ...)")
