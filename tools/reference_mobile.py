#!/usr/bin/env python3
"""Independent reference for the mobile-probe box-change synthetic case.

This script is the *independent reference* used to bake the observation files
under fixtures/mobile.  It deliberately does not share code with the C++
solver: it integrates a cell-centred finite-volume model on a grid refined by
``REFINE`` with a fixed-step classical RK4 scheme and averages the refined
cells covering each coarse probe cell.  All numbers are synthetic engineering
工况; no external data or third-party packages are used.

Usage (from the repository root):
    python3 -I tools/reference_mobile.py generate
    python3 -I tools/reference_mobile.py probe

``generate`` (re)writes fixtures/mobile/boxchange.therm, boxchange.mobile,
boxchange.locations and boxchange-ref.survey.  ``probe`` only prints the
reference temperatures at the scheduled sample times for tuning.
"""

from __future__ import annotations

import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "fixtures", "mobile")

# ---------------------------------------------------------------------------
# Known synthetic case (the single source of truth for the fixture set).
# Grid origin is the south-west corner; units are metres / seconds / deg C.
# The C++ scenario uses a 48x24 coarse grid (dx=dy=2.5 mm); this independent
# reference refines it by REFINE=2 (96x48) with its own RK4 integration.
# ---------------------------------------------------------------------------
NX, NY = 48, 24
WIDTH, HEIGHT = 0.12, 0.06
MAX_STEP = 0.01
STEP_BUDGET = 200000
INITIAL = 4.0

MATERIALS = {
    # name: (kx, ky, volumetric heat capacity)
    "buffer": (0.14, 0.11, 14000.0),   # one-side cushion layer
    "core": (0.90, 0.55, 20000.0),      # dense core zone
}

# Half-open coarse cell strips that must cover the whole grid.
BLOCKS = [
    (0, 6, 0, NY, "buffer", INITIAL),    # west buffer (old recorder position)
    (6, 42, 0, NY, "core", INITIAL),     # core area
    (42, NX, 0, NY, "buffer", INITIAL),  # east buffer
]

# Stages: (name, end time, volume source, west, east, south, north)
# Boundaries are ("insulated",) / ("fixed", T) / ("film", T, h).
# The warm stage starts with a finite-conductance film so the early profile
# stays smooth enough for the coarse reconstruction to agree with the refined
# independent reference well inside 0.1 K at every actual sample time.
STAGES = [
    ("warm", 10.0, 0.0,
     ("film", 17.0, 12.0), ("insulated",), ("insulated",), ("insulated",)),
    ("handoff", 20.0, 0.0,
     ("film", 14.0, 6.0), ("insulated",), ("insulated",), ("film", 8.0, 4.0)),
    ("rest", 30.0, 0.0,
     ("film", 6.0, 12.0), ("fixed", 20.0), ("insulated",), ("fixed", 16.0)),
]

# Mobile recorder route: old anchor in the west buffer, new anchor in core.
PROBE = "rec1"
OLD = (2, 12)
NEW = (24, 12)
THRESHOLD = 6.0
LIMIT = 100.0
TOL = 0.10

# Two team registrations of the box-change instant; their interval straddles
# the handoff segment end t=20.0.  The physical (known truth) move is exactly
# at that segment boundary.
TEAM_TIMES = [("alpha", 18.6), ("beta", 21.4)]
TRUE_MOVE = 20.0

# Actual sampling instants and per-reading location evidence carried by the
# original (pre-localization) material.  Locators:
#   ("side", anchor)   -> proven at a declared route anchor
#   ("among", a, b)    -> only known to be at one of two anchors
SAMPLES = [
    ("s01", 2.0,  ("side", "old")),
    ("s02", 5.0,  ("side", "old")),
    ("s03", 8.0,  ("side", "old")),
    ("s04", 11.0, ("side", "old")),
    ("s05", 14.0, ("side", "old")),
    ("s06", 17.5, ("side", "old")),
    ("s07", 19.2, ("among", "old", "core")),
    ("s08", 19.8, ("among", "old", "core")),
    ("s09", 20.2, ("among", "old", "core")),
    ("s10", 20.9, ("among", "old", "core")),
    ("s11", 22.5, ("among", "old", "core")),
]

# Independent stationary fixed probes coincide with the two route anchors.
FIXED_PROBES = [("ref-buf", OLD), ("ref-core", NEW)]
FIXED_TOL = 0.15

REFINE = 2
REF_DT = 0.005  # RK4 step on the refined grid (each stage gets integer steps)


# ---------------------------------------------------------------------------
# Independent refined-grid finite-volume reference solver.
# ---------------------------------------------------------------------------
class ReferenceModel:
    def __init__(self) -> None:
        self.nx = NX * REFINE
        self.ny = NY * REFINE
        self.dx = WIDTH / self.nx
        self.dy = HEIGHT / self.ny
        self.n = self.nx * self.ny
        self.mat_of_cell = [0] * self.n
        self.capacity = [0.0] * self.n
        self.temp = [INITIAL] * self.n
        mat_index = {name: i for i, name in enumerate(MATERIALS)}
        mats = list(MATERIALS.values())
        for x0, x1, y0, y1, name, init in BLOCKS:
            for cy in range(y0 * REFINE, y1 * REFINE):
                for cx in range(x0 * REFINE, x1 * REFINE):
                    cell = cy * self.nx + cx
                    mi = mat_index[name]
                    kx, ky, cap = mats[mi]
                    self.mat_of_cell[cell] = mi
                    self.capacity[cell] = self.dx * self.dy * cap
                    self.temp[cell] = init
        self.kx = [m[0] for m in mats]
        self.ky = [m[1] for m in mats]

        # Internal links: (a, b, conductance).
        self.links = []
        # Exterior faces per side 0=west 1=east 2=south 3=north:
        # (cell, area, half_resistance)
        self.exterior = [[], [], [], []]
        for y in range(self.ny):
            for x in range(self.nx):
                cell = y * self.nx + x
                mi = self.mat_of_cell[cell]
                if x + 1 < self.nx:
                    nb = cell + 1
                    mj = self.mat_of_cell[nb]
                    g = self._conductance(self.kx[mi], self.kx[mj], self.dx, self.dy)
                    self.links.append((cell, nb, g))
                else:
                    self.exterior[1].append(
                        (cell, self.dy, 0.5 * self.dx / self.kx[mi]))
                if y + 1 < self.ny:
                    nb = cell + self.nx
                    mj = self.mat_of_cell[nb]
                    g = self._conductance(self.ky[mi], self.ky[mj], self.dy, self.dx)
                    self.links.append((cell, nb, g))
                else:
                    self.exterior[3].append(
                        (cell, self.dx, 0.5 * self.dy / self.ky[mi]))
                if x == 0:
                    self.exterior[0].append(
                        (cell, self.dy, 0.5 * self.dx / self.kx[mi]))
                if y == 0:
                    self.exterior[2].append(
                        (cell, self.dx, 0.5 * self.dy / self.ky[mi]))

    @staticmethod
    def _conductance(k1: float, k2: float, distance: float, area: float) -> float:
        return area / (0.5 * distance / k1 + 0.5 * distance / k2)

    def boundary_operator(self, boundary):
        kind = boundary[0]
        if kind == "insulated":
            return kind, 0.0, [[0.0 for _faces in side] for side in self.exterior]
        ambient = boundary[1]
        h = boundary[2] if kind == "film" else 0.0
        enter = []
        for side_faces in self.exterior:
            gs = []
            for cell, area, half_res in side_faces:
                outside = (1.0 / h) if kind == "film" else 0.0
                gs.append(area / (half_res + outside))
            enter.append(gs)
        return kind, ambient, enter

    def slopes(self, u, stage):
        _name, _end, generation, *sides = stage
        ops = [self.boundary_operator(b) for b in sides]
        # Cell source is generation*dx*dy; cell heat capacity is dx*dy*cap,
        # so the source temperature rate is generation / volumetric capacity.
        slope = [generation / self._vol_cap(self.mat_of_cell[i]) for i in range(self.n)]
        for a, b, g in self.links:
            transfer = g * (u[b] - u[a])
            slope[a] += transfer / self.capacity[a]
            slope[b] -= transfer / self.capacity[b]
        for side, op in enumerate(ops):
            _kind, ambient, enter = op
            for idx, (cell, _area, _half) in enumerate(self.exterior[side]):
                heat = enter[side][idx] * (ambient - u[cell])
                slope[cell] += heat / self.capacity[cell]
        return slope

    def _vol_cap(self, mi: int) -> float:
        return list(MATERIALS.values())[mi][2]

    def run(self):
        """Integrate all stages; return per-anchor step-end series."""
        t = 0.0
        series = {OLD: [(0.0, self.coarse_average(OLD))],
                  NEW: [(0.0, self.coarse_average(NEW))]}
        for stage in STAGES:
            end = stage[1]
            duration = end - t
            steps = max(1, int(math.ceil(duration / REF_DT)))
            dt = duration / steps
            for _ in range(steps):
                u = self.temp
                k1 = self.slopes(u, stage)
                u1 = [u[i] + 0.5 * dt * k1[i] for i in range(self.n)]
                k2 = self.slopes(u1, stage)
                u2 = [u[i] + 0.5 * dt * k2[i] for i in range(self.n)]
                k3 = self.slopes(u2, stage)
                u3 = [u[i] + dt * k3[i] for i in range(self.n)]
                k4 = self.slopes(u3, stage)
                self.temp = [
                    u[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
                    for i in range(self.n)
                ]
                t += dt
                series[OLD].append((t, self.coarse_average(OLD)))
                series[NEW].append((t, self.coarse_average(NEW)))
        return series

    def coarse_average(self, coarse_xy):
        """Area-weighted mean of refined cells inside one coarse probe cell."""
        cx, cy = coarse_xy
        total = 0.0
        count = 0
        for ry in range(cy * REFINE, (cy + 1) * REFINE):
            for rx in range(cx * REFINE, (cx + 1) * REFINE):
                total += self.temp[ry * self.nx + rx]
                count += 1
        return total / count


def interp_series(series, when):
    if when <= series[0][0]:
        return series[0][1]
    for i in range(1, len(series)):
        t1, v1 = series[i]
        if when <= t1:
            t0, v0 = series[i - 1]
            if t1 == t0:
                return v1
            f = (when - t0) / (t1 - t0)
            return v0 + f * (v1 - v0)
    return series[-1][1]


def reference_temperatures():
    model = ReferenceModel()
    series = model.run()
    values = {}
    for sid, when, _loc in SAMPLES:
        pos = OLD if when < TRUE_MOVE else NEW
        values[sid] = interp_series(series[pos], when)
    stage_end = {}
    for stage in STAGES:
        for name, xy in FIXED_PROBES:
            stage_end[(stage[0], name)] = interp_series(series[xy], stage[1])
    return values, stage_end, series


# ---------------------------------------------------------------------------
# Fixture writers.
# ---------------------------------------------------------------------------
def fmt(value: float) -> str:
    return repr(float(value))


def write_scenario(path: str) -> None:
    lines = [
        "THERMAL 1",
        f"# Synthetic box-change case: mobile recorder {PROBE} moves from the west",
        f"# buffer anchor ({OLD[0]},{OLD[1]}) to the core anchor ({NEW[0]},{NEW[1]}) "
        "at t=20 s.",
        f"grid {NX} {NY} {WIDTH} {HEIGHT}",
        f"clock {MAX_STEP} {STEP_BUDGET}",
    ]
    for name, (kx, ky, cap) in MATERIALS.items():
        lines.append(f"material {name} {fmt(kx)} {fmt(ky)} {fmt(cap)}")
    for x0, x1, y0, y1, name, init in BLOCKS:
        lines.append(f"block {x0} {x1} {y0} {y1} {name} {fmt(init)}")
    for name, end, gen, w, e, s, n in STAGES:
        bits = [f"stage {name} {fmt(end)} {fmt(gen)}"]
        for b in (w, e, s, n):
            if b[0] == "insulated":
                bits.append("insulated")
            elif b[0] == "fixed":
                bits.append(f"fixed {fmt(b[1])}")
            else:
                bits.append(f"film {fmt(b[1])} {fmt(b[2])}")
        lines.append(" ".join(bits))
    for name, (x, y) in FIXED_PROBES:
        lines.append(f"probe {name} {x} {y} {fmt(THRESHOLD)} {fmt(LIMIT)}")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def write_mobile(path: str, values) -> None:
    lines = [
        "MOBILE 1",
        "# Mobile recorder group comparison record (synthetic).",
        "# Anchor coordinates are coarse grid cells of boxchange.therm.",
        f"anchor {PROBE} old {OLD[0]} {OLD[1]}",
        f"anchor {PROBE} core {NEW[0]} {NEW[1]}",
        f"route {PROBE} old core",
        f"meter {PROBE} {fmt(THRESHOLD)} {fmt(LIMIT)}",
    ]
    for team, when in TEAM_TIMES:
        lines.append(f"team {PROBE} {team} {fmt(when)}")
    for sid, when, loc in SAMPLES:
        observed = values[sid]
        if loc[0] == "side":
            locator = f"side {loc[1]}"
        else:
            locator = f"among {loc[1]} {loc[2]}"
        lines.append(
            f"sample {PROBE} {sid} {fmt(when)} {fmt(observed)} {fmt(TOL)} {locator}"
        )
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def write_locations(path: str) -> None:
    lines = [
        "LOCATIONS 1",
        "# Post-hoc localization supplement (定位资料): confirmed move instant",
        "# and per-reading cells for the readings that were only candidate-set",
        "# evidence in the original mobile record.",
        f"move {PROBE} {fmt(TRUE_MOVE)}",
    ]
    for sid, when, loc in SAMPLES:
        if loc[0] == "among":
            cell = OLD if when < TRUE_MOVE else NEW
            lines.append(f"locate {PROBE} {sid} at {cell[0]} {cell[1]}")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def write_survey(path: str, stage_end) -> None:
    lines = ["SURVEY 1",
             "# Independent fixed probe reference measurements at stage ends."]
    for stage in STAGES:
        name = stage[0]
        for probe_name, _xy in FIXED_PROBES:
            value = stage_end[(name, probe_name)]
            lines.append(
                f"{name} {probe_name} {fmt(value)} {fmt(FIXED_TOL)}")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def main(argv) -> int:
    mode = argv[1] if len(argv) > 1 else "generate"
    values, stage_end, series = reference_temperatures()
    if mode == "probe":
        print("sample reference temperatures (known truth trajectory):")
        for sid, when, loc in SAMPLES:
            truth_pos = OLD if when < TRUE_MOVE else NEW
            print(f"  {sid} t={when:5.1f} pos={truth_pos} T={values[sid]:.10f} "
                  f"loc={loc}")
        print("fixed probe stage-end references:")
        for (stage, probe), value in stage_end.items():
            print(f"  {stage:8s} {probe} T={value:.10f}")
        return 0
    if mode != "generate":
        print(f"unknown mode: {mode}", file=sys.stderr)
        return 2
    os.makedirs(OUT, exist_ok=True)
    write_scenario(os.path.join(OUT, "boxchange.therm"))
    write_mobile(os.path.join(OUT, "boxchange.mobile"), values)
    write_locations(os.path.join(OUT, "boxchange.locations"))
    write_survey(os.path.join(OUT, "boxchange-ref.survey"), stage_end)
    print(f"wrote fixture set under {OUT}")
    for sid, when, _loc in SAMPLES:
        print(f"  {sid} t={when:5.1f} T={values[sid]:.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
