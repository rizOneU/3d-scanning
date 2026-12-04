#!/usr/bin/env python3
"""Fit a smooth, open outer surface to a tubular leg point cloud.

ASC/XYZ/TXT/CSV: first three numeric columns are X Y Z; extra columns are ignored.
PLY: vertex properties x, y, z. This is a geometric surface fit, not Ball Pivoting.
Use --help for trimming, smoothing, unit conversion and export options.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy import interpolate, ndimage, stats
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

__version__ = '1.1.0'


@dataclass
class Settings:
    bin_length: float = 2.5
    angular_bins: int = 240
    smooth_length: float = 2.75
    smooth_angle_deg: float = 1.8
    outlier_distance: float = 4.0
    center_step: float = 5.0
    center_smoothing_steps: float = 2.0
    boundary_quantile: float = 0.003
    cad_angular_samples: int = 96
    cad_length_samples: int = 121
    mesh_angular_samples: int = 360
    mesh_length_samples: int = 601


def load_points(path: Path, scale: float = 1., skiprows: int = 0,
                delimiter: str | None = None) -> tuple[np.ndarray, int]:
    if path.suffix.lower() == '.ply':
        from plyfile import PlyData
        data = PlyData.read(str(path))
        if 'vertex' not in data:
            raise ValueError('PLY has no vertex element.')
        v = data['vertex'].data
        if not {'x', 'y', 'z'}.issubset(v.dtype.names or ()):
            raise ValueError('PLY must contain vertex x, y, z properties.')
        p = np.column_stack([v[k] for k in ('x', 'y', 'z')]).astype(float)
    elif path.suffix.lower() in {'.asc', '.xyz', '.txt', '.csv'}:
        sep = ',' if path.suffix.lower() == '.csv' and delimiter is None else delimiter
        p = np.loadtxt(path, usecols=(0, 1, 2), skiprows=skiprows,
                       delimiter=sep, comments='#', ndmin=2)
    else:
        raise ValueError('Use ASC, XYZ, TXT, CSV or PLY input.')
    count = len(p)
    p = p[np.all(np.isfinite(p), axis=1)] * scale
    if len(p) < 500 or np.max(np.ptp(p, axis=0)) == 0:
        raise ValueError('Need at least 500 finite, spatially distributed points.')
    return p, count


def axis_frame(p: np.ndarray, direction: list[float] | None = None):
    """Deterministic PCA signs; first axis points towards negative dominant XYZ."""
    center = p.mean(axis=0)
    _, singular, axes = np.linalg.svd(p-center, full_matrices=False)
    if singular[0] < 1.35*singular[1]:
        raise ValueError('No clear long axis. Supply an approximately straight leg scan.')
    if direction is not None:
        e0 = np.asarray(direction, dtype=float)
        if np.linalg.norm(e0) < 1e-12:
            raise ValueError('--axis cannot be zero.')
        e0 /= np.linalg.norm(e0)
        e1 = axes[1] - np.dot(axes[1], e0)*e0
        if np.linalg.norm(e1) < .01:
            e1 = axes[2] - np.dot(axes[2], e0)*e0
        e1 /= np.linalg.norm(e1)
        axes = np.array([e0, e1, np.cross(e0, e1)])
    else:
        if axes[0, np.argmax(np.abs(axes[0]))] > 0:
            axes[0] *= -1
        if axes[1, np.argmax(np.abs(axes[1]))] > 0:
            axes[1] *= -1
        axes[2] = np.cross(axes[0], axes[1])
    return center, axes, (p-center) @ axes.T


def estimate_centers(q: np.ndarray, cfg: Settings):
    step = cfg.center_step
    first = np.ceil(q[:, 0].min()/step)*step
    last = np.floor(q[:, 0].max()/step)*step
    ts = np.arange(first, last+step*.1, step)
    if len(ts) < 8:
        raise ValueError('Scan too short for center_step; lower --center-step or check units.')
    cs = np.full((len(ts), 2), np.nan)
    for i, t in enumerate(ts):
        a = q[np.abs(q[:, 0]-t) < step*.8, 1:]
        if len(a) < 20:
            continue
        A = np.column_stack([2*a, np.ones(len(a))])
        b = np.sum(a*a, axis=1)
        w = np.ones(len(a))
        for _ in range(5):
            root = np.sqrt(w)
            sol = np.linalg.lstsq(A*root[:, None], b*root, rcond=None)[0]
            radii = np.linalg.norm(a-sol[:2], axis=1)
            residual = radii-np.median(radii)
            w = np.minimum(1., (cfg.outlier_distance*.75)/np.maximum(abs(residual), 1e-9))
        cs[i] = sol[:2]
    good = np.all(np.isfinite(cs), axis=1)
    if good.sum() < 8:
        raise ValueError('Insufficient points in longitudinal sections.')
    for i in (0, 1):
        cs[:, i] = np.interp(ts, ts[good], cs[good, i])
    cs = ndimage.gaussian_filter1d(cs, cfg.center_smoothing_steps, axis=0)
    functions = [interpolate.UnivariateSpline(ts, cs[:, i], s=len(ts)*.2)
                 for i in (0, 1)]
    center = np.column_stack([f(q[:, 0]) for f in functions])
    a = q[:, 1:]-center
    return ts, cs, functions, np.arctan2(a[:, 1], a[:, 0]), np.linalg.norm(a, axis=1)


def fill_and_smooth(R: np.ndarray, sigma: tuple[float, float]) -> np.ndarray:
    # Tiling gives a periodic seam; nearest fill supplies only a fit to missing data.
    nangle = R.shape[1]
    R3 = np.tile(R, (1, 3))
    if not np.any(np.isfinite(R3)):
        raise ValueError('No populated radial bins.')
    ix = ndimage.distance_transform_edt(~np.isfinite(R3), return_distances=False,
                                      return_indices=True)
    filled = R3[tuple(ix)]
    return ndimage.gaussian_filter(filled, sigma=sigma, mode='nearest')[:, nangle:2*nangle]


class SurfaceFit:
    def __init__(self, p: np.ndarray, cfg: Settings, direction=None):
        self.cfg = cfg
        self.center, self.axes, self.q = axis_frame(p, direction)
        q = self.q
        self.ts, self.cs, self.centers, angle, radius = estimate_centers(q, cfg)
        self.t_range = [float(q[:, 0].min()), float(q[:, 0].max())]
        nt = max(12, int(np.ceil(np.ptp(q[:, 0])/cfg.bin_length)))
        if nt > 4000:
            raise ValueError('Too many longitudinal bins: check units or increase --bin-length.')
        te = np.linspace(*self.t_range, nt+1)
        ae = np.linspace(-np.pi, np.pi, cfg.angular_bins+1)
        self.tc, self.ac = (te[:-1]+te[1:])/2, (ae[:-1]+ae[1:])/2
        self.sigma = (cfg.smooth_length/(te[1]-te[0]),
                      cfg.smooth_angle_deg/(360/cfg.angular_bins))
        R = stats.binned_statistic_2d(q[:, 0], angle, radius, 'median', bins=[te, ae]).statistic
        self.bin_coverage = float(np.isfinite(R).mean())
        smooth = fill_and_smooth(R, self.sigma)
        f0 = self._interpolator(smooth)
        residual = radius-f0(np.column_stack([q[:, 0], angle]))
        self.inliers = np.abs(residual) < cfg.outlier_distance
        if self.inliers.mean() < .6:
            raise ValueError('Too many inconsistent radial samples. Check tubular shape and units.')
        R = stats.binned_statistic_2d(q[self.inliers, 0], angle[self.inliers],
                                     radius[self.inliers], 'median', bins=[te, ae]).statistic
        self.R = fill_and_smooth(R, self.sigma)
        self.radial = self._interpolator(self.R)
        if self.R.min() <= 0:
            raise ValueError('Nonpositive fitted radius: input is not a suitable tubular scan.')
        low, high = [], []
        width = np.deg2rad(max(2., 1.5*360/cfg.angular_bins))
        for a in self.ac:
            close = (np.abs(np.angle(np.exp(1j*(angle-a)))) < width) & self.inliers
            if close.sum() < 10:
                raise ValueError('Too little circumferential coverage. A whole-leg wrap is required.')
            low.append(np.quantile(q[close, 0], cfg.boundary_quantile))
            high.append(np.quantile(q[close, 0], 1-cfg.boundary_quantile))
        self.low = ndimage.gaussian_filter1d(low, 1.2, mode='wrap')
        self.high = ndimage.gaussian_filter1d(high, 1.2, mode='wrap')
        extended = np.r_[self.ac, self.ac[0]+2*np.pi]
        self.lower = interpolate.CubicSpline(extended, np.r_[self.low, self.low[0]],
                                              bc_type='periodic')
        self.upper = interpolate.CubicSpline(extended, np.r_[self.high, self.high[0]],
                                              bc_type='periodic')
        if np.any(self.high-self.low < cfg.center_step*2):
            raise ValueError('Inadequate longitudinal support in some angular directions.')

    def _interpolator(self, R):
        return interpolate.RegularGridInterpolator(
            (self.tc, np.r_[self.ac-2*np.pi, self.ac, self.ac+2*np.pi]),
            np.tile(R, (1, 3)), bounds_error=False, fill_value=None)

    def evaluate(self, u, angle, trim=None):
        u, angle = np.broadcast_arrays(u, angle)
        aa = (angle-self.ac[0]) % (2*np.pi)+self.ac[0]
        if trim is None:
            lo, hi = self.lower(aa), self.upper(aa)
        else:
            lo, hi = trim
        t = lo+(hi-lo)*u
        r = self.radial(np.column_stack([t.ravel(), angle.ravel()])).reshape(t.shape)
        local = np.stack([t, self.centers[0](t)+r*np.cos(angle),
                          self.centers[1](t)+r*np.sin(angle)], axis=-1)
        return local @ self.axes+self.center

    def save(self, path: Path):
        np.savez_compressed(path, center=self.center, axes=self.axes, tc=self.tc,
                            ac=self.ac, radial_grid=self.R, low=self.low, high=self.high,
                            center_t=self.ts, center_xy=self.cs)


def choose_trim(args, fit: SurfaceFit):
    t0, t1 = fit.t_range
    has_offsets = args.cut_start is not None or args.cut_end is not None
    if has_offsets and any(v is not None for v in
                           (args.trim_fractions, args.trim_axis, args.keep_length)):
        raise ValueError('Use end offsets OR one of the other trimming modes.')
    if has_offsets:
        start, end = args.cut_start or 0., args.cut_end or 0.
        if start < 0 or end < 0:
            raise ValueError('--cut-start and --cut-end must be nonnegative.')
        trim = [t0+start, t1-end]
    elif args.trim_fractions is not None:
        a, b = args.trim_fractions
        if not 0 <= a < b <= 1:
            raise ValueError('--trim-fractions needs 0 <= start < end <= 1.')
        trim = [t0+a*(t1-t0), t0+b*(t1-t0)]
    elif args.trim_axis is not None:
        trim = list(args.trim_axis)
    elif args.keep_length is not None:
        center = t0+args.center_fraction*(t1-t0)
        trim = [center-args.keep_length/2, center+args.keep_length/2]
    else:
        return None
    if not t0 <= trim[0] < trim[1] <= t1:
        raise ValueError('Cut interval must have positive length and lie inside the scan extent.')
    if trim[1]-trim[0] < 4*fit.cfg.center_step:
        raise ValueError('Retained region is too short for this fit. Check length/units.')
    return trim


def interactive_trim(fit: SurfaceFit, initial=None):
    """Two independent end offsets; the original cloud remains visible for context."""
    import matplotlib
    matplotlib.use('TkAgg')
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, Button
    q, (lo, hi) = fit.q, fit.t_range
    length = hi-lo
    if initial is None:
        initial = [lo+.22*length, hi-.16*length]
    fig = plt.figure(figsize=(11, 9))
    ax = fig.add_axes([.02, .30, .96, .64], projection='3d')
    idx = np.random.default_rng(42).choice(len(q), min(35000, len(q)), replace=False)
    qq = q[idx]
    dots = ax.scatter(qq[:, 1], qq[:, 2], -qq[:, 0], s=.6, depthshade=False)
    ax.set_xlabel('Across leg'); ax.set_ylabel('Across leg'); ax.set_zlabel('Along leg')
    extent = max(np.ptp(q[:, 1]), np.ptp(q[:, 2]))*1.1
    middle = (q[:, 1:].min(axis=0)+q[:, 1:].max(axis=0))/2
    ax.set_xlim(middle[0]-extent/2, middle[0]+extent/2)
    ax.set_ylim(middle[1]-extent/2, middle[1]+extent/2)
    ax.set_zlim(-hi, -lo); ax.set_box_aspect((extent, extent, length))
    ax.view_init(elev=10, azim=-65)
    ax.text(middle[0], middle[1], -lo, 'A: first end', color='#b95020')
    ax.text(middle[0], middle[1], -hi, 'B: second end', color='#b95020')
    fig.suptitle('Choose the retained region — rotate with the mouse', fontsize=15)
    fig.text(.10, .265, 'Blue = kept points; grey = removed. Orange rings = open cuts.', fontsize=11)
    s0 = Slider(fig.add_axes([.28, .205, .59, .025]), 'Remove from A (mm)',
                0., length, valinit=initial[0]-lo)
    s1 = Slider(fig.add_axes([.28, .145, .59, .025]), 'Remove from B (mm)',
                0., length, valinit=hi-initial[1])
    status = fig.text(.10, .095, '', fontsize=11)
    export = Button(fig.add_axes([.58, .025, .30, .045]), 'Export STEP / STL / PLY')
    reset = Button(fig.add_axes([.12, .025, .20, .045]), 'Reset cuts')
    rings = []
    selected = []

    def update(_=None):
        for line in rings:
            line.remove()
        rings.clear()
        a, b = lo+s0.val, hi-s1.val
        good = b-a >= 4*fit.cfg.center_step
        keep = (qq[:, 0] >= a) & (qq[:, 0] <= b)
        colors = np.empty((len(qq), 4)); colors[:] = [.72, .75, .77, .22]
        colors[keep] = [.07, .42, .65, .9]
        dots.set_facecolors(colors); dots.set_edgecolors(colors)
        if good:
            theta = np.linspace(-np.pi, np.pi, 160)
            for u in (0., 1.):
                ring = (fit.evaluate(u, theta, [a, b])-fit.center) @ fit.axes.T
                rings.append(ax.plot(ring[:, 1], ring[:, 2], -ring[:, 0],
                                      c='#e97827', lw=2)[0])
            status.set_text(f'Kept axial length: {b-a:.1f} mm. '
                            f'A removed: {s0.val:.1f}; B removed: {s1.val:.1f}.')
            status.set_color('#23485c')
        else:
            status.set_text('Cuts overlap or leave too little leg. Reduce one or both values.')
            status.set_color('#ae2525')
        fig.canvas.draw_idle()

    def accept(_):
        a, b = lo+s0.val, hi-s1.val
        if b-a >= 4*fit.cfg.center_step:
            selected.extend([a, b])
            plt.close(fig)

    s0.on_changed(update); s1.on_changed(update)
    reset.on_clicked(lambda _: (s0.reset(), s1.reset()))
    export.on_clicked(accept)
    update(); plt.show(block=True)
    if not selected:
        raise ValueError('Cut selection cancelled; no model exported.')
    return selected


def periodic_bspline_surface(grid: np.ndarray):
    """Interpolate a regular angular grid with a genuinely periodic cubic basis.

    At angular knot j, a uniform cubic periodic spline is
    (P[j-1] + 4*P[j] + P[j+1])/6. Solve this cyclic system explicitly,
    then interpolate the pole rows along the leg using a clamped cubic spline.
    This avoids the seam-local overshoot observed with OCCT's general-purpose
    chord-length surface interpolation on the supplied leg scan.
    """
    from OCP.Geom import Geom_BSplineSurface
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
    from OCP.gp import gp_Pnt
    grid = np.asarray(grid, dtype=float)
    if grid.ndim != 3 or grid.shape[2] != 3 or min(grid.shape[:2]) < 4:
        raise ValueError('CAD interpolation needs an angular-by-length-by-XYZ grid with at least four samples per direction.')
    if not np.all(np.isfinite(grid)):
        raise ValueError('CAD interpolation grid contains nonfinite coordinates.')
    nangle, nlength, _ = grid.shape
    weights = np.eye(nangle)*4.
    indices = np.arange(nangle)
    weights[indices, (indices-1) % nangle] = 1.
    weights[indices, (indices+1) % nangle] = 1.
    weights /= 6.
    angular_poles = np.linalg.solve(weights, grid.reshape(nangle, -1)).reshape(grid.shape)
    along = interpolate.make_interp_spline(
        np.linspace(0., 1., nlength), angular_poles.transpose(1, 0, 2), k=3)
    # OCCT's basis at angular knot j uses the three poles j,j+1,j+2.
    poles = np.roll(along.c.transpose(1, 0, 2), 1, axis=0)
    arr = TColgp_Array2OfPnt(1, nangle, 1, len(along.c))
    for i in range(nangle):
        for j in range(len(along.c)):
            arr.SetValue(i+1, j+1, gp_Pnt(*map(float, poles[i, j])))

    def real_array(values):
        result = TColStd_Array1OfReal(1, len(values))
        for i, value in enumerate(values):
            result.SetValue(i+1, float(value))
        return result

    def integer_array(values):
        result = TColStd_Array1OfInteger(1, len(values))
        for i, value in enumerate(values):
            result.SetValue(i+1, int(value))
        return result

    vknots, vmults = np.unique(along.t, return_counts=True)
    return Geom_BSplineSurface(
        arr, real_array(np.linspace(0., 1., nangle+1)), real_array(vknots),
        integer_array(np.ones(nangle+1, dtype=int)), integer_array(vmults),
        3, 3, True, False)


def build_cad(fit: SurfaceFit, trim, output: Path, name: str):
    import cadquery as cq
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.gp import gp_Pnt
    cfg = fit.cfg
    a = np.linspace(-np.pi, np.pi, cfg.cad_angular_samples, endpoint=False)
    u = np.linspace(0, 1, cfg.cad_length_samples)
    grid = fit.evaluate(u[None, :], a[:, None], trim)
    surface = periodic_bspline_surface(grid)
    if trim is not None:
        # OCCT's surface interpolation can leave a small end-curve residual.
        # With clamped V knots, these pole rows are the two end curves: project
        # them onto the requested cut planes so both CAD and mesh have flat rims.
        if (surface.VMultiplicity(1) != surface.VDegree()+1 or
                surface.VMultiplicity(surface.NbVKnots()) != surface.VDegree()+1):
            raise ValueError('CAD surface does not have clamped end curves.')
        for row, t in ((1, trim[0]), (surface.NbVPoles(), trim[1])):
            for i in range(1, surface.NbUPoles()+1):
                point = surface.Pole(i, row)
                xyz = np.array([point.X(), point.Y(), point.Z()])
                xyz -= (np.dot(xyz-fit.center, fit.axes[0])-t)*fit.axes[0]
                surface.SetPole(i, row, gp_Pnt(*map(float, xyz)))
    face = BRepBuilderAPI_MakeFace(surface, 1e-6).Face()
    if not BRepCheck_Analyzer(face).IsValid():
        raise ValueError('CAD surface did not pass the geometry validity check.')
    step = output/f'{name}.step'
    cq.exporters.export(cq.Shape.cast(face), str(step))
    check = cq.importers.importStep(str(step))
    if check.faces().size() != 1 or check.solids().size() != 0:
        raise ValueError('STEP reimport did not give one open surface face.')
    return surface


def sample_cad(surface, fit: SurfaceFit, trim):
    cfg = fit.cfg
    a0, a1, u0, u1 = surface.Bounds()
    angles = np.linspace(a0, a1, cfg.mesh_angular_samples, endpoint=False)
    us = np.linspace(u0, u1, cfg.mesh_length_samples)
    vertices = np.empty((len(us)*len(angles), 3))
    index = 0
    for u in us:
        for a in angles:
            p = surface.Value(float(a), float(u))
            vertices[index] = p.X(), p.Y(), p.Z()
            index += 1
    n = len(angles)
    i = np.arange(len(us)-1)[:, None]*n
    j = np.arange(n)[None, :]
    a, b = (i+j).ravel(), (i+n+j).ravel()
    c, d = (i+n+(j+1) % n).ravel(), (i+(j+1) % n).ravel()
    faces = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    triangles = vertices[faces]
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    midpoints = (triangles.mean(axis=1)-fit.center) @ fit.axes.T
    norm = cross @ fit.axes.T
    lo, hi = fit.t_range if trim is None else trim
    mid = (midpoints[:, 0] > lo+.25*(hi-lo)) & (midpoints[:, 0] < hi-.25*(hi-lo))
    t = midpoints[mid, 0]
    radial = midpoints[mid, 1:]-np.column_stack([f(t) for f in fit.centers])
    if np.median((radial*norm[mid, 1:]).sum(axis=1)) < 0:
        faces = faces[:, [0, 2, 1]]
    return vertices, faces.astype(np.int32)


def topology_checks(vertices, faces):
    e = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    edges, counts = np.unique(e, axis=0, return_counts=True)
    graph = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])),
                       shape=(len(vertices), len(vertices)))
    components = int(connected_components(graph, directed=False)[0])
    border = edges[counts == 1]
    bv = np.unique(border)
    compact = np.searchsorted(bv, border)
    bg = coo_matrix((np.ones(len(compact)), (compact[:, 0], compact[:, 1])),
                    shape=(len(bv), len(bv)))
    loops = int(connected_components(bg, directed=False)[0])
    degree_ok = bool(np.all(np.bincount(compact.ravel()) == 2))
    tri = vertices[faces]
    areas = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    if components != 1 or loops != 2 or not degree_ok or np.any(counts > 2) or areas.min() <= 1e-12:
        raise ValueError('Output mesh failed the connected-open-shell topology check.')
    return dict(vertices=len(vertices), triangles=len(faces), connected_components=components,
                boundary_loops=loops, boundary_vertices_degree_two=degree_ok,
                nonmanifold_edges=int(np.count_nonzero(counts > 2)),
                minimum_triangle_area=float(areas.min()),
                watertight=False, euler_characteristic=int(len(vertices)-len(edges)+len(faces)))


def write_meshes(vertices, faces, output: Path, name: str):
    # Binary STL and binary little-endian PLY, without a mesh processing dependency.
    tri = vertices[faces]
    normals = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    rec = np.empty(len(faces), dtype=[('normal', '<f4', (3,)), ('triangle', '<f4', (3, 3)),
                                     ('attribute', '<u2')])
    rec['normal'], rec['triangle'], rec['attribute'] = normals, tri, 0
    with (output/f'{name}.stl').open('wb') as file:
        file.write(b'Smooth open leg outer surface'.ljust(80, b' '))
        file.write(np.asarray([len(faces)], dtype='<u4').tobytes())
        file.write(rec.tobytes())
    header = ('ply\nformat binary_little_endian 1.0\n'
              f'element vertex {len(vertices)}\nproperty float x\nproperty float y\nproperty float z\n'
              f'element face {len(faces)}\nproperty list uchar int vertex_indices\nend_header\n')
    pr = np.empty(len(faces), dtype=[('count', 'u1'), ('indices', '<i4', (3,))])
    pr['count'], pr['indices'] = 3, faces
    with (output/f'{name}.ply').open('wb') as file:
        file.write(header.encode('ascii'))
        file.write(vertices.astype('<f4').tobytes())
        file.write(pr.tobytes())


def distance_check(points, vertices, faces):
    try:
        import open3d as o3d
    except ImportError as exc:
        raise ValueError('--distance-check requires optional package open3d.') from exc
    mesh = o3d.t.geometry.TriangleMesh(
        o3d.core.Tensor(vertices.astype(np.float32)), o3d.core.Tensor(faces.astype(np.int32)))
    scene = o3d.t.geometry.RaycastingScene(nthreads=4)
    scene.add_triangles(mesh)
    d = scene.compute_distance(o3d.core.Tensor(points.astype(np.float32)), nthreads=4).numpy()
    return dict(zip(('median', 'p90', 'p95', 'p99', 'maximum'),
                    map(float, np.quantile(d, [.5, .9, .95, .99, 1]))))


def preview(fit, vertices, faces, trim, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    q, cfg = fit.q, fit.cfg
    # A regular coarser tessellation is sufficient for the exported illustration.
    grid = vertices.reshape(cfg.mesh_length_samples, cfg.mesh_angular_samples, 3)[::4, ::3]
    ni, nj = grid.shape[:2]
    ii = np.arange(ni-1)[:, None]*nj
    jj = np.arange(nj)[None, :]
    aa, bb = (ii+jj).ravel(), (ii+nj+jj).ravel()
    cc, dd = (ii+nj+(jj+1) % nj).ravel(), (ii+(jj+1) % nj).ravel()
    ff = np.concatenate([np.column_stack([aa, bb, cc]), np.column_stack([aa, cc, dd])])
    loc = ((grid.reshape(-1, 3)-fit.center) @ fit.axes.T)[:, [1, 2, 0]]
    loc[:, 2] *= -1
    tris = loc[ff]
    n = np.cross(tris[:, 1]-tris[:, 0], tris[:, 2]-tris[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1)[:, None], 1e-12)
    light = np.array([.5, -.7, .5]); light /= np.linalg.norm(light)
    shade = .42+.58*np.abs(n @ light)
    colors = np.column_stack([.15*shade, .60*shade, .80*shade, np.ones(len(shade))])
    fig = plt.figure(figsize=(12, 8), facecolor='white')
    idx = np.random.default_rng(42).choice(len(q), min(30000, len(q)), replace=False)
    retained = np.ones(len(idx), bool) if trim is None else ((q[idx, 0] >= trim[0]) & (q[idx, 0] <= trim[1]))
    xy = q[:, 1:]; span_xy = np.ptp(xy, axis=0); extent = np.max(span_xy)*1.1
    mid_xy = (xy.min(axis=0)+xy.max(axis=0))/2
    lo, hi = fit.t_range
    for k, (title, azim, raw) in enumerate([
            ('Original scan / cut positions', -65, True), ('Smooth outer surface', -65, False),
            ('Original scan — reverse', 115, True), ('Surface — reverse', 115, False)]):
        ax = fig.add_subplot(2, 2, k+1, projection='3d')
        if raw:
            qq = q[idx]
            ax.scatter(qq[~retained, 1], qq[~retained, 2], -qq[~retained, 0],
                       s=.25, c='#c4cbd0', alpha=.4)
            ax.scatter(qq[retained, 1], qq[retained, 2], -qq[retained, 0],
                       s=.23, c='#365e73', alpha=.6)
            if trim is not None:
                theta = np.linspace(-np.pi, np.pi, 160)
                for u in (0., 1.):
                    ring = (fit.evaluate(u, theta, trim)-fit.center) @ fit.axes.T
                    ax.plot(ring[:, 1], ring[:, 2], -ring[:, 0], c='#dd622d', lw=1.8)
        else:
            ax.add_collection3d(Poly3DCollection(tris, facecolors=colors, edgecolor='none', antialiased=False))
        ax.set_xlim(mid_xy[0]-extent/2, mid_xy[0]+extent/2)
        ax.set_ylim(mid_xy[1]-extent/2, mid_xy[1]+extent/2)
        ax.set_zlim(-hi, -lo)
        ax.set_box_aspect((extent, extent, hi-lo))
        ax.view_init(elev=10, azim=azim); ax.set_axis_off()
        ax.set_title(title, fontsize=12, color='#173448', pad=0)
    fig.suptitle('Leg scan → smooth open outer surface', fontsize=18, color='#173448', y=.985)
    text = 'Both ends open · No inner wall or thickness'
    if trim is not None:
        text += f' · Retained axial length: {trim[1]-trim[0]:.1f} mm (assumed units)'
    fig.text(.5, .018, text, ha='center', fontsize=10, color='#425969')
    fig.subplots_adjust(left=0, right=1, top=.88, bottom=.05, wspace=-.15, hspace=.02)
    fig.savefig(path, dpi=160); plt.close(fig)


def arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('input', type=Path, nargs='?', help='ASC/XYZ/TXT/CSV/PLY point cloud')
    parser.add_argument('--output', type=Path, default=Path('leg_shell_output'))
    parser.add_argument('--name', default='Leg_Outer_Surface', help='Output filename stem')
    parser.add_argument('--scale', type=float, default=1., help='Multiply source XYZ into millimetres')
    parser.add_argument('--skiprows', type=int, default=0, help='Numeric text input: skip header lines')
    parser.add_argument('--delimiter', default=None, help='Text separator; default whitespace, or comma for CSV')
    parser.add_argument('--axis', type=float, nargs=3, metavar=('DX', 'DY', 'DZ'), help='Optional long-axis direction')
    parser.add_argument('--cut-start', type=float, help='Remove this many mm from end A (knee/top in the supplied scan)')
    parser.add_argument('--cut-end', type=float, help='Remove this many mm from end B (foot in the supplied scan)')
    parser.add_argument('--interactive', action='store_true', help='Choose two cut positions with sliders before exporting; opens a file picker when input is omitted')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--keep-length', type=float, help='Retained axial length in mm; two flat open cuts')
    group.add_argument('--trim-fractions', type=float, nargs=2, metavar=('START', 'END'), help='Keep this fraction of the full long-axis range, from 0 to 1')
    group.add_argument('--trim-axis', type=float, nargs=2, metavar=('LOW', 'HIGH'), help='Keep PCA-axis coordinates LOW..HIGH relative to the input centroid')
    parser.add_argument('--center-fraction', type=float, default=.5, help='Centre for --keep-length, as fraction of full long-axis range')
    parser.add_argument('--bin-length', type=float, default=2.5, help='Longitudinal median-bin width in mm')
    parser.add_argument('--center-step', type=float, default=5., help='Centerline slice spacing in mm')
    parser.add_argument('--smooth-length', type=float, default=2.75, help='Longitudinal Gaussian sigma in mm')
    parser.add_argument('--smooth-angle', type=float, default=1.8, help='Angular Gaussian sigma in degrees')
    parser.add_argument('--outlier-distance', type=float, default=4., help='Reject radial residuals above this mm threshold')
    parser.add_argument('--mesh-angular', type=int, default=360, help='Mesh samples around circumference')
    parser.add_argument('--mesh-length', type=int, default=601, help='Mesh samples along length')
    parser.add_argument('--no-preview', action='store_true')
    parser.add_argument('--distance-check', action='store_true', help='Optional exact point-to-mesh distances; requires open3d')
    parser.add_argument('--overwrite', action='store_true', help='Allow replacing this model in an existing output folder')
    return parser.parse_args(argv)


def main(argv=None):
    args = arguments(argv)
    if args.input is None:
        if not args.interactive:
            raise ValueError('Specify an input file, or use --interactive for a file picker.')
        from tkinter import Tk, filedialog
        root = Tk(); root.withdraw()
        filename = filedialog.askopenfilename(title='Choose a leg point cloud',
            filetypes=[('Point clouds', '*.asc *.ply *.xyz *.txt *.csv'), ('All files', '*.*')])
        root.destroy()
        if not filename:
            raise ValueError('No input file selected.')
        args.input = Path(filename)
    if args.scale <= 0 or min(args.bin_length, args.center_step, args.outlier_distance) <= 0:
        raise ValueError('Scale, bin length, center step and outlier distance must be positive.')
    if args.smooth_length < 0 or args.smooth_angle < 0:
        raise ValueError('Smoothing values must be nonnegative.')
    if not 0 <= args.center_fraction <= 1 or args.mesh_angular < 24 or args.mesh_length < 20:
        raise ValueError('Invalid center fraction or mesh sampling count.')
    if Path(args.name).name != args.name or any(c in args.name for c in '/\\:'):
        raise ValueError('--name must be a filename stem, not a path.')
    if not args.input.is_file():
        raise ValueError(f'Input file does not exist: {args.input}')
    if args.distance_check:
        if importlib.util.find_spec('open3d') is None:
            raise ValueError('Install optional open3d before using --distance-check.')
    output = args.output.resolve()
    stem = args.name
    targets = [output/f'{stem}.{ext}' for ext in ('step', 'stl', 'ply')]
    if any(p.exists() for p in targets) and not args.overwrite:
        raise ValueError('Output files already exist. Choose another --output or use --overwrite.')
    cfg = Settings(bin_length=args.bin_length, center_step=args.center_step,
                   smooth_length=args.smooth_length, smooth_angle_deg=args.smooth_angle,
                   outlier_distance=args.outlier_distance,
                   mesh_angular_samples=args.mesh_angular, mesh_length_samples=args.mesh_length)
    print('1/5 Reading point cloud...', flush=True)
    p, input_rows = load_points(args.input, args.scale, args.skiprows, args.delimiter)
    print(f'2/5 Fitting {len(p):,} points...', flush=True)
    fit = SurfaceFit(p, cfg, args.axis)
    trim = choose_trim(args, fit)
    if args.interactive:
        trim = interactive_trim(fit, trim)
    if trim is not None:
        print(f'    Flat cuts: {trim[0]:.3f} to {trim[1]:.3f}; length {trim[1]-trim[0]:.3f} mm', flush=True)
        if trim[0] < np.max(fit.low) or trim[1] > np.min(fit.high):
            print('    NOTE: at least one cut reaches an incompletely scanned circumference.', flush=True)
    output.mkdir(parents=True, exist_ok=True)
    print('3/5 Exporting periodic CAD surface...', flush=True)
    surface = build_cad(fit, trim, output, stem)
    print('4/5 Exporting and checking open mesh...', flush=True)
    vertices, faces = sample_cad(surface, fit, trim)
    checks = topology_checks(vertices, faces)
    if trim is not None:
        rows = vertices.reshape(cfg.mesh_length_samples, cfg.mesh_angular_samples, 3)
        errors = [float(np.max(np.abs((rows[i]-fit.center) @ fit.axes[0]-t)))
                  for i, t in ((0, trim[0]), (-1, trim[1]))]
        checks['cut_plane_max_errors_mm'] = errors
        if max(errors) > .001:
            raise ValueError('CAD mesh end curves do not lie on the requested cut planes.')
    write_meshes(vertices, faces, output, stem)
    fit.save(output/f'{stem}_Fit.npz')
    distances = None
    if args.distance_check:
        mask = np.ones(len(p), bool) if trim is None else ((fit.q[:, 0] >= trim[0]) & (fit.q[:, 0] <= trim[1]))
        distances = distance_check(p[mask], vertices, faces)
    print('5/5 Writing settings, notes and preview...', flush=True)
    if not args.no_preview:
        preview(fit, vertices, faces, trim, output/f'{stem}_Preview.png')
    versions = {}
    for package in ('numpy', 'scipy', 'cadquery', 'cadquery-ocp', 'matplotlib', 'plyfile'):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            pass
    report = dict(tool_version=__version__,
                  cad_interpolation='explicit_uniform_periodic_cubic_tensor_product',
                  created_utc=datetime.now(timezone.utc).isoformat(),
                  input_filename=args.input.name, input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
                  input_rows=input_rows, finite_points=len(p),
                  settings=asdict(cfg), scale_to_mm=args.scale, physical_units_confirmed=False,
                  center=fit.center.tolist(), axes=fit.axes.tolist(),
                  scan_axis_range=fit.t_range, cuts_axis=trim,
                  removed_from_end_A_mm=None if trim is None else trim[0]-fit.t_range[0],
                  removed_from_end_B_mm=None if trim is None else fit.t_range[1]-trim[1],
                  retained_axial_length_mm=None if trim is None else trim[1]-trim[0],
                  source_points_rejected_radially=int((~fit.inliers).sum()),
                  populated_radial_bin_fraction=fit.bin_coverage,
                  output_bounds=[vertices.min(axis=0).tolist(), vertices.max(axis=0).tolist()],
                  topology=checks, step_valid=True, step_faces=1, step_solids=0,
                  scan_to_mesh_distances_mm=distances, python_version=sys.version.split()[0],
                  dependency_versions=versions,
                  uncertainty='Interpolated regions are unmeasured; deviation is not independent scanner accuracy.')
    if trim is not None:
        report['cut_planes'] = [dict(origin=(fit.center+t*fit.axes[0]).tolist(),
                                     normal=fit.axes[0].tolist()) for t in trim]
    (output/f'{stem}_Settings.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    note = ('Smooth outer surface reconstructed from '+args.input.name+'\n\n'
            'STEP: periodic cubic B-spline CAD surface, one face, no solids.\n'
            'STL/PLY: mesh of that surface. Both ends are open. No wall thickness or inner wall.\n'
            'The surface interpolates small scan gaps and approximates the measured points.\n'
            'Input normals are not needed by this radial-fit method.\n'
            'Units: coordinates are multiplied by --scale; STEP assumes mm. Verify a known size.\n'
            'Cut positions, source hash, topology and smoothing parameters are in Settings.json.\n'
            'If --distance-check was not used, point-to-mesh distances were not calculated.\n'
            'This is a geometry reconstruction, not a validated prosthetic fit or printable solid.\n')
    if trim is not None:
        note += f'\nTwo flat open cuts; retained axial length {trim[1]-trim[0]:.3f} mm.\n'
    (output/f'{stem}_Notes.txt').write_text(note, encoding='utf-8')
    print(f'Done: {output}\n{checks["triangles"]:,} triangles; 2 open boundary loops.', flush=True)
    return report


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, ImportError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(2)
