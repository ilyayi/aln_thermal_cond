"""Steady 3D finite-volume heat conduction on a rectilinear (nonuniform) grid.

Geometry = ordered list of boxes painted with (kx, ky, kz); later boxes win.
Sources = boxes with a total power (W) spread by volume.  Top/bottom faces are
convective (h, T_inf); side faces adiabatic (so x=0 / y=0 act as symmetry planes).
Solver: PETSc CG + hypre BoomerAMG if petsc4py is importable, else scipy.
"""
from __future__ import annotations

import math
import numpy as np
import scipy.sparse as sp


def axis_edges(breaks, hmax_fn):
    """Edges containing every breakpoint; interval [a,b] split into ceil((b-a)/hmax) cells."""
    b = np.unique(np.round(np.asarray(breaks, float), 12))
    out = [b[0]]
    for a, c in zip(b[:-1], b[1:]):
        n = max(1, math.ceil((c - a) / hmax_fn(0.5 * (a + c)) - 1e-9))
        out.extend(np.linspace(a, c, n + 1)[1:])
    return np.array(out)


class Model:
    def __init__(self, xe, ye, ze):
        self.xe, self.ye, self.ze = map(np.asarray, (xe, ye, ze))
        self.xc = 0.5 * (self.xe[1:] + self.xe[:-1])
        self.yc = 0.5 * (self.ye[1:] + self.ye[:-1])
        self.zc = 0.5 * (self.ze[1:] + self.ze[:-1])
        self.dx, self.dy, self.dz = np.diff(self.xe), np.diff(self.ye), np.diff(self.ze)
        self.shape = (len(self.dx), len(self.dy), len(self.dz))
        self.k = np.zeros(self.shape + (3,))
        self.mat = np.full(self.shape, -1, dtype=np.int16)
        self.mat_names: list[str] = []
        self.q = np.zeros(self.shape)          # W per cell
        self.tags: dict[str, np.ndarray] = {}  # name -> bool mask
        self.rc = np.full(self.shape, RC_DEFAULT)  # volumetric heat capacity J/m3K
        self.tbr: dict[tuple[str, str], float] = {}  # (mat_a, mat_b) -> interface conductance W/m2K

    def _mask(self, x0, x1, y0, y1, z0, z1):
        mx = (self.xc > x0) & (self.xc < x1)
        my = (self.yc > y0) & (self.yc < y1)
        mz = (self.zc > z0) & (self.zc < z1)
        return mx[:, None, None] & my[None, :, None] & mz[None, None, :]

    def _slices(self, x0, x1, y0, y1, z0, z1):
        """Same cells as _mask (open box on cell centres) as index slices; axes are sorted."""
        def sl(c, a, b):
            return slice(int(np.searchsorted(c, a, "right")), int(np.searchsorted(c, b, "left")))
        return sl(self.xc, x0, x1), sl(self.yc, y0, y1), sl(self.zc, z0, z1)

    def paint(self, box, k, name, tag=None, rc=None):
        s = self._slices(*box)
        kk = (k, k, k) if np.isscalar(k) else k
        self.k[s] = kk
        self.rc[s] = rc if rc is not None else rc_for(name)
        if name not in self.mat_names:
            self.mat_names.append(name)
        self.mat[s] = self.mat_names.index(name)
        if not tag:
            return s
        m = self._mask(*box)
        if tag:
            self.tags[tag] = self.tags.get(tag, np.zeros(self.shape, bool)) | m
        return m

    def source(self, box, watts, tag=None):
        sx, sy, sz = self._slices(*box)
        v = (self.dx[sx, None, None] * self.dy[None, sy, None] * self.dz[None, None, sz])
        if v.sum() <= 0 or watts == 0:
            return
        self.q[sx, sy, sz] += watts * v / v.sum()
        m = self._mask(*box) if tag else None
        if tag:
            self.tags.setdefault("src:" + tag, np.zeros(self.shape, bool))
            self.tags["src:" + tag] |= m

    # ------------------------------------------------------------------ solve
    def assemble(self, h_top, t_top, h_bot, t_bot, q=None):
        if (self.mat < 0).any():
            raise ValueError(f"{(self.mat < 0).sum()} unpainted cells")
        nx, ny, nz = self.shape
        N = nx * ny * nz
        idx = np.arange(N).reshape(self.shape)
        dx, dy, dz = self.dx, self.dy, self.dz
        kx, ky, kz = self.k[..., 0], self.k[..., 1], self.k[..., 2]
        rows, cols, vals = [], [], []
        diag = np.zeros(self.shape)
        pairs = [(self.mat_names.index(a), self.mat_names.index(b), G) for (a, b), G in self.tbr.items()
                 if a in self.mat_names and b in self.mat_names]

        def add_tbr(R, ma, mb):
            for ia, ib, Gi in pairs:
                sel = ((ma == ia) & (mb == ib)) | ((ma == ib) & (mb == ia))
                R[sel] += 1.0 / Gi
            return R

        def link(G, a, b):
            rows.extend([a.ravel(), b.ravel()])
            cols.extend([b.ravel(), a.ravel()])
            vals.extend([-G.ravel(), -G.ravel()])

        # x links
        A = (dy[:, None] * dz[None, :])[None]
        R = dx[:-1, None, None] / (2 * kx[:-1]) + dx[1:, None, None] / (2 * kx[1:])
        R = add_tbr(R, self.mat[:-1], self.mat[1:])
        G = A / R
        diag[:-1] += G; diag[1:] += G
        link(G, idx[:-1], idx[1:])
        # y links
        A = (dx[:, None] * dz[None, :])[:, None, :]
        R = dy[None, :-1, None] / (2 * ky[:, :-1]) + dy[None, 1:, None] / (2 * ky[:, 1:])
        R = add_tbr(R, self.mat[:, :-1], self.mat[:, 1:])
        G = A / R
        diag[:, :-1] += G; diag[:, 1:] += G
        link(G, idx[:, :-1], idx[:, 1:])
        # z links
        A = (dx[:, None] * dy[None, :])[:, :, None]
        R = dz[None, None, :-1] / (2 * kz[:, :, :-1]) + dz[None, None, 1:] / (2 * kz[:, :, 1:])
        R = add_tbr(R, self.mat[:, :, :-1], self.mat[:, :, 1:])
        G = A / R
        diag[:, :, :-1] += G; diag[:, :, 1:] += G
        link(G, idx[:, :, :-1], idx[:, :, 1:])
        # convective faces
        Axy = dx[:, None] * dy[None, :]
        Gt = Axy / (dz[-1] / (2 * kz[:, :, -1]) + 1.0 / h_top)
        Gb = Axy / (dz[0] / (2 * kz[:, :, 0]) + 1.0 / h_bot)
        diag[:, :, -1] += Gt
        diag[:, :, 0] += Gb
        rhs = (self.q if q is None else q).copy()
        rhs[:, :, -1] += Gt * t_top
        rhs[:, :, 0] += Gb * t_bot
        rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
        M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(N, N))
        self._bc = (Gt, Gb, t_top, t_bot)
        return M, rhs.ravel()

    def solve(self, h_top, t_top, h_bot, t_bot, q_list=None, rtol=1e-10):
        """Solve for self.q (or each array in q_list, sharing one factorised operator)."""
        M, rhs0 = self.assemble(h_top, t_top, h_bot, t_bot)
        rhss = [rhs0] if q_list is None else [self.assemble(h_top, t_top, h_bot, t_bot, q)[1]
                                               for q in q_list]
        sols = _solve(M, rhss, rtol)
        out = [s.reshape(self.shape) for s in sols]
        return out[0] if q_list is None else out

    def heat_out(self, T):
        Gt, Gb, tt, tb = self._bc
        return float((Gt * (T[:, :, -1] - tt)).sum()), float((Gb * (T[:, :, 0] - tb)).sum())


    # -------------------------------------------------------------- transient
    def transient(self, h_top, t_top, h_bot, t_bot, T0, steps, q_of_t=None, on_step=None, rtol=1e-9):
        """Implicit Euler.  steps = list of (dt, n): n steps of size dt each (operator reused
        while dt is constant).  q_of_t(t) -> source array (default self.q).  on_step(t, T)."""
        M, _ = self.assemble(h_top, t_top, h_bot, t_bot)
        C = (self.rc * self.dx[:, None, None] * self.dy[None, :, None] * self.dz[None, None, :]).ravel()
        Gt, Gb, tt, tb = self._bc
        bc = np.zeros(self.shape)
        bc[:, :, -1] += Gt * tt
        bc[:, :, 0] += Gb * tb
        bc = bc.ravel()
        T = np.asarray(T0, float).ravel().copy() if np.ndim(T0) else np.full(M.shape[0], float(T0))
        t = 0.0
        if on_step:
            on_step(t, T.reshape(self.shape))
        for dt, n in steps:
            S = _Solver(M + sp.diags(C / dt), rtol)
            for _ in range(n):
                t += dt
                q = (self.q if q_of_t is None else q_of_t(t)).ravel()
                T = S.solve(C / dt * T + q + bc, x0=T)
                if on_step:
                    on_step(t, T.reshape(self.shape))
        return T.reshape(self.shape)


RC_DEFAULT = 1.7e6
RC = {  # rho*c, J/m3K; matched by name prefix in rc_for()
    "air": 1.2e3, "cu": 3.45e6, "lid": 3.45e6, "shim": 3.45e6, "si": 1.66e6, "gpu_si": 1.66e6,
    "hbm_core": 1.66e6, "hbm_base": 1.66e6, "interposer": 1.66e6, "soc_si": 1.66e6, "mem_die": 1.66e6,
    "sio2": 1.6e6, "aln": 2.4e6, "sicn": 2.1e6, "mold": 1.6e6, "tim": 2.5e6, "substrate": 2.0e6,
    "plate": 3.45e6,
}


def rc_for(name):
    n = name.lower()
    best = ""
    for key in RC:
        if n.startswith(key) and len(key) > len(best):
            best = key
    return RC[best] if best else RC_DEFAULT


class _Solver:
    """One operator, many right-hand sides (PETSc CG+BoomerAMG, scipy LU fallback)."""

    def __init__(self, M, rtol=1e-10):
        self.rtol = rtol
        try:
            from petsc4py import PETSc
        except ImportError:
            PETSc = None
        self.PETSc = PETSc
        if PETSc is None:
            import scipy.sparse.linalg as spl
            self.lu = spl.splu(M.tocsc())
            return
        M = M.tocsr()
        A = PETSc.Mat().createAIJ(size=M.shape, csr=(M.indptr.astype(PETSc.IntType),
                                                     M.indices.astype(PETSc.IntType), M.data))
        A.assemble()
        ksp = PETSc.KSP().create()
        ksp.setOperators(A)
        ksp.setType("cg")
        pc = ksp.getPC(); pc.setType("hypre")
        opts = PETSc.Options()
        opts["pc_hypre_type"] = "boomeramg"
        opts["pc_hypre_boomeramg_strong_threshold"] = 0.5
        opts["pc_hypre_boomeramg_coarsen_type"] = "HMIS"
        opts["pc_hypre_boomeramg_interp_type"] = "ext+i"
        ksp.setTolerances(rtol=rtol, max_it=2000)
        ksp.setFromOptions()
        self.A, self.ksp = A, ksp

    def solve(self, b, x0=None):
        if self.PETSc is None:
            return self.lu.solve(b)
        bb = self.PETSc.Vec().createWithArray(np.ascontiguousarray(b, float).copy())
        x = bb.duplicate()
        if x0 is not None:
            x.setArray(np.asarray(x0, float))
            self.ksp.setInitialGuessNonzero(True)
        self.ksp.solve(bb, x)
        if self.ksp.getConvergedReason() <= 0:
            raise RuntimeError(f"KSP diverged reason={self.ksp.getConvergedReason()}")
        return x.getArray().copy()


def _solve(M, rhss, rtol):
    try:
        from petsc4py import PETSc
    except ImportError:
        PETSc = None
    if PETSc is None:
        import scipy.sparse.linalg as spl
        lu = spl.splu(M.tocsc())
        return [lu.solve(b) for b in rhss]
    M = M.tocsr()
    A = PETSc.Mat().createAIJ(size=M.shape, csr=(M.indptr.astype(PETSc.IntType),
                                                 M.indices.astype(PETSc.IntType), M.data))
    A.assemble()
    ksp = PETSc.KSP().create()
    ksp.setOperators(A)
    ksp.setType("cg")
    pc = ksp.getPC(); pc.setType("hypre")
    opts = PETSc.Options()
    opts["pc_hypre_type"] = "boomeramg"
    opts["pc_hypre_boomeramg_strong_threshold"] = 0.5
    opts["pc_hypre_boomeramg_coarsen_type"] = "HMIS"
    opts["pc_hypre_boomeramg_interp_type"] = "ext+i"
    ksp.setTolerances(rtol=rtol, max_it=2000)
    ksp.setFromOptions()
    out = []
    for b in rhss:
        bb = PETSc.Vec().createWithArray(b.copy())
        x = bb.duplicate()
        ksp.solve(bb, x)
        if ksp.getConvergedReason() <= 0:
            raise RuntimeError(f"KSP diverged reason={ksp.getConvergedReason()} it={ksp.getIterationNumber()}")
        out.append(x.getArray().copy())
    return out
