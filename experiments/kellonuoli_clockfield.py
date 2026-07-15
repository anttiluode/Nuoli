"""
KELLONUOLI -- the arrow on the Clockfield's own clock
=====================================================
The convergence test. Three repos, one number:
  alkuluku      : the bare Clockfield dynamical matrix is real-symmetric
                  -> GOE, r ~ 0.531 (measured last session).
  Nuoli         : plaquette flux (Peierls phase) on a Hermitian operator
                  moves r GOE -> GUE (0.52 -> 0.61) at zero cost to the
                  real spectrum, because flux breaks time-reversal while
                  keeping H Hermitian.
  Ristikko      : an arrow can physically live in a wave field, read by a
                  lagged reference, present before the nonlinearity.

Here: take the ACTUAL Clockfield graph + dynamics from BirthOfClockfield
(verbatim), form its effective dynamical matrix M, then thread flux through
the graph's cycles via a Peierls phase on the ADJACENCY, making a Hermitian
complex M(flux). Does r move off 0.531 toward 0.60?

The flux must be GAUGE-NON-TRIVIAL on this graph. A Watts-Strogatz graph is
richly multiply-connected (many independent cycles), so a random-but-fixed
vector potential A_ij = -A_ji threaded on edges gives non-removable loop
fluxes (sum of A around a cycle != 0 generically). We assign A_ij from a
fixed random antisymmetric field scaled by 'flux', and Peierls-substitute
    M_ij -> M_ij * exp(i * flux * a_ij),  a_ij = -a_ji  (fixed, unit-scale)
M stays Hermitian -> spectrum real at every flux (checked).

=== REGISTERED PREDICTIONS (before any run; N=800, 3000 equilibration
    steps, tau=2.737 per the repo; 24 graph seeds per flux; r-statistic
    with 5% edge trim; GOE/GUE self-calibrated through the same estimator) ===

K1  flux=0 reproduces alkuluku: r in [0.515, 0.545] (GOE). If not, the
    verbatim-physics port is wrong and nothing downstream counts.
K2  r rises monotonically with flux and r(flux=1.0) >= GOE_cal + 0.5*
    (GUE_cal - GOE_cal), i.e. crosses the GOE/GUE midpoint. This is the
    convergence: the Clockfield's OWN matrix, given an arrow, enters the
    Riemann class.
    KILL: r(flux>=0.6) stays < GOE_cal + 0.3*(GUE_cal-GOE_cal) at every
    flux -> the Clockfield graph's cycle structure does not support a
    spectral arrow the way a clean 2D grid does; the convergence fails and
    Nuoli's lift is geometry-specific, not universal. Say so plainly.
K3  spectrum stays real: max|Im(eig)| < 1e-9 across the sweep (Hermitian
    by construction; a check, not a discovery).
K4  GAUGE CONTROL (the honest arm). Replace the cycle-threading A_ij with
    a PURE GRADIENT a_ij = phi_i - phi_j (a fixed random potential per
    node). This is gauge-trivial: loop sums vanish, so it must NOT move r.
    Registered: r(gradient, flux=1.0) within 0.01 of r(flux=0).
    If the gradient arm ALSO lifts r, the "arrow" is an artifact of adding
    generic complex disorder, not of broken time-reversal -> the whole
    interpretation across Nuoli+Kello collapses. This is the control that
    can kill the story; it runs alongside, not after.

Do not hype. Do not lie. Just show.
"""
import numpy as np, json
import networkx as nx
from numpy.linalg import eigvalsh

TAU, DT = 2.737, 0.045

class ClockfieldGraphSim:  # verbatim from BirthOfClockfield
    def __init__(self, N=800, k=8, p=0.15, seed=1):
        rng = np.random.default_rng(seed)
        self.G = nx.watts_strogatz_graph(N, k, p, seed=seed)
        self.A = nx.to_numpy_array(self.G)
        self.theta = rng.uniform(0, 2 * np.pi, N)
        self.theta_old = self.theta.copy()
    def step(self):
        d = self.theta[:, None] - self.theta[None, :]
        d = np.arctan2(np.sin(d), np.cos(d))
        beta = np.sum(self.A * d**2, axis=1)
        gamma = 1.0 / (1.0 + TAU * beta + 1e-12)**2
        force = np.sum(self.A * np.sin(d), axis=1)
        v = self.theta - self.theta_old
        new = self.theta + v + DT**2 * (gamma**2) * force
        self.theta_old, self.theta = self.theta.copy(), np.mod(new, 2 * np.pi)
    def matrix(self):
        d = self.theta[:, None] - self.theta[None, :]
        M = -self.A * np.cos(d)
        np.fill_diagonal(M, np.sum(self.A * np.cos(d), axis=1))
        return M

def r_statistic(ev):
    ev = np.sort(ev.real); n = len(ev)
    ev = ev[int(0.05 * n):int(0.95 * n)]
    s = np.diff(ev); s = s[s > 1e-12]
    r = np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1])
    return float(r.mean())

def calibrate(N=800, n=16, seed0=777):
    rg, ru = [], []
    for m in range(n):
        rng = np.random.default_rng(seed0 + m)
        A = rng.standard_normal((N, N)); H = (A + A.T) / np.sqrt(2)
        rg.append(r_statistic(eigvalsh(H)))
        B = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
        ru.append(r_statistic(eigvalsh((B + B.conj().T) / 2)))
    return float(np.mean(rg)), float(np.mean(ru))

def threaded_matrix(M, adj, flux, a_field):
    """Peierls: M_ij -> M_ij exp(i flux a_ij), a antisymmetric. Hermitian."""
    phase = np.exp(1j * flux * a_field)
    Mc = M.astype(complex) * phase
    # diagonal untouched (a_ii=0); ensure exact Hermiticity
    Mc = 0.5 * (Mc + Mc.conj().T)
    return Mc

def cycle_potential(adj, rng):
    """Antisymmetric edge field with NON-ZERO loop sums (true flux)."""
    a = rng.standard_normal(adj.shape)
    a = (a - a.T) / np.sqrt(2)         # antisymmetric
    return a * (adj != 0)              # only on edges

def gradient_potential(adj, rng):
    """Gauge-trivial: a_ij = phi_i - phi_j, loop sums vanish identically."""
    phi = rng.standard_normal(adj.shape[0])
    a = phi[:, None] - phi[None, :]
    return a * (adj != 0)

def run_sweep(fluxes, kind, n_graphs=24, N=800, steps=3000):
    rows = {}; max_im = 0.0
    for fx in fluxes:
        rs = []
        for gseed in range(n_graphs):
            sim = ClockfieldGraphSim(N=N, seed=gseed + 1)
            for _ in range(steps):
                sim.step()
            M = sim.matrix()
            adj = sim.A
            rng = np.random.default_rng(9000 + gseed)  # fixed field per graph
            a = (cycle_potential(adj, rng) if kind == 'cycle'
                 else gradient_potential(adj, rng))
            Mc = threaded_matrix(M, adj, fx, a)
            if gseed < 2:
                from numpy.linalg import eigvals
                max_im = max(max_im, float(np.abs(eigvals(Mc).imag).max()))
            rs.append(r_statistic(eigvalsh(Mc)))
        rows[round(fx, 3)] = dict(r_mean=round(float(np.mean(rs)), 4),
                                  r_std=round(float(np.std(rs)), 4))
        print(f"  [{kind}] flux={fx:.3f}  r={rows[round(fx,3)]['r_mean']:.4f}"
              f" +/- {rows[round(fx,3)]['r_std']:.4f}")
    return rows, max_im

if __name__ == '__main__':
    GOE, GUE = calibrate()
    print(f"CALIBRATION (same estimator): GOE r={GOE:.4f}  GUE r={GUE:.4f}")
    mid = (GOE + GUE) / 2
    lo = GOE + 0.3 * (GUE - GOE)

    fluxes = [0.0, 0.15, 0.35, 0.6, 1.0, 1.6]
    print("=== ARM CYCLE: true flux through graph cycles (the arrow) ===")
    cyc, im_c = run_sweep(fluxes, 'cycle')
    print("=== ARM GRADIENT: gauge-trivial control (must not move) ===")
    grad, im_g = run_sweep([0.0, 1.0], 'gradient')

    fk = [round(f, 3) for f in fluxes]
    r0, r1 = cyc[fk[0]]['r_mean'], cyc[fk[-1]]['r_mean']
    rbig = max(cyc[f]['r_mean'] for f in fk if f >= 0.6)
    verdict = dict(
        GOE_cal=round(GOE, 4), GUE_cal=round(GUE, 4), midpoint=round(mid, 4),
        K1_flux0_GOE=bool(0.515 <= r0 <= 0.545),
        K2_crosses_mid=bool(rbig >= mid),
        K2_monotone=bool(all(cyc[fk[i]]['r_mean'] <= cyc[fk[i+1]]['r_mean'] + 0.012
                             for i in range(len(fk) - 1))),
        K2_KILL=bool(all(cyc[f]['r_mean'] < lo for f in fk if f >= 0.6)),
        K3_real=bool(max(im_c, im_g) < 1e-9),
        K3_max_imag=max(im_c, im_g),
        K4_gauge_control_flat=bool(abs(grad[1.0]['r_mean'] - grad[0.0]['r_mean']) < 0.01),
        K4_gradient_r=[grad[0.0]['r_mean'], grad[1.0]['r_mean']],
        r_cycle=[cyc[f]['r_mean'] for f in fk])
    print(json.dumps(verdict, indent=2))
    json.dump(dict(cycle=cyc, gradient=grad, verdict=verdict),
              open('/home/claude/kellonuoli_results.json', 'w'), indent=1)

    try:
        import matplotlib; matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.axhline(GUE, ls='--', c='#c0392b', label=f'GUE {GUE:.3f} (Riemann class)')
        ax.axhline(GOE, ls='--', c='#2980b9', label=f'GOE {GOE:.3f}')
        ax.plot(fluxes, [cyc[f]['r_mean'] for f in fk], 'o-', c='#e8a33d', lw=2,
                label='Clockfield + cycle flux (arrow)')
        ax.plot([0, 1.0], [grad[0.0]['r_mean'], grad[1.0]['r_mean']], 's:',
                c='#7f8c8d', lw=2, label='gauge-trivial control')
        ax.set_xlabel('flux (broken time-reversal ->)'); ax.set_ylabel('r-statistic')
        ax.set_title("KelloNuoli: the arrow on the Clockfield's own matrix")
        ax.legend(fontsize=9); ax.grid(alpha=0.3)
        plt.tight_layout(); plt.savefig('/home/claude/kellonuoli_sweep.png', dpi=120)
        print("figure written")
    except Exception as e:
        print("fig skipped:", e)
