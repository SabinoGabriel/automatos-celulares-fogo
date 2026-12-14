"""
Propagação de fogo em grade: autômato celular de percolação (incêndio florestal).

Estados: 0 = vazio, 1 = árvore, 2 = em chamas, 3 = queimada.
Regra: uma árvore passa a "em chamas" se ao menos um vizinho está em chamas;
uma célula em chamas vira "queimada" no passo seguinte. Atualização síncrona.
Vizinhanças: von Neumann (4) e Moore (8).

Uso:  python forest_fire_ca.py
Gera as figuras em ./figs e imprime os números usados no artigo.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.ndimage import convolve

EMPTY, TREE, FIRE, BURNT = 0, 1, 2, 3

KERNELS = {
    "von Neumann": np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]),
    "Moore": np.array([[1, 1, 1], [1, 0, 1], [1, 1, 1]]),
}


def init_grid(L, p, rng):
    """Floresta aleatória com densidade p; coluna 0 em chamas (frente de fogo)."""
    grid = np.where(rng.random((L, L)) < p, TREE, EMPTY).astype(np.int8)
    grid[:, 0] = np.where(grid[:, 0] == TREE, FIRE, grid[:, 0])
    return grid


def step(grid, kernel):
    """Um passo síncrono do autômato."""
    burning_neighbors = convolve((grid == FIRE).astype(np.int8), kernel,
                                 mode="constant", cval=0)
    new = grid.copy()
    new[grid == FIRE] = BURNT
    new[(grid == TREE) & (burning_neighbors > 0)] = FIRE
    return new


def run(L, p, neighborhood="von Neumann", seed=None, record=False):
    """Roda até o fogo extinguir. Devolve (frac. queimada, atravessou?, passos, snapshots)."""
    rng = np.random.default_rng(seed)
    kernel = KERNELS[neighborhood]
    grid = init_grid(L, p, rng)
    n_trees = max(int((grid != EMPTY).sum()), 1)
    snaps = [grid.copy()] if record else []
    t = 0
    while (grid == FIRE).any():
        grid = step(grid, kernel)
        t += 1
        if record:
            snaps.append(grid.copy())
    burnt = (grid == BURNT)
    crossed = bool(burnt[:, -1].any())
    return burnt.sum() / n_trees, crossed, t, snaps


def sweep(L, ps, neighborhood, n_runs, seed0=0):
    """Média sobre n_runs de: P(percolar), fração queimada, duração."""
    P, F, T = [], [], []
    for i, p in enumerate(ps):
        res = [run(L, p, neighborhood, seed=seed0 + 1000 * i + k) for k in range(n_runs)]
        P.append(np.mean([r[1] for r in res]))
        F.append(np.mean([r[0] for r in res]))
        T.append(np.mean([r[2] for r in res]))
    return np.array(P), np.array(F), np.array(T)


def estimate_pc(ps, P):
    """p em que P(percolar) cruza 0,5 (interpolação linear)."""
    idx = np.where(P >= 0.5)[0]
    if len(idx) == 0 or idx[0] == 0:
        return np.nan
    i = idx[0]
    return ps[i - 1] + (0.5 - P[i - 1]) * (ps[i] - ps[i - 1]) / (P[i] - P[i - 1])


def fig_snapshots(path):
    cmap = ListedColormap(["#f5f1e6", "#2e7d32", "#e65100", "#37474f"])
    ps = [0.45, 0.59, 0.75]
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.6))
    for ax, p in zip(axes, ps):
        frac, crossed, t, snaps = run(200, p, "von Neumann", seed=7, record=True)
        ax.imshow(snaps[-1], cmap=cmap, vmin=0, vmax=3, interpolation="nearest")
        ax.set_title(f"p = {p:.2f}  (queimou {100*frac:.0f}%)", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_percolation(path, ps, results, pcs):
    fig, ax = plt.subplots(figsize=(6, 4))
    for L, (P, _, _) in results["von Neumann"].items():
        ax.plot(ps, P, "o-", ms=3, label=f"L = {L}")
    ax.axvline(0.5927, ls="--", c="k", lw=0.8, label="$p_c$ (sítios, quadrada) ≈ 0,593")
    ax.set_xlabel("densidade de árvores p")
    ax.set_ylabel("probabilidade de o fogo atravessar a grade")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_burnt_time(path, ps, results):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    L = max(results["von Neumann"])
    _, F, T = results["von Neumann"][L]
    axes[0].plot(ps, F, "o-", ms=3, c="#2e7d32")
    axes[0].axvline(0.5927, ls="--", c="k", lw=0.8)
    axes[0].set_xlabel("p"); axes[0].set_ylabel("fração de árvores queimadas")
    axes[1].plot(ps, T, "o-", ms=3, c="#e65100")
    axes[1].axvline(0.5927, ls="--", c="k", lw=0.8)
    axes[1].set_xlabel("p"); axes[1].set_ylabel("duração do incêndio (passos)")
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_neighborhood(path, ps, results):
    fig, ax = plt.subplots(figsize=(6, 4))
    L = 100
    for nb, c in (("von Neumann", "#1565c0"), ("Moore", "#c62828")):
        P = results[nb][L][0]
        ax.plot(ps, P, "o-", ms=3, c=c, label=nb)
    ax.set_xlabel("densidade de árvores p")
    ax.set_ylabel("probabilidade de o fogo atravessar")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    ps = np.round(np.arange(0.30, 0.801, 0.02), 3)
    results = {"von Neumann": {}, "Moore": {}}
    pcs = {}
    for nb in results:
        for L in (50, 100, 200):
            if nb == "Moore" and L != 100:
                continue
            P, F, T = sweep(L, ps, nb, n_runs=40 if L < 200 else 25)
            results[nb][L] = (P, F, T)
            pcs[(nb, L)] = estimate_pc(ps, P)
            print(f"{nb:12s} L={L:3d}  p_c(P=0,5) ≈ {pcs[(nb, L)]:.3f}")

    fig_snapshots("figs/fig1_snapshots.png")
    fig_percolation("figs/fig2_percolacao.png", ps, results, pcs)
    fig_burnt_time("figs/fig3_queimada_duracao.png", ps, results)
    fig_neighborhood("figs/fig4_vizinhanca.png", ps, results)

    L = 200
    _, F, T = results["von Neumann"][L]
    i = int(np.argmax(T))
    print(f"Pico de duração (L=200): p = {ps[i]:.2f}, T = {T[i]:.0f} passos")
    j = np.where(ps == 0.60)[0][0]
    print(f"Fração queimada em p=0,60 (L=200): {F[j]:.3f}; em p=0,50: {F[np.where(ps==0.50)[0][0]]:.3f}; em p=0,70: {F[np.where(ps==0.70)[0][0]]:.3f}")
