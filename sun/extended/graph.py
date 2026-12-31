"""Independent CPU reconstruction of the GIN in notebook 5F. No published weights loaded."""

from common import np, meta, save, CACHE, blocks, level
from proximity import acceleration
from scipy.spatial import Delaunay
from scipy.sparse import csr_matrix
import sys
import torch
from torch import nn
from torch.nn import functional as F


def neighborhoods(xy, types, z, retain_zeros):
    ptr, idx = Delaunay(xy).vertex_neighbor_vertices
    src = np.repeat(np.arange(len(xy)), np.diff(ptr))
    keep = np.linalg.norm(xy[src] - xy[idx], axis=1) <= 200
    if retain_zeros:
        keep[:] = True
    adjacency = csr_matrix(
        (np.ones(keep.sum(), bool), (src[keep], idx[keep])), shape=(len(xy), len(xy))
    )
    adjacency.setdiag(True)
    adjacency.sort_indices()

    def near(i):
        return adjacency.indices[adjacency.indptr[i] : adjacency.indptr[i + 1]]

    def two(i):
        return np.unique(np.concatenate([near(j) for j in near(i)]))

    seeds = []
    for c in (16, 13):
        found = np.flatnonzero(types == c)
        seeds.extend(np.random.RandomState(444).choice(found, min(len(found), 100), replace=False))
    if not seeds:
        return
    more = np.unique(np.concatenate([two(i) for i in seeds]))

    def label(i, nodes):
        return np.nanmean(z[nodes[nodes != i]])

    threshold = min(abs(label(i, two(i))) for i in seeds)
    for k, i in enumerate([*seeds, *more]):
        nodes = two(i)
        if len(nodes) <= 4:
            continue
        y = label(i, nodes)
        if not np.isfinite(y) or (k >= len(seeds) and abs(y) < threshold):
            continue
        # The seed has eccentricity at most two. Choose the first centre in node order.
        a = adjacency[nodes][:, nodes].toarray()
        centers = np.flatnonzero(a.all(axis=1))
        if not len(centers):
            centers = np.flatnonzero((a.astype(np.float32) @ a > 0).all(axis=1))
        center = centers[0]
        yield types[nodes], a, center, y, nodes[center] != i, k < len(seeds)


def construct(retain_zeros):
    d = meta("aging_coronal")
    z = acceleration("aging_coronal", d)
    graphs = []
    counts = []
    test = {"11", "33", "57", "93"}
    for _, sl in blocks(d):
        mouse = str(level(d, "mouse_id", sl.start))
        group = list(neighborhoods(d["xy"][sl], d["celltype"][sl], z[sl], retain_zeros))
        counts.append(
            dict(
                mouse=mouse,
                graphs=len(group),
                original=sum(g[5] for g in group),
                changed_center=sum(g[4] for g in group),
                included_in_5F=mouse not in test,
            )
        )
        graphs.extend((g, mouse not in test) for g in group)
        print(mouse, len(group), flush=True)
    save("graph_counts" + suffix, counts)
    by_type = []
    for c in (13, 7, 16):
        v = [t[center] for (t, _, center, *_), flag in graphs if flag]
        count = sum(code == c for code in v)
        by_type.append(dict(celltype=d["celltype_levels"][c], replace=count, add=len(v) - count))
    save("graph_totals" + suffix, by_type)
    print(by_type, flush=True)
    n = max(len(g[0]) for g, _ in graphs)
    a = np.zeros((len(graphs), n, n), np.float32)
    c = np.full((len(graphs), n), -1, np.int64)
    for k, ((t, adj, *_), _) in enumerate(graphs):
        c[k, : len(t)] = t
        a[k, : len(t), : len(t)] = adj + np.eye(len(t))
    np.savez(
        CACHE / ("graphs" + suffix + ".npz"),
        a=a,
        c=c,
        center=[g[2] for g, _ in graphs],
        y=np.array([g[3] for g, _ in graphs], np.float32),
        subset=[flag for _, flag in graphs],
        names=d["celltype_levels"],
    )


class GIN(nn.Module):
    def __init__(self):
        super().__init__()

        def layer(dim):
            return nn.Sequential(
                nn.Linear(dim, 16), nn.BatchNorm1d(16), nn.ReLU(), nn.Linear(16, 16)
            )

        self.first = layer(18)
        self.second = layer(16)
        self.readout = nn.Linear(16, 1)

    def forward(self, a, t):
        mask = t >= 0
        # Diagonal includes the self-loop plus GIN's residual term.
        h = F.one_hot(t.clamp_min(0), 18).float()
        u = h.new_zeros((*t.shape, 16))
        u[mask] = self.first(torch.bmm(a, h)[mask]).relu()
        v = torch.zeros_like(u)
        v[mask] = self.second(torch.bmm(a, u)[mask])
        return self.readout(F.dropout(v.sum(1), 0.5, self.training)).flatten()


def refit():
    torch.set_num_threads(1)
    torch.manual_seed(444)
    with np.load(CACHE / ("graphs" + suffix + ".npz")) as data:
        a, c, center, y, subset = [
            torch.from_numpy(data[k]) for k in ("a", "c", "center", "y", "subset")
        ]
        names = data["names"]
    model = GIN()
    sigma = nn.Parameter(torch.tensor(0.1))
    optimizer = torch.optim.Adam([*model.parameters(), sigma], lr=0.0001)
    losses = []
    for epoch in range(1, 50):
        for ix in torch.randperm(len(c)).split(64):
            optimizer.zero_grad()
            pred = model(a[ix], c[ix])
            scale = 2 * sigma.square()
            loss = (
                F.cross_entropy(
                    -(pred[:, None] - y[ix][None, :]).square() / scale, torch.arange(len(ix))
                )
                * scale.detach()
            )
            loss.backward()
            optimizer.step()
        model.eval()
        with torch.no_grad():
            pred = torch.cat([model(aa, cc) for aa, cc in zip(a.split(128), c.split(128))])
            losses.append(
                dict(epoch=epoch, mse=(y - pred).square().mean().item(), sigma=sigma.item())
            )
            print(losses[-1], flush=True)
        model.train()
    save("graph_refit" + suffix, losses)
    model.eval()
    summary = []
    with torch.no_grad():
        orig = c[torch.arange(len(c)), center]
        for target in (13, 7, 16):
            for mode in ("add", "replace"):
                # 5F restarts its random generator for each batch, fixing the replacement.
                substitute = (
                    target
                    if mode == "add"
                    else int(
                        np.random.RandomState(444).choice([i for i in range(18) if i != target])
                    )
                )
                ids = torch.where(
                    subset & ((orig != target) if mode == "add" else (orig == target))
                )[0]
                delta = []
                for ix in ids.split(128):
                    modified = c[ix]
                    modified[torch.arange(len(ix)), center[ix]] = substitute
                    delta.extend((model(a[ix], modified) - pred[ix]).tolist())
                summary.append(
                    dict(
                        mode=mode,
                        celltype=names[target],
                        substitute=names[substitute],
                        n=len(delta),
                        mean=np.mean(delta),
                        median=np.median(delta),
                    )
                )
    save("graph_changes" + suffix, summary)
    print(summary)


if __name__ == "__main__":
    retain = "--retain-zeros" in sys.argv
    suffix = "_stored" if retain else ""
    if not (CACHE / ("graphs" + suffix + ".npz")).is_file():
        construct(retain)
    refit()
