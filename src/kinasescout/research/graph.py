"""Optional small directed message passing and fingerprint controls. No weights downloaded."""

from copy import deepcopy
from time import monotonic

import numpy as np
import torch
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from torch import nn

from .gnn import masked_loss


def encode(smiles):
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    graphs = []
    for text in smiles:
        mol = Chem.MolFromSmiles(text)
        if mol is None or not mol.GetNumAtoms() or len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError("Expected standardized parent")
        atoms = []
        for a in mol.GetAtoms():
            atoms.append(
                [
                    a.GetAtomicNum(),
                    a.GetFormalCharge(),
                    int(a.GetIsAromatic()),
                    int(a.GetChiralTag()),
                ]
            )
        pairs = []
        bonds = []
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            pairs.extend([(i, j), (j, i)])
            bonds.extend([[b.GetBondTypeAsDouble(), float(b.IsInRing()), int(b.GetStereo())]] * 2)
        graphs.append(
            (
                torch.tensor(atoms),
                torch.tensor(pairs, dtype=torch.long).reshape(-1, 2),
                torch.tensor(bonds, dtype=torch.float32).reshape(-1, 3),
                torch.tensor(generator.GetFingerprintAsNumPy(mol), dtype=torch.float32),
            )
        )
    return graphs


class Fingerprint(nn.Module):
    def __init__(self):
        super().__init__()
        self.fc = nn.Linear(2048, 128)

    def forward(self, graphs):
        return self.fc(torch.stack([g[3] for g in graphs]).to(self.fc.weight.device)).relu()


class Graph(nn.Module):
    def __init__(self):
        super().__init__()
        self.atom = nn.Embedding(119, 32)
        self.chiral = nn.Embedding(16, 8)
        self.stereo = nn.Embedding(16, 8)
        self.start = nn.Linear(52, 128)
        self.message = nn.Linear(128, 128, bias=False)
        self.read = nn.Linear(170, 128)

    def forward(self, graphs):
        device = self.atom.weight.device
        counts = torch.tensor([len(g[0]) for g in graphs], device=device)
        offset = np.cumsum([0] + [len(g[0]) for g in graphs[:-1]])
        src, dst = (
            torch.cat([g[1] + int(i) for g, i in zip(graphs, offset, strict=True)]).to(device).T
        )
        atoms = torch.cat([g[0] for g in graphs]).to(device)
        bonds = torch.cat([g[2] for g in graphs]).to(device)
        x = torch.cat([self.atom(atoms[:, 0]), atoms[:, 1:3].float(), self.chiral(atoms[:, 3])], 1)
        edge = torch.cat([bonds[:, :2], self.stereo(bonds[:, 2].long())], 1)
        initial = self.start(torch.cat([x[src], edge], 1)).relu()
        state = initial
        reverse = torch.arange(len(src), device=device) ^ 1

        def aggregate(messages):
            return x.new_zeros(len(x), 128).index_add_(0, dst, messages)

        for _ in range(3):
            state = (initial + self.message(aggregate(state)[src] - state[reverse])).relu()
        node = self.read(torch.cat([x, aggregate(state)], 1)).relu()
        index = torch.arange(len(graphs), device=device).repeat_interleave(counts)
        return x.new_zeros(len(graphs), 128).index_add_(0, index, node) / counts[:, None]


def fit(encoder, graphs, labels, train, val, epochs=30, deadline=float("inf"), seed=11):
    """Select encoder by validation MSE, weighting each observed task equally over an epoch."""
    if set(train) & set(val) or not len(train) or not len(val):
        raise ValueError("Invalid validation split")
    rng = np.random.default_rng(seed)
    scale = np.nanstd(labels[train], 0)
    keep = (scale > 0) & np.isfinite(labels[val]).any(0)
    if not keep.any():
        raise ValueError("No estimable tasks")
    y = (labels[:, keep] - np.nanmean(labels[train][:, keep], 0)) / scale[keep]
    device = next(encoder.parameters()).device
    head = nn.Linear(128, y.shape[1]).to(device)
    optimizer = torch.optim.AdamW([*encoder.parameters(), *head.parameters()], lr=0.001)
    targets = torch.tensor(y, dtype=torch.float32, device=device)
    counts = targets[train].isfinite().sum(0)
    best = float("inf")
    snapshot = None
    stalled = 0

    def batches(rows):
        for j in range(0, len(rows), 64):
            if monotonic() >= deadline:
                raise TimeoutError("Pilot budget exhausted")
            idx = rows[j : j + 64]
            yield idx, head(encoder([graphs[i] for i in idx]))

    for _ in range(min(30, epochs)):
        encoder.train()
        for idx, output in batches(rng.permutation(train)):
            values = targets[idx]
            diff = (output - values.nan_to_num()) * values.isfinite()
            loss = ((diff**2).sum(0) / counts).mean() * len(train) / len(idx)
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
        encoder.eval()
        with torch.no_grad():
            score = masked_loss(y[val], torch.cat([pred for _, pred in batches(val)]).cpu().numpy())
        if score < best:
            best = score
            snapshot = deepcopy(encoder.state_dict())
            stalled = 0
        else:
            stalled += 1
            if stalled >= 5:
                break
    if snapshot is None:
        raise ValueError("No finite validation score")
    encoder.load_state_dict(snapshot)
    encoder.eval().requires_grad_(False)
    return best


def features(model, graphs):
    with torch.no_grad():
        return (
            torch.cat([model(graphs[i : i + 64]) for i in range(0, len(graphs), 64)])
            .cpu()
            .numpy()
            .astype(float)
        )


class Pilot:
    """Paired frozen representations and a fold-specific direct-training control."""

    def __init__(self, prepared, device="cpu", epochs=30):
        parents, labels, tr, val, queries = prepared
        self.deadline = monotonic() + 8 * 3600
        self.epochs = epochs
        self.device = device
        self.graphs = encode(queries)
        self.raw = np.stack([g[3].numpy() for g in self.graphs]).astype(float)
        train = encode(parents)
        self.cache = {}
        self.seeds = (11, 29, 47)
        self.losses = {}
        for seed in self.seeds:
            torch.manual_seed(seed)
            g = Graph().to(device)
            f = Fingerprint().to(device)
            self.cache[seed, "random_graph"] = features(g, self.graphs)
            for name, model in [("gnn", g), ("fp_mlp", f)]:
                self.losses[f"{seed}-{name}"] = fit(
                    model, train, labels, tr, val, epochs, self.deadline, seed
                )
                self.cache[seed, name] = features(model, self.graphs)

    def predict(self, tr, test, groups, z):
        from .gnn import ridge

        out = {"morgan_ridge": ridge(self.raw[tr], self.raw[test], z)}
        for name in ("random_graph", "gnn", "fp_mlp"):
            vectors = [self.cache[seed, name] for seed in self.seeds]
            out[name] = np.mean([ridge(v[tr], v[test], z) for v in vectors], axis=0)
        direct = []
        last = sorted(set(groups))[-1]
        for seed in self.seeds:
            torch.manual_seed(seed)
            model = Graph().to(self.device)
            fit(
                model,
                [self.graphs[i] for i in tr],
                z,
                np.flatnonzero(groups != last),
                np.flatnonzero(groups == last),
                self.epochs,
                self.deadline,
                seed,
            )
            vec = features(model, self.graphs)
            direct.append(ridge(vec[tr], vec[test], z))
        out["direct_graph"] = np.mean(direct, axis=0)
        return out
