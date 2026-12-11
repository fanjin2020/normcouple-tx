"""Build the method figure from verified cortex outputs, without refitting."""
import itertools
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Polygon, Rectangle
import numpy as np
from scipy.stats import t as student
from style import ALPHA, INK, MUTED, EDGE, TEAL, ORANGE, BLUE, read as rows, write, one, save
PALE, FOAM, SAND = "#e8eff2", "#c8e4dc", "#f8ede0"
STATUS = {0: ("Forced out", PALE, BLUE, None), 1: ("Not forced", SAND, ORANGE, "///"),
          3: ("Forced in", FOAM, TEAL, None)}


def geometry(PREP):
    sa = rows(PREP / "samples.csv")
    assert len({r["subject"] for r in sa}) == len({r["sample_id"] for r in sa}) == len(sa)
    groups = [("Astro", "EndoMural", "Micro"), ("Excit", "Inhib"), ("OPC", "Oligo")]
    classes = sum(groups, ())
    a, b = [rows(PREP / "LIBD" / f"{arm}.csv") for arm in "AB"]
    assert [r["sample_id"] for r in a] == [r["sample_id"] for r in b] == [r["sample_id"] for r in sa]
    assert set(a[0]) == set(b[0]) == {*classes, "sample_id"}
    a, b = [np.array([[float(x[k]) for k in classes] for x in arm]) for arm in (a, b)]
    for arm in (a, b):
        assert np.min(arm) > 0 and np.max(abs(arm.sum(axis=1) - 1)) < 2e-12
    t = np.linspace(0, 1, 201)
    w = t[:, None, None]
    linear = (1 - w) * a + w * b
    logratio = np.exp((1 - w) * np.log(a) + w * np.log(b))
    logratio /= logratio.sum(axis=2, keepdims=True)
    group = np.repeat(np.eye(3), [len(g) for g in groups], axis=0)
    corners = np.array([[0, 0], [0.5, np.sqrt(3) / 2], [1, 0]])
    lxy = linear @ group @ corners
    gxy = logratio @ group @ corners
    end = lxy[-1] - lxy[0]
    delta = gxy - lxy
    perpendicular = abs(delta[:, :, 0] * end[:, 1] - delta[:, :, 1] * end[:, 0])
    assert np.all(np.sum(end ** 2, axis=1) > 1e-12)
    i = int(np.argmax(perpendicular.max(axis=0) / np.sum(end ** 2, axis=1)))
    k = int(np.argmax(perpendicular[:, i]))
    arithmetic = (linear @ group)[:, i]
    geometric = (logratio @ group)[:, i]
    assert np.allclose(arithmetic[[0, -1]], geometric[[0, -1]], atol=1e-14)
    assert np.allclose(arithmetic.sum(axis=1), 1) and np.allclose(geometric.sum(axis=1), 1)
    return t, corners, lxy[:, i], gxy[:, i], arithmetic, geometric, i, k


def path_decisions(PREP, NATIVE):
    LINEAR = NATIVE / "paths" / "linear"
    ids = [r["gene"] for r in rows(PREP / "genes.csv")]
    M = len(ids)
    calls = rows(LINEAR / "gene_classes.csv.gz")
    assert len(set(ids)) == M and ids == [r["gene"] for r in calls]
    j = ids.index("4201")
    assert (calls[j]["class"], calls[j]["endpoint_A"], calls[j]["endpoint_B"]) == ("witnessed", "0", "0")
    totals = {"witnessed": 0, "always_selected": 0, "never_selected": 0, "unresolved": 0}
    for item in calls:
        totals[item["class"]] += 1
    checks = one(rows(NATIVE / "paths" / "comparison.csv"),method="continuous")
    observed = totals["witnessed"], totals["always_selected"] + totals["never_selected"], totals["unresolved"]
    assert observed == tuple(int(checks[k]) for k in ("witnessed", "confirmed_stable", "unresolved"))
    assert sum(observed) == M
    edges = np.array([(float(r["left"]), float(r["right"])) for r in rows(LINEAR / "leaves.csv")])
    assert np.all(edges[:,1]>edges[:,0]) and edges[0, 0] == 0 and edges[-1, 1] == 1 and np.array_equal(edges[:-1, 1], edges[1:, 0])
    mask = []
    for name in ("must", "possible"):
        x = np.fromfile(LINEAR / f"local_{name}.bits", dtype=np.uint8).reshape(len(edges), (M + 7) // 8)
        mask.append((x[:, j // 8] >> (j % 8)) & 1)
    must, possible = mask
    assert np.all(must <= possible)
    codes = 2 * must + possible
    cuts = np.r_[0, np.flatnonzero(np.diff(codes)) + 1, len(codes)]
    segments = [(edges[a, 0], edges[b - 1, 1], int(codes[a])) for a, b in zip(cuts[:-1], cuts[1:])]
    curve = rows(NATIVE / "curve.csv")
    tt, q = np.array([(float(r["t"]), float(r["q"])) for r in curve]).T
    assert len(tt) == 101 and np.allclose(tt, np.linspace(0, 1, 101)) and {r["gene_id"] for r in curve} == {"4201"}
    best = int(np.argmin(q))
    assert np.isfinite(q).all() and q[0] > ALPHA and q[-1] > ALPHA and q[best] < ALPHA
    at = np.searchsorted(edges[:, 0], tt, side="right") - 1
    assert np.all(~must[at].astype(bool) | (q <= ALPHA)) and np.all(possible[at].astype(bool) | (q > ALPHA))
    return tt, q, best, segments, observed


def bh(p):
    ids = np.argsort(p, kind="stable")
    raw = p[ids] * len(p) / np.arange(1, len(p) + 1)
    q = np.empty_like(raw)
    q[ids] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    return q


def cube(NATIVE):
    fits = rows(NATIVE / "hc3" / "estimates.csv")
    decisions = rows(NATIVE / "hc3" / "decisions.csv.gz")
    ids = [r["gene"] for r in fits]
    M = len(ids)
    assert len(set(ids)) == M and ids == [r["gene"] for r in decisions]
    i = ids.index("429")
    fit, target = fits[i], decisions[i]
    beta, se, df = [np.array([float(fit[f"{k}{j}"]) for j in range(2)]) for k in ("beta", "se", "df")]
    P = np.array([(float(r["p0"]), float(r["p1"])) for r in decisions]).T
    cutoffs = []
    for peers in P:
        crit = ALPHA * np.arange(1, M + 1) / M
        others = np.sort(np.delete(peers, i))
        gate = crit[np.flatnonzero(np.r_[0, others] <= crit)[-1]]
        cutoffs.append(gate)
    assert np.allclose(cutoffs, [float(target["gate0"]), float(target["gate1"])], atol=2e-15, rtol=0)
    vertices = []
    for k in range(8):
        j, s, h = (k >> b & 1 for b in range(3))
        p = float(2 * student.sf(abs(beta[j] / se[s]), df[s]))
        hybrid = P[h].copy()
        hybrid[i] = p
        q = float(bh(hybrid)[i])
        on = q <= ALPHA
        assert on == bool(int(target["calls_mask"]) >> k & 1) == (p <= cutoffs[h])
        vertices.append((j, s, h, p, q, cutoffs[h], int(on)))
    assert np.allclose([vertices[0][3], vertices[-1][3]], P[:, i], atol=2e-15, rtol=0)
    assert np.allclose([vertices[0][4], vertices[-1][4]], [float(target["q0"]), float(target["q1"])], atol=2e-15, rtol=0)
    return vertices, cutoffs


def figure_text(fig, x, y, s, size=8, color=INK, **kwargs):
    return fig.text(x, y, s, fontsize=size, color=color, va=kwargs.pop("va", "center"), **kwargs)


def rule(fig, a, b, color=EDGE, width=0.7, style="-"):
    fig.add_artist(Line2D([a[0], b[0]], [a[1], b[1]], transform=fig.transFigure,
                          color=color, linewidth=width, linestyle=style, solid_capstyle="round"))


def simplex_panel(fig, data):
    _, corners, lin, geo, _, _, _, k = data
    a = fig.add_axes([0.051, 0.346, 0.223, 0.329])
    a.set(xlim=(-0.10, 1.09), ylim=(-0.11, 1.01), aspect="equal")
    a.axis("off")
    a.add_patch(Polygon(corners, facecolor="#f7fafb", edgecolor=EDGE, linewidth=0.8))
    for i, point in enumerate(corners):
        other = np.delete(corners, i, axis=0)
        delta = (point + other) / 2
        a.plot(*delta.T, color="#dce5e8", linewidth=0.5)
    a.text(0.5, 0.92, "Neurons", fontsize=7.1, ha="center", color=MUTED)
    a.text(-0.02, -0.052, "Other cells", fontsize=6.8, ha="left", va="top", color=MUTED)
    a.text(1.04, -0.052, "Oligodendroglia", fontsize=6.8, ha="right", va="top", color=MUTED)
    a.plot(*lin.T, color=TEAL, lw=1.2)
    a.plot(*geo.T, color=ORANGE, lw=1.0, ls=(0, (3, 2)))
    a.scatter(*lin[[0, -1]].T, s=15, facecolor="white", edgecolor=INK, linewidth=1.0, zorder=5)
    for i, label, shift in [(0, "TMM", (-8, -7)), (-1, "MRN", (-9, 3))]:
        a.annotate(label, lin[i], xytext=shift, textcoords="offset points", fontsize=7.0, ha="right", color=INK)
    focus = (lin[k] + geo[k]) / 2
    radius = 0.012
    a.add_patch(Rectangle(focus - radius, 2 * radius, 2 * radius, fill=False, edgecolor=MUTED, linewidth=0.75))
    z = fig.add_axes([0.218, 0.485, 0.073, 0.121])
    z.set(xlim=(focus[0] - radius, focus[0] + radius), ylim=(focus[1] - radius, focus[1] + radius), aspect="equal")
    z.set_xticks([])
    z.set_yticks([])
    for spine in z.spines.values():
        spine.set_visible(True)
        spine.set_color(EDGE)
    z.plot(*lin.T, color=TEAL, lw=1.4)
    z.plot(*geo.T, color=ORANGE, lw=1.3, ls=(0, (3, 2)))
    fig.add_artist(ConnectionPatch(focus + [radius, radius], (0, 0.45), coordsA=a.transData,
                                  coordsB=z.transAxes, color=EDGE, lw=0.8, zorder=1))
    figure_text(fig, 0.2545, 0.627, "Detail", size=7, color=MUTED, ha="center")
    for y, text, color, ls in ((0.290, "Linear fractions", TEAL, "-"), (0.243, "Log-ratio path", ORANGE, (0, (3, 2)))):
        rule(fig, (0.058, y), (0.085, y), color, 1.35, ls)
        figure_text(fig, 0.094, y, text, size=7.6)
    figure_text(fig, 0.058, 0.192, "One donor, projected to three groups", size=6.8, color=MUTED)


def trajectory_panel(fig, data):
    t, q, best, segments, _ = data
    b, w = 0.360, 0.282
    a = fig.add_axes([b, 0.399, w, 0.240])
    a.spines[["top", "right"]].set_visible(False)
    a.set(xlim=(-0.025, 1.025), ylim=(0.039, 0.101), yticks=(0.04, 0.06, 0.08, 0.10))
    figure_text(fig, b, 0.665, r"BH $q$ value", size=7.0, color=MUTED)
    a.tick_params(axis="both", length=3, labelsize=7, pad=3)
    a.tick_params(axis="x", bottom=False, labelbottom=False)
    a.grid(axis="y", color="#e5ecee", linewidth=0.55)
    a.axhline(ALPHA, ls=(0, (3, 3)), color=ORANGE, lw=0.95, zorder=2)
    a.plot(t, q, color=BLUE, linewidth=1.45, zorder=3)
    a.scatter(t[::5], q[::5], color=BLUE, s=3, zorder=4)
    a.scatter(t[[0, -1]], q[[0, -1]], facecolor="white", edgecolor=BLUE, s=18, zorder=5)
    a.scatter(t[best], q[best], color=TEAL, edgecolor="white", linewidth=0.6, s=28, zorder=6)
    a.annotate(rf"{q[best]:.4f} at $t = {t[best]:.2f}$", (t[best], q[best]), xytext=(0.23, 0.063),
               fontsize=7.0, color=TEAL, fontweight="bold", arrowprops=dict(arrowstyle="-", color=TEAL, lw=0.7))
    a.text(0.998, 0.0515, "5% BH", ha="right", fontsize=6.6, color=ORANGE)
    a.annotate(f"{q[0]:.4f}", (0, q[0]), xytext=(4, 7), textcoords="offset points", fontsize=6.8, color=BLUE)
    a.annotate(f"{q[-1]:.4f}", (1, q[-1]), xytext=(-3, 7), textcoords="offset points", fontsize=6.8, ha="right", color=BLUE)
    figure_text(fig, b, 0.367, "Interval decision bounds", size=7.0, color=MUTED)
    s = fig.add_axes([b, 0.315, w, 0.031])
    s.set(xlim=(-0.025, 1.025), ylim=(0, 1), yticks=[], xticks=(0, 0.5, 1),
          xticklabels=("0  TMM", "0.5", "1  MRN"))
    s.spines[:].set_visible(False)
    s.tick_params(axis="x", length=0, labelsize=7.0, pad=4)
    for left, right, status in segments:
        _, color, edge, hatch = STATUS[status]
        s.add_patch(Rectangle((left, 0.05), right - left, 0.90, facecolor=color,
                              edgecolor=edge, linewidth=0.35, hatch=hatch))
    for x, status in zip((0.361, 0.454, 0.551), (0, 1, 3)):
        text, face, edge, hatch = STATUS[status]
        fig.add_artist(Rectangle((x, 0.218), 0.012, 0.016, transform=fig.transFigure,
                                 facecolor=face, edgecolor=edge, hatch=hatch, lw=0.5))
        figure_text(fig, x + 0.017, 0.226, text, size=6.6)


def cube_panel(fig, vertices, gates):
    a = fig.add_axes([0.686, 0.327, 0.267, 0.330])
    a.set(xlim=(0, 1.03), ylim=(0.03, 1.05))
    a.axis("off")
    origin = np.array([0.20, 0.20])
    span = np.array([[0.43, 0], [0, 0.46], [0.21, 0.20]])
    pos = {r[:3]: origin + np.array(r[:3]) @ span for r in vertices}
    actual = {r[:3]: r[-1] for r in vertices}
    for h in (1, 0):
        face = [pos[j, s, h] for j, s in ((0, 0), (1, 0), (1, 1), (0, 1))]
        a.add_patch(Polygon(face, facecolor=SAND if h else FOAM, alpha=0.46, edgecolor="none", zorder=1))
    for u, v in itertools.combinations(pos, 2):
        diff = sum(x != y for x, y in zip(u, v))
        if diff != 1:
            continue
        depth = u[2] != v[2]
        a.plot(*np.stack([pos[u], pos[v]]).T, lw=1.0 if not depth else 0.8,
               color=MUTED if not depth else "#96a7ae", ls=(0, (2, 2)) if depth else "-", zorder=2)
    for key, xy in pos.items():
        hit = actual[key]
        a.scatter(*xy, s=34, facecolor=TEAL if hit else "white",
                  edgecolor=TEAL if hit else ORANGE, lw=1.25, zorder=4)
    a.text(0.18, 0.12, "TMM fit", va="center", ha="left", fontsize=7.1, fontweight="bold", color=TEAL)
    a.text(0.84, 0.94, "MRN fit", va="center", ha="right", fontsize=7.1, fontweight="bold", color=ORANGE)
    a.text(0.425, 0.047, "Coefficient", ha="center", fontsize=7.0, color=MUTED)
    a.text(0.096, 0.452, "Standard error", ha="center", va="center", rotation=90, fontsize=7.0, color=MUTED)
    a.text(0.842, 0.278, r"Peer $p$ values", ha="center", va="center", fontsize=7.0, color=MUTED)
    a.annotate("", xy=(0.79, 0.424), xytext=(0.686, 0.328), arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.75))
    figure_text(fig, 0.695, 0.290, f"TMM peer cutoff   {gates[0]:.5f}", size=7.4, color=TEAL)
    figure_text(fig, 0.695, 0.246, f"MRN peer cutoff   {gates[1]:.5f}", size=7.4, color=ORANGE)
    for x, text, on in ((0.695, "Selected", True), (0.824, "Excluded", False)):
        fig.add_artist(Line2D([x], [0.196], transform=fig.transFigure, marker="o", markersize=4.5,
                             markerfacecolor=TEAL if on else "white", markeredgecolor=TEAL if on else ORANGE,
                             markeredgewidth=1.0, lw=0))
        figure_text(fig, x + 0.014, 0.196, text, size=7.2)


def draw(geo, trajectory, vertices, gates, out):
    M = sum(trajectory[-1])
    f = plt.figure(figsize=(7.30, 4.40))
    figure_text(f, 0.055, 0.922, "Certify BH stability and attribute endpoint crossings", 14.6, fontweight="bold")
    figure_text(f, 0.056, 0.862, "Hold expression, donors, exposure, baseline covariates and the BH testing family fixed.", 9.0, color=MUTED)
    rule(f, (0.055, 0.810), (0.950, 0.810), EDGE, 0.8)
    for x, letter, title, sub in ((0.055, "A", "Define the paths", "Two paths, same endpoints"),
                                  (0.323, "B", "Certify local decisions", rf"$\mathit{{MEA1}}$ on the linear path ({len(trajectory[0])} fits)"),
                                  (0.683, "C", "Attribute the crossing", r"$\mathit{ASCL1}$: eight endpoint combinations")):
        figure_text(f, x, 0.758, letter, 11.0, fontweight="bold")
        figure_text(f, x + 0.031, 0.758, title, 10.0, fontweight="bold")
        figure_text(f, x + 0.031, 0.710, sub, 7.4, color=MUTED)
    for x in (0.305, 0.667):
        rule(f, (x, 0.174), (x, 0.775), "#e4eaec", 0.7)
    simplex_panel(f, geo)
    trajectory_panel(f, trajectory)
    cube_panel(f, vertices, gates)
    rule(f, (0.055, 0.150), (0.950, 0.150), EDGE, 0.8)
    figure_text(f, 0.055, 0.102, f"Linear path: {M:,} genes", size=8.2, fontweight="bold")
    for x, value, text, color in zip((0.340, 0.540, 0.789), trajectory[-1],
                                     ("switching", "certified stable", "unresolved"), (ORANGE, TEAL, MUTED)):
        figure_text(f, x, 0.102, f"{value:,} {text}", size=8.1, color=color, fontweight="bold")
    f.canvas.draw()
    extent = f.bbox
    for text in f.findobj(mpl.text.Text):
        if text.get_visible() and text.get_text():
            box = text.get_window_extent(f.canvas.get_renderer())
            assert extent.contains(box.x0, box.y0) and extent.contains(box.x1, box.y1), text.get_text()
    save(f,out,"Figure_1","NormCouple-Tx: path stability and endpoint attribution")


def framework(prepared, native, out):
    geo, traj, (vertices, gates) = geometry(prepared), path_decisions(prepared,native), cube(native)
    data = out / "source_data"
    write(data / "composition_paths.csv", ("t", "linear_other", "linear_neuron", "linear_oligodendroglia",
          "log_ratio_other", "log_ratio_neuron", "log_ratio_oligodendroglia"),
          ((t, *a, *b) for t, a, b in zip(geo[0], geo[4], geo[5], strict=True)))
    write(data / "mea1_grid.csv", ("t", "BH_q"), zip(traj[0], traj[1], strict=True))
    write(data / "mea1_interval_decisions.csv", ("left", "right", "decision_bound"),
          ((a, b, STATUS[s][0]) for a, b, s in traj[3]))
    write(data / "ascl1_cube.csv", ("coefficient_arm", "precision_arm", "peer_arm", "raw_p", "hybrid_BH_q",
          "conditional_cutoff", "selected"), vertices)
    sample = rows(prepared / "samples.csv")[geo[6]]
    write(data/"geometry_donor.csv",("row_zero_based","sample_id","selection_rule"),
          [(geo[6],sample["sample_id"],"largest relative perpendicular separation")])
    draw(geo, traj, vertices, gates, out)
    return traj
