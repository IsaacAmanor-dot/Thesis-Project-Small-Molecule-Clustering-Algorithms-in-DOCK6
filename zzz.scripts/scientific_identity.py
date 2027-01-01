from itertools import combinations

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np

from sweep import METHODS, MODES, SIZES, require
from benchmark_scope import excluded

POPS = ("10k", "100k")

LABELS = dict(zip(
    MODES,
    ("Serial OFF", "Serial ON", "MPI OFF", "MPI ON")
))

STATUS = ("PENDING", "PASS", "MOL2_DIFF", "FAIL")

COLORS = ("#D9D9D9", "#16864C", "#E8A935", "#CB4545")

CMAP = ListedColormap(COLORS)
NORM = BoundaryNorm(np.arange(-0.5, 4.5, 1), 4)

METRICS = {
    "total_islands": "Number of islands",
    "singletons": "Number of singleton islands",
    "mean_island_size": "Mean island size",
    "largest_island": "Largest island size",
}


def capture(record):
    h = {
        int(k): int(v)
        for k, v in record["island_size_histogram"].items()
    }

    require(
        h and all(k > 0 and v > 0 for k, v in h.items())
        and sum(h.values()) == record["total_islands"]
        and sum(k*v for k, v in h.items()) == record["population"]
        and h.get(1, 0) == record["singletons"]
        and max(h) == record["largest_island"],
        "Invalid island-size histogram."
    )

    return {
        **{k: record[k] for k in METRICS},
        "population": record["population"],
        "singleton_fraction": record["singleton_fraction"],
        "membership_sha256": record["membership_sha256"],
        "mol2_sha256": record["mol2_sha256"],
        "hist": h
    }


def compare(a, b):
    if a is None or b is None:
        return {"status": "PENDING"}

    x, y = a["hist"], b["hist"]

    sizes = x.keys() | y.keys()

    l1 = sum(
        abs(x.get(s, 0)-y.get(s, 0))
        for s in sizes
    )

    tv = 0.5*sum(
        abs(
            x.get(s, 0)/a["total_islands"]
            - y.get(s, 0)/b["total_islands"]
        )
        for s in sizes
    )

    membership = (
        a["membership_sha256"] == b["membership_sha256"]
    )

    mol2 = a["mol2_sha256"] == b["mol2_sha256"]

    identical = (
        membership
        and l1 == 0
        and all(
            a[k] == b[k]
            for k in (*METRICS, "population", "singleton_fraction")
        )
    )

    return {
        "status": (
            "FAIL" if not identical
            else "PASS" if mol2
            else "MOL2_DIFF"
        ),
        "membership_equal": membership,
        "mol2_equal": mol2,
        "histogram_equal": l1 == 0,
        "histogram_l1": l1,
        "histogram_total_variation": tv,
        **{
            k+"_delta": b[k]-a[k]
            for k in (*METRICS, "population", "singleton_fraction")
        }
    }


def legend(fig):
    labels = (
        "Pending",
        "Exact identity",
        "Membership matches; MOL2 differs",
        "Partition mismatch"
    )

    fig.legend(
        handles=[
            Patch(color=c, label=l)
            for c, l in zip(COLORS, labels)
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=9
    )


def parity(ax, points, modes, label):
    all_values = []

    markers = ("o", "s", "^")
    colors = ("#0072B2", "#D55E00", "#009E73")

    for j, m in enumerate(modes):
        xy = points.get(m, [])

        if not xy:
            continue

        x, y = zip(*xy)

        all_values.extend(x+y)

        ax.scatter(
            x, y,
            s=28,
            facecolors="none",
            edgecolors=colors[j],
            marker=markers[j],
            alpha=0.8,
            label=LABELS[m]
        )

    if all_values:
        lim = max(1, max(all_values))*1.05

        ax.plot(
            [0, lim], [0, lim],
            color="#333333",
            ls=":",
            lw=1.2
        )

        if max(all_values) >= 100:
            ax.set_xscale("symlog", linthresh=1)
            ax.set_yscale("symlog", linthresh=1)

        ax.set(xlim=(0, lim), ylim=(0, lim))

    ax.set(
        title=label,
        xlabel="Reference",
        ylabel="Comparison"
    )

    ax.grid(alpha=0.2)

    if all_values:
        ax.legend(frameon=False, fontsize=8)


def generate(plan, collected, out, csvfile, save, titles):

    expected = {}
    cutoffs = {}

    for c in plan["cases"]:
        if c["testset"] not in POPS or excluded(c):
            continue

        key = (c["testset"], c["method"], c["name"])

        expected.setdefault(key, set()).add(c["execution_mode"])
        cutoffs[key] = float(c["cutoff"])

    pairs, groups = [], []

    for pop in POPS:

        keys = [k for k in expected if k[0] == pop]

        modes = [
            m for m in MODES
            if m in expected[keys[0]]
        ]

        require(
            all(expected[k] == set(modes) for k in keys),
            "Inconsistent identity comparison scope."
        )

        require(
            len(keys) == 60
            and len(modes) == (4 if pop == "10k" else 3),
            "Unexpected identity scope."
        )

        pair_order = list(combinations(modes, 2))

        reference = modes[0]
        alternatives = modes[1:]

        group_grid = np.zeros((6, 10), dtype=int)

        fig_group, ax_group = plt.subplots(figsize=(14, 5.5))
        fig_pairs, axes = plt.subplots(2, 3, figsize=(16, 8))

        fig_dist, dist_axes = plt.subplots(
            2, 3,
            figsize=(15, 9),
            constrained_layout=True
        )

        points = {
            k: {m: [] for m in alternatives}
            for k in METRICS
        }

        for i, (method, _, _, _) in enumerate(METHODS):

            mk = sorted(
                [k for k in keys if k[1] == method],
                key=lambda k: cutoffs[k],
                reverse=method in ("TAN_Islands", "VOL_Islands")
            )

            require(len(mk) == 10, "Expected ten cutoffs.")

            grid = np.zeros(
                (len(pair_order), 10),
                dtype=int
            )

            hist_points = {m: [] for m in alternatives}

            for j, key in enumerate(mk):

                data = collected.get(key, {})

                meta = dict(
                    testset=pop,
                    method=method,
                    configuration=key[2],
                    cutoff=cutoffs[key]
                )

                codes = []

                for p, (a, b) in enumerate(pair_order):

                    comp = compare(data.get(a), data.get(b))

                    pairs.append({
                        **meta,
                        "reference_mode": a,
                        "comparison_mode": b,
                        **comp
                    })

                    code = STATUS.index(comp["status"])

                    codes.append(code)
                    grid[p, j] = code

                code = (
                    3 if 3 in codes else
                    2 if 2 in codes else
                    0 if 0 in codes else 1
                )

                group_grid[i, j] = code

                groups.append({
                    **meta,
                    "completed_modes": len(data),
                    "scheduled_modes": len(modes),
                    "status": STATUS[code]
                })

                x = data.get(reference)

                if x is not None:
                    for m in alternatives:
                        y = data.get(m)

                        if y is None:
                            continue

                        for k in METRICS:
                            points[k][m].append((x[k], y[k]))

                        hist_points[m].extend(
                            (
                                x["hist"].get(s, 0),
                                y["hist"].get(s, 0)
                            )
                            for s in x["hist"].keys()
                            | y["hist"].keys()
                        )

                ax_group.text(
                    j, i,
                    f"{cutoffs[key]:g}\n"
                    + ("WAIT", "PASS", "MOL2", "FAIL")[code],
                    ha="center",
                    va="center",
                    fontsize=8,
                    color="white" if code in (1, 3) else "#222222"
                )

            ax = axes.flat[i]

            ax.imshow(
                grid,
                cmap=CMAP,
                norm=NORM,
                aspect="auto"
            )

            ax.set(
                title=titles[method],
                xlabel="Cutoff",
                xticks=range(10),
                xticklabels=[f"{cutoffs[k]:g}" for k in mk],
                yticks=range(len(pair_order)),
                yticklabels=[
                    f"{LABELS[a]} / {LABELS[b]}"
                    for a, b in pair_order
                ]
            )

            ax.tick_params(labelsize=8)

            parity(
                dist_axes.flat[i],
                hist_points,
                alternatives,
                titles[method]
            )

        ax_group.imshow(
            group_grid,
            cmap=CMAP,
            norm=NORM,
            aspect="auto"
        )

        ax_group.set(
            xticks=range(10),
            xticklabels=[f"{i+1}" for i in range(10)],
            xlabel="Cutoff position (actual value shown in each cell)",
            yticks=range(6),
            yticklabels=[titles[m[0]] for m in METHODS]
        )

        fig_group.suptitle(
            f"1O86 | {SIZES[pop]:,} molecules | "
            "Identity across all scheduled modes"
        )

        legend(fig_group)

        fig_group.tight_layout(rect=(0, .13, 1, .92))

        save(
            fig_group,
            out/pop/"identity_heatmap"
        )

        fig_pairs.suptitle(
            f"1O86 | {SIZES[pop]:,} molecules | Pairwise identity"
        )

        legend(fig_pairs)

        fig_pairs.tight_layout(rect=(0, .1, 1, .94))

        save(
            fig_pairs,
            out/pop/"pairwise_identity_heatmap"
        )

        fig_dist.suptitle(
            f"1O86 | {SIZES[pop]:,} molecules | "
            "Exact island-size histogram parity\n"
            f"Counts per integer island size; reference: {LABELS[reference]}"
        )

        save(
            fig_dist,
            out/pop/"island_size_distribution_identity"
        )

        fig, axes2 = plt.subplots(
            2, 2,
            figsize=(10, 9),
            constrained_layout=True
        )

        for ax, (k, title) in zip(axes2.flat, METRICS.items()):
            parity(ax, points[k], alternatives, title)

        fig.suptitle(
            f"1O86 | {SIZES[pop]:,} molecules | "
            "Clustering-statistic parity\n"
            f"Reference: {LABELS[reference]}"
        )

        save(
            fig,
            out/pop/"clustering_statistics_identity"
        )

    csvfile(out/"identity_groups.csv", groups)
    csvfile(out/"identity_pairs.csv", pairs)

    for pop in POPS:

        g = [r for r in groups if r["testset"] == pop]
        p = [r for r in pairs if r["testset"] == pop]

        print(
            f"{pop}: "
            f"{sum(r['status']=='PASS' for r in g)}/{len(g)} exact groups; "
            f"{sum(r['status']=='PASS' for r in p)}/{len(p)} exact pairs"
        )

    return (
        sum(r["status"] == "PASS" for r in groups),
        len(groups)
    )
