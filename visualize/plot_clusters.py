#!/usr/bin/env python3
import csv
import os
import sys

import matplotlib.cm as cm
import matplotlib.pyplot as plt


def read_output(path):
    rows = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(
                {
                    "global_id": int(row["global_id"]),
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                    "z": float(row["z"]),
                    "cluster_id": int(row["cluster_id"]),
                }
            )
    return rows


def plot(csv_path):
    rows = read_output(csv_path)
    clusters = sorted({row["cluster_id"] for row in rows if row["cluster_id"] >= 0})
    colors = cm.tab20([i / max(len(clusters), 1) for i in range(len(clusters))])
    color_by_cluster = {cluster_id: colors[i] for i, cluster_id in enumerate(clusters)}

    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_subplot(111, projection="3d")

    noise = [row for row in rows if row["cluster_id"] == -2]
    if noise:
        ax.scatter(
            [row["x"] for row in noise],
            [row["y"] for row in noise],
            [row["z"] for row in noise],
            c="lightgray",
            s=6,
            alpha=0.4,
            label="Noise",
        )

    for cluster_id in clusters:
        sub = [row for row in rows if row["cluster_id"] == cluster_id]
        ax.scatter(
            [row["x"] for row in sub],
            [row["y"] for row in sub],
            [row["z"] for row in sub],
            color=color_by_cluster[cluster_id],
            s=20,
            alpha=0.85,
            label=f"Cluster {cluster_id}",
        )

    ax.set_title(f"Parallel DBSCAN 3D - {len(clusters)} clusters found", pad=14)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")
    ax.view_init(elev=25, azim=45)
    if len(clusters) <= 24:
        ax.legend(loc="upper left", fontsize=7, ncol=2, framealpha=0.7)

    os.makedirs("output", exist_ok=True)
    plt.tight_layout()
    plt.savefig("output/clusters_3d.png", dpi=150)
    print(f"[vis] {len(clusters)} clusters, {len(noise)} noise points")
    print("[vis] saved output/clusters_3d.png")
    plt.show()


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else "output/output.csv"
    plot(path)
