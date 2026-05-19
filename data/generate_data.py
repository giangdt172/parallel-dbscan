#!/usr/bin/env python3
import csv
import os
import random


def main():
    random.seed(42)
    n_per_cluster = 300
    centers = [(2, 2, 2), (7, 7, 7), (2, 8, 4), (8, 2, 6), (5, 5, 2), (3, 6, 8)]
    noise_n = 150

    points = []
    for cx, cy, cz in centers:
        for _ in range(n_per_cluster):
            points.append(
                (
                    random.gauss(cx, 0.5),
                    random.gauss(cy, 0.5),
                    random.gauss(cz, 0.5),
                )
            )

    for _ in range(noise_n):
        points.append(
            (
                random.uniform(0, 10),
                random.uniform(0, 10),
                random.uniform(0, 10),
            )
        )

    random.shuffle(points)
    os.makedirs("data", exist_ok=True)
    with open("data/dataset.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerows(points)

    print(f"Generated {len(points)} points in 3D ({len(centers)} clusters + {noise_n} noise)")


if __name__ == "__main__":
    main()
