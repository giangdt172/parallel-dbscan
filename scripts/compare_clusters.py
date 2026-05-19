#!/usr/bin/env python3
import csv
import sys


def load(path):
    with open(path, newline="") as f:
        return {
            int(row["global_id"]): int(row["cluster_id"])
            for row in csv.DictReader(f)
        }


def main():
    if len(sys.argv) != 3:
        print(f"usage: {sys.argv[0]} baseline.csv candidate.csv", file=sys.stderr)
        return 2

    baseline = load(sys.argv[1])
    candidate = load(sys.argv[2])

    if set(baseline) != set(candidate):
        print("[compare] row/global_id sets differ")
        print(f"[compare] baseline rows={len(baseline)} candidate rows={len(candidate)}")
        return 1

    label_map = {}
    reverse_map = {}
    mismatches = []

    for gid in sorted(baseline):
        left = baseline[gid]
        right = candidate[gid]

        if (left == -2) != (right == -2):
            mismatches.append((gid, left, right, "noise mismatch"))
            continue

        if left >= 0:
            mapped = label_map.setdefault(left, right)
            reverse = reverse_map.setdefault(right, left)
            if mapped != right or reverse != left:
                mismatches.append((gid, left, right, "cluster mapping conflict"))

    baseline_clusters = {cid for cid in baseline.values() if cid >= 0}
    candidate_clusters = {cid for cid in candidate.values() if cid >= 0}
    baseline_noise = sum(cid == -2 for cid in baseline.values())
    candidate_noise = sum(cid == -2 for cid in candidate.values())

    print(f"[compare] rows: {len(baseline)} vs {len(candidate)}")
    print(f"[compare] clusters: {len(baseline_clusters)} vs {len(candidate_clusters)}")
    print(f"[compare] noise: {baseline_noise} vs {candidate_noise}")
    print(f"[compare] label map: {dict(sorted(label_map.items()))}")

    if mismatches:
        print(f"[compare] mismatches: {len(mismatches)}")
        for gid, left, right, reason in mismatches[:10]:
            print(f"[compare] {reason}: global_id={gid} baseline={left} candidate={right}")
        return 1

    print("[compare] OK: same clustering modulo cluster-id renumbering")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
