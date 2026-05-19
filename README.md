# Parallel DBSCAN with OpenMPI

Parallel 3D DBSCAN implemented in C with OpenMPI. The program decomposes the input along the Z axis, adds epsilon-width ghost zones, runs local DBSCAN with a uniform-grid region query, merges cross-partition clusters on rank 0, and writes a deduplicated CSV for visualization.

## Layout

```text
src/                  MPI + DBSCAN implementation
data/generate_data.py Synthetic 3D dataset generator
visualize/            3D plotting script
output/               Generated CSV and PNG output
hostfile              Local 3-slot OpenMPI hostfile
```

## Build And Run

For a complete single-machine test:

```bash
make test-local
```

This generates data, builds the C program, runs a single-rank baseline, runs a local 3-rank MPI job on `localhost`, compares the two outputs modulo cluster-id renumbering, and saves `output/clusters_3d.png`.

Manual local run:

```bash
make data
make
mpirun -np 3 --hostfile hostfile ./parallel_dbscan data/dataset.csv 0.5 5
python3 visualize/plot_clusters.py output/output.csv
```

For a single-rank baseline:

```bash
mpirun -np 1 ./parallel_dbscan data/dataset.csv 0.5 5
```

The output CSV is written to `output/output.csv` with:

```text
global_id,x,y,z,cluster_id
```

`cluster_id = -2` means DBSCAN noise.

## Notes

- `hostfile` defaults to `localhost slots=3` for local development.
- For a real cluster run later, create a separate hostfile such as `hostfile.cluster` and run `mpirun -np 3 --hostfile hostfile.cluster ./parallel_dbscan data/dataset.csv 0.5 5`.
- The data generator only uses Python's standard library.
- The visualization script requires Matplotlib.
- In headless environments, use `MPLBACKEND=Agg` to save the PNG without opening a window.
