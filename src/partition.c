#include "partition.h"

#include <stdlib.h>

static int owner_for_z(double z, double z_min, double z_max, int nprocs) {
    if (nprocs <= 1 || z_max <= z_min) {
        return 0;
    }
    double scaled = (z - z_min) / (z_max - z_min);
    int owner = (int)(scaled * nprocs);
    if (owner < 0) {
        owner = 0;
    }
    if (owner >= nprocs) {
        owner = nprocs - 1;
    }
    return owner;
}

int partition_data(Point *all, int n, double eps, int nprocs, Point ***slabs_out,
                   int **sizes_out, double **z_min_out, double **z_max_out) {
    if (n <= 0 || nprocs <= 0) {
        return -1;
    }

    double z_min = all[0].z;
    double z_max = all[0].z;
    for (int i = 1; i < n; i++) {
        if (all[i].z < z_min) {
            z_min = all[i].z;
        }
        if (all[i].z > z_max) {
            z_max = all[i].z;
        }
    }

    Point **slabs = calloc((size_t)nprocs, sizeof(Point *));
    int *sizes = calloc((size_t)nprocs, sizeof(int));
    int *capacities = calloc((size_t)nprocs, sizeof(int));
    double *slab_min = malloc((size_t)nprocs * sizeof(double));
    double *slab_max = malloc((size_t)nprocs * sizeof(double));
    if (!slabs || !sizes || !capacities || !slab_min || !slab_max) {
        free(slabs);
        free(sizes);
        free(capacities);
        free(slab_min);
        free(slab_max);
        return -1;
    }

    double range = z_max - z_min;
    double width = nprocs > 0 ? range / nprocs : 0.0;
    for (int rank = 0; rank < nprocs; rank++) {
        slab_min[rank] = z_min + width * rank;
        slab_max[rank] = rank == nprocs - 1 ? z_max : z_min + width * (rank + 1);
    }

    for (int i = 0; i < n; i++) {
        all[i].owner_rank = owner_for_z(all[i].z, z_min, z_max, nprocs);
    }

    for (int rank = 0; rank < nprocs; rank++) {
        double lower = rank == 0 ? slab_min[rank] : slab_min[rank] - eps;
        double upper = rank == nprocs - 1 ? slab_max[rank] : slab_max[rank] + eps;

        for (int i = 0; i < n; i++) {
            if (all[i].z < lower || all[i].z > upper) {
                continue;
            }

            if (sizes[rank] == capacities[rank]) {
                int next_capacity = capacities[rank] == 0 ? 256 : capacities[rank] * 2;
                Point *grown =
                    realloc(slabs[rank], (size_t)next_capacity * sizeof(Point));
                if (!grown) {
                    free_slabs(slabs, sizes, nprocs);
                    free(capacities);
                    free(slab_min);
                    free(slab_max);
                    return -1;
                }
                slabs[rank] = grown;
                capacities[rank] = next_capacity;
            }

            Point p = all[i];
            p.cluster_id = UNCLASSIFIED;
            p.is_border = 0;
            p.is_core = 0;
            p.is_ghost = p.owner_rank != rank;
            slabs[rank][sizes[rank]++] = p;
        }
    }

    free(capacities);
    *slabs_out = slabs;
    *sizes_out = sizes;
    *z_min_out = slab_min;
    *z_max_out = slab_max;
    return 0;
}

int scatter_slabs(Point **slabs, int *sizes, MPI_Datatype mpi_point,
                  Point **my_points, int *my_size, int rank) {
    MPI_Scatter(sizes, 1, MPI_INT, my_size, 1, MPI_INT, 0, MPI_COMM_WORLD);

    *my_points = NULL;
    if (*my_size > 0) {
        *my_points = malloc((size_t)*my_size * sizeof(Point));
        if (!*my_points) {
            return -1;
        }
    }

    Point *flat = NULL;
    int *displs = NULL;
    int total = 0;

    if (rank == 0) {
        int world_size;
        MPI_Comm_size(MPI_COMM_WORLD, &world_size);
        displs = malloc((size_t)world_size * sizeof(int));
        if (!displs) {
            free(*my_points);
            *my_points = NULL;
            return -1;
        }
        for (int i = 0; i < world_size; i++) {
            displs[i] = total;
            total += sizes[i];
        }
        flat = malloc((size_t)(total > 0 ? total : 1) * sizeof(Point));
        if (!flat) {
            free(displs);
            free(*my_points);
            *my_points = NULL;
            return -1;
        }
        for (int i = 0; i < world_size; i++) {
            for (int j = 0; j < sizes[i]; j++) {
                flat[displs[i] + j] = slabs[i][j];
            }
        }
    }

    MPI_Scatterv(flat, sizes, displs, mpi_point, *my_points, *my_size,
                 mpi_point, 0, MPI_COMM_WORLD);

    free(flat);
    free(displs);
    return 0;
}

void free_slabs(Point **slabs, int *sizes, int nprocs) {
    (void)sizes;
    if (!slabs) {
        return;
    }
    for (int i = 0; i < nprocs; i++) {
        free(slabs[i]);
    }
    free(slabs);
}
