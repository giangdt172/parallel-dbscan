#include "border.h"

#include <stdlib.h>

void mark_border_points(Point *pts, int n, double slab_z_min, double slab_z_max,
                        double eps) {
    for (int i = 0; i < n; i++) {
        pts[i].is_border = 0;
        if (pts[i].z <= slab_z_min + eps || pts[i].z >= slab_z_max - eps) {
            pts[i].is_border = 1;
        }
    }
}

int collect_border_points(Point *pts, int n, Point **border_out) {
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (pts[i].is_border && pts[i].cluster_id >= 0) {
            count++;
        }
    }

    Point *borders = NULL;
    if (count > 0) {
        borders = malloc((size_t)count * sizeof(Point));
        if (!borders) {
            return -1;
        }
    }

    int out = 0;
    for (int i = 0; i < n; i++) {
        if (pts[i].is_border && pts[i].cluster_id >= 0) {
            borders[out++] = pts[i];
        }
    }

    *border_out = borders;
    return count;
}

int gather_border_points(Point *my_borders, int my_border_count,
                         MPI_Datatype mpi_point, Point **all_borders_out,
                         int *total_borders_out, int rank) {
    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    int *counts = NULL;
    int *displs = NULL;
    if (rank == 0) {
        counts = malloc((size_t)world_size * sizeof(int));
        displs = malloc((size_t)world_size * sizeof(int));
        if (!counts || !displs) {
            free(counts);
            free(displs);
            return -1;
        }
    }

    MPI_Gather(&my_border_count, 1, MPI_INT, counts, 1, MPI_INT, 0,
               MPI_COMM_WORLD);

    Point *all_borders = NULL;
    int total = 0;
    if (rank == 0) {
        for (int i = 0; i < world_size; i++) {
            displs[i] = total;
            total += counts[i];
        }
        all_borders = malloc((size_t)(total > 0 ? total : 1) * sizeof(Point));
        if (!all_borders) {
            free(counts);
            free(displs);
            return -1;
        }
    }

    MPI_Gatherv(my_borders, my_border_count, mpi_point, all_borders, counts,
                displs, mpi_point, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        *all_borders_out = all_borders;
        *total_borders_out = total;
    }

    free(counts);
    free(displs);
    return 0;
}
