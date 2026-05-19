#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

#include "border.h"
#include "dbscan.h"
#include "partition.h"
#include "union_find.h"
#include "utils.h"

static double point_distance_squared(const Point *a, const Point *b) {
    double dx = a->x - b->x;
    double dy = a->y - b->y;
    double dz = a->z - b->z;
    return dx * dx + dy * dy + dz * dz;
}

static int cluster_rank(int cluster_id) {
    return cluster_id / CLUSTER_OFFSET;
}

static int find_int(const int *values, int n, int value) {
    for (int i = 0; i < n; i++) {
        if (values[i] == value) {
            return i;
        }
    }
    return -1;
}

static int append_unique_int(int **values, int *n, int *capacity, int value) {
    int existing = find_int(*values, *n, value);
    if (existing >= 0) {
        return existing;
    }

    if (*n == *capacity) {
        int next_capacity = *capacity == 0 ? 64 : *capacity * 2;
        int *grown = realloc(*values, (size_t)next_capacity * sizeof(int));
        if (!grown) {
            return -1;
        }
        *values = grown;
        *capacity = next_capacity;
    }

    (*values)[*n] = value;
    (*n)++;
    return *n - 1;
}

static int collect_owned_points(Point *pts, int n, int rank, Point **owned_out) {
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (pts[i].owner_rank == rank) {
            count++;
        }
    }

    Point *owned = NULL;
    if (count > 0) {
        owned = malloc((size_t)count * sizeof(Point));
        if (!owned) {
            return -1;
        }
    }

    int out = 0;
    for (int i = 0; i < n; i++) {
        if (pts[i].owner_rank == rank) {
            pts[i].is_ghost = 0;
            owned[out++] = pts[i];
        }
    }

    *owned_out = owned;
    return count;
}

static int gather_owned_points(Point *my_owned, int my_owned_count,
                               MPI_Datatype mpi_point, Point **all_points_out,
                               int *total_points_out, int rank) {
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

    MPI_Gather(&my_owned_count, 1, MPI_INT, counts, 1, MPI_INT, 0,
               MPI_COMM_WORLD);

    Point *all_points = NULL;
    int total = 0;
    if (rank == 0) {
        for (int i = 0; i < world_size; i++) {
            displs[i] = total;
            total += counts[i];
        }
        all_points = malloc((size_t)(total > 0 ? total : 1) * sizeof(Point));
        if (!all_points) {
            free(counts);
            free(displs);
            return -1;
        }
    }

    MPI_Gatherv(my_owned, my_owned_count, mpi_point, all_points, counts, displs,
                mpi_point, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        *all_points_out = all_points;
        *total_points_out = total;
    }

    free(counts);
    free(displs);
    return 0;
}

static int merge_border_clusters(Point *borders, int n_borders, Point *points,
                                 int n_points, double eps) {
    int *cluster_ids = NULL;
    int cluster_count = 0;
    int cluster_capacity = 0;

    for (int i = 0; i < n_borders; i++) {
        if (borders[i].cluster_id >= 0 &&
            append_unique_int(&cluster_ids, &cluster_count, &cluster_capacity,
                              borders[i].cluster_id) < 0) {
            free(cluster_ids);
            return -1;
        }
    }

    for (int i = 0; i < n_points; i++) {
        if (points[i].cluster_id != NOISE) {
            continue;
        }
        for (int j = 0; j < n_borders; j++) {
            if (borders[j].cluster_id >= 0 &&
                borders[j].global_id == points[i].global_id) {
                points[i].cluster_id = borders[j].cluster_id;
                break;
            }
        }
    }

    UnionFind uf = {0};
    if (uf_init(&uf, cluster_count) != 0) {
        free(cluster_ids);
        return -1;
    }

    double eps2 = eps * eps;
    for (int i = 0; i < n_borders; i++) {
        if (borders[i].cluster_id < 0) {
            continue;
        }
        for (int j = i + 1; j < n_borders; j++) {
            if (borders[j].cluster_id < 0 ||
                cluster_rank(borders[i].cluster_id) ==
                    cluster_rank(borders[j].cluster_id)) {
                continue;
            }
            if (!borders[i].is_core && !borders[j].is_core) {
                continue;
            }
            if (point_distance_squared(&borders[i], &borders[j]) <= eps2) {
                int a = find_int(cluster_ids, cluster_count, borders[i].cluster_id);
                int b = find_int(cluster_ids, cluster_count, borders[j].cluster_id);
                if (a >= 0 && b >= 0) {
                    uf_union(&uf, a, b);
                }
            }
        }
    }

    for (int i = 0; i < n_points; i++) {
        if (points[i].cluster_id < 0) {
            continue;
        }
        int idx = find_int(cluster_ids, cluster_count, points[i].cluster_id);
        if (idx >= 0) {
            points[i].cluster_id = cluster_ids[uf_find(&uf, idx)];
        }
    }

    uf_free(&uf);
    free(cluster_ids);
    return 0;
}

static int dense_relabel(Point *points, int n) {
    int *old_ids = NULL;
    int old_count = 0;
    int old_capacity = 0;

    for (int i = 0; i < n; i++) {
        if (points[i].cluster_id < 0) {
            continue;
        }
        int idx = append_unique_int(&old_ids, &old_count, &old_capacity,
                                    points[i].cluster_id);
        if (idx < 0) {
            free(old_ids);
            return -1;
        }
        points[i].cluster_id = idx;
    }

    free(old_ids);
    return old_count;
}

static void print_usage(int rank, const char *program) {
    if (rank == 0) {
        fprintf(stderr, "usage: %s data/dataset.csv <epsilon> <min_pts>\n",
                program);
    }
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    int rank;
    int world_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    if (argc != 4) {
        print_usage(rank, argv[0]);
        MPI_Finalize();
        return 1;
    }

    const char *dataset_path = argv[1];
    double eps = atof(argv[2]);
    int min_pts = atoi(argv[3]);
    die_if(eps <= 0.0 || min_pts <= 0, "epsilon and min_pts must be positive",
           MPI_COMM_WORLD);

    MPI_Datatype mpi_point;
    register_mpi_point_type(&mpi_point);

    double total_start = MPI_Wtime();
    Point *all_input = NULL;
    Point **slabs = NULL;
    int *slab_sizes = NULL;
    double *slab_z_min = NULL;
    double *slab_z_max = NULL;
    if (rank != 0) {
        slab_z_min = malloc((size_t)world_size * sizeof(double));
        slab_z_max = malloc((size_t)world_size * sizeof(double));
        die_if(!slab_z_min || !slab_z_max, "failed to allocate slab bounds",
               MPI_COMM_WORLD);
    }

    int input_count = 0;
    int setup_ok = 1;
    if (rank == 0) {
        input_count = read_points_csv(dataset_path, &all_input);
        if (input_count <= 0) {
            setup_ok = 0;
        } else if (partition_data(all_input, input_count, eps, world_size, &slabs,
                                  &slab_sizes, &slab_z_min, &slab_z_max) != 0) {
            setup_ok = 0;
        }
    }

    MPI_Bcast(&setup_ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
    die_if(!setup_ok, "failed to read or partition input data", MPI_COMM_WORLD);
    MPI_Bcast(&input_count, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(slab_z_min, world_size, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(slab_z_max, world_size, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    double scatter_start = MPI_Wtime();
    Point *my_points = NULL;
    int my_size = 0;
    die_if(scatter_slabs(slabs, slab_sizes, mpi_point, &my_points, &my_size,
                         rank) != 0,
           "failed to scatter slabs", MPI_COMM_WORLD);
    double scatter_time = MPI_Wtime() - scatter_start;

    if (rank == 0) {
        free_slabs(slabs, slab_sizes, world_size);
        free(slab_sizes);
        free(all_input);
    }

    double dbscan_start = MPI_Wtime();
    run_local_dbscan(my_points, my_size, eps, min_pts, rank);
    double local_dbscan_time = MPI_Wtime() - dbscan_start;
    double max_dbscan_time = 0.0;
    MPI_Reduce(&local_dbscan_time, &max_dbscan_time, 1, MPI_DOUBLE, MPI_MAX, 0,
               MPI_COMM_WORLD);

    double border_start = MPI_Wtime();
    mark_border_points(my_points, my_size, slab_z_min[rank], slab_z_max[rank],
                       eps);
    Point *my_borders = NULL;
    int my_border_count = collect_border_points(my_points, my_size, &my_borders);
    die_if(my_border_count < 0, "failed to collect border points",
           MPI_COMM_WORLD);

    Point *all_borders = NULL;
    int total_borders = 0;
    die_if(gather_border_points(my_borders, my_border_count, mpi_point,
                                &all_borders, &total_borders, rank) != 0,
           "failed to gather border points", MPI_COMM_WORLD);
    double border_time = MPI_Wtime() - border_start;
    free(my_borders);

    double gather_start = MPI_Wtime();
    Point *my_owned = NULL;
    int my_owned_count = collect_owned_points(my_points, my_size, rank, &my_owned);
    die_if(my_owned_count < 0, "failed to collect owned points", MPI_COMM_WORLD);

    Point *result_points = NULL;
    int result_count = 0;
    die_if(gather_owned_points(my_owned, my_owned_count, mpi_point,
                               &result_points, &result_count, rank) != 0,
           "failed to gather result points", MPI_COMM_WORLD);
    double gather_time = MPI_Wtime() - gather_start;
    free(my_owned);
    free(my_points);

    if (rank == 0) {
        double merge_start = MPI_Wtime();
        die_if(result_count != input_count, "result count does not match input",
               MPI_COMM_WORLD);
        die_if(merge_border_clusters(all_borders, total_borders, result_points,
                                     result_count, eps) != 0,
               "failed to merge border clusters", MPI_COMM_WORLD);
        int clusters = dense_relabel(result_points, result_count);
        die_if(clusters < 0, "failed to relabel clusters", MPI_COMM_WORLD);
        qsort(result_points, (size_t)result_count, sizeof(Point),
              compare_points_by_global_id);
        die_if(write_points_csv("output/output.csv", result_points, result_count) !=
                   0,
               "failed to write output/output.csv", MPI_COMM_WORLD);
        double merge_time = MPI_Wtime() - merge_start;
        double total_time = MPI_Wtime() - total_start;

        printf("[info] points=%d processes=%d clusters=%d borders=%d\n",
               result_count, world_size, clusters, total_borders);
        printf("[time] scatter: %.4f s\n", scatter_time);
        printf("[time] local DBSCAN max: %.4f s\n", max_dbscan_time);
        printf("[time] border exchange: %.4f s\n", border_time);
        printf("[time] result gather: %.4f s\n", gather_time);
        printf("[time] merge/write: %.4f s\n", merge_time);
        printf("[time] total: %.4f s\n", total_time);
    }

    free(all_borders);
    free(result_points);
    free(slab_z_min);
    free(slab_z_max);
    MPI_Type_free(&mpi_point);
    MPI_Finalize();
    return 0;
}
