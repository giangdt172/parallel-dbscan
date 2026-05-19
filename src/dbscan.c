#include "dbscan.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
    int ix;
    int iy;
    int iz;
    int *point_ids;
    int count;
    int capacity;
    int used;
} Cell;

typedef struct {
    Cell *cells;
    int capacity;
    double min_x;
    double min_y;
    double min_z;
    double cell_size;
} GridIndex;

static uint64_t hash_cell(int ix, int iy, int iz) {
    uint64_t x = (uint64_t)(uint32_t)ix * 73856093u;
    uint64_t y = (uint64_t)(uint32_t)iy * 19349663u;
    uint64_t z = (uint64_t)(uint32_t)iz * 83492791u;
    return x ^ y ^ z;
}

static int next_power_of_two(int value) {
    int out = 1;
    while (out < value) {
        out <<= 1;
    }
    return out;
}

static void grid_coords(const GridIndex *grid, const Point *p, int *ix, int *iy,
                        int *iz) {
    *ix = (int)floor((p->x - grid->min_x) / grid->cell_size);
    *iy = (int)floor((p->y - grid->min_y) / grid->cell_size);
    *iz = (int)floor((p->z - grid->min_z) / grid->cell_size);
}

static Cell *grid_find_cell(GridIndex *grid, int ix, int iy, int iz,
                            int create) {
    uint64_t hash = hash_cell(ix, iy, iz);
    int mask = grid->capacity - 1;
    int slot = (int)(hash & (uint64_t)mask);

    for (;;) {
        Cell *cell = &grid->cells[slot];
        if (!cell->used) {
            if (!create) {
                return NULL;
            }
            cell->used = 1;
            cell->ix = ix;
            cell->iy = iy;
            cell->iz = iz;
            return cell;
        }
        if (cell->ix == ix && cell->iy == iy && cell->iz == iz) {
            return cell;
        }
        slot = (slot + 1) & mask;
    }
}

static int cell_append(Cell *cell, int point_id) {
    if (cell->count == cell->capacity) {
        int next_capacity = cell->capacity == 0 ? 8 : cell->capacity * 2;
        int *grown = realloc(cell->point_ids,
                             (size_t)next_capacity * sizeof(int));
        if (!grown) {
            return -1;
        }
        cell->point_ids = grown;
        cell->capacity = next_capacity;
    }
    cell->point_ids[cell->count++] = point_id;
    return 0;
}

static int grid_build(GridIndex *grid, Point *pts, int n, double eps) {
    if (n <= 0 || eps <= 0.0) {
        return -1;
    }

    grid->min_x = pts[0].x;
    grid->min_y = pts[0].y;
    grid->min_z = pts[0].z;
    for (int i = 1; i < n; i++) {
        if (pts[i].x < grid->min_x) {
            grid->min_x = pts[i].x;
        }
        if (pts[i].y < grid->min_y) {
            grid->min_y = pts[i].y;
        }
        if (pts[i].z < grid->min_z) {
            grid->min_z = pts[i].z;
        }
    }

    grid->cell_size = eps;
    grid->capacity = next_power_of_two(n * 4 + 1);
    grid->cells = calloc((size_t)grid->capacity, sizeof(Cell));
    if (!grid->cells) {
        return -1;
    }

    for (int i = 0; i < n; i++) {
        int ix;
        int iy;
        int iz;
        grid_coords(grid, &pts[i], &ix, &iy, &iz);
        Cell *cell = grid_find_cell(grid, ix, iy, iz, 1);
        if (!cell || cell_append(cell, i) != 0) {
            return -1;
        }
    }

    return 0;
}

static void grid_free(GridIndex *grid) {
    if (!grid->cells) {
        return;
    }

    for (int i = 0; i < grid->capacity; i++) {
        free(grid->cells[i].point_ids);
    }
    free(grid->cells);
    grid->cells = NULL;
}

static double distance_squared(const Point *a, const Point *b) {
    double dx = a->x - b->x;
    double dy = a->y - b->y;
    double dz = a->z - b->z;
    return dx * dx + dy * dy + dz * dz;
}

static int region_query(GridIndex *grid, Point *pts, int idx, double eps,
                        int *neighbors) {
    int ix;
    int iy;
    int iz;
    int count = 0;
    double eps2 = eps * eps;

    grid_coords(grid, &pts[idx], &ix, &iy, &iz);
    for (int dx = -1; dx <= 1; dx++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dz = -1; dz <= 1; dz++) {
                Cell *cell =
                    grid_find_cell(grid, ix + dx, iy + dy, iz + dz, 0);
                if (!cell) {
                    continue;
                }
                for (int i = 0; i < cell->count; i++) {
                    int candidate = cell->point_ids[i];
                    if (distance_squared(&pts[idx], &pts[candidate]) <= eps2) {
                        neighbors[count++] = candidate;
                    }
                }
            }
        }
    }

    return count;
}

static int expand_cluster(GridIndex *grid, Point *pts, int idx, int cluster_id,
                          double eps, int min_pts,
                          int *neighbors, int *queue, unsigned char *queued) {
    int neighbor_count = region_query(grid, pts, idx, eps, neighbors);
    if (neighbor_count < min_pts) {
        pts[idx].cluster_id = NOISE;
        pts[idx].is_core = 0;
        return 0;
    }

    pts[idx].cluster_id = cluster_id;
    pts[idx].is_core = 1;

    int head = 0;
    int tail = 0;
    for (int i = 0; i < neighbor_count; i++) {
        int neighbor = neighbors[i];
        if (!queued[neighbor]) {
            queued[neighbor] = 1;
            queue[tail++] = neighbor;
        }
    }

    while (head < tail) {
        int current = queue[head++];

        if (pts[current].cluster_id == NOISE) {
            pts[current].cluster_id = cluster_id;
        }
        if (pts[current].cluster_id != UNCLASSIFIED) {
            continue;
        }

        pts[current].cluster_id = cluster_id;
        int current_count = region_query(grid, pts, current, eps, neighbors);
        if (current_count >= min_pts) {
            pts[current].is_core = 1;
            for (int i = 0; i < current_count; i++) {
                int candidate = neighbors[i];
                if (!queued[candidate]) {
                    queued[candidate] = 1;
                    queue[tail++] = candidate;
                }
            }
        }
    }

    return 1;
}

void run_local_dbscan(Point *pts, int n, double eps, int min_pts, int rank) {
    if (n <= 0) {
        return;
    }

    for (int i = 0; i < n; i++) {
        pts[i].cluster_id = UNCLASSIFIED;
        pts[i].is_core = 0;
    }

    GridIndex grid = {0};
    if (grid_build(&grid, pts, n, eps) != 0) {
        return;
    }

    int *neighbors = malloc((size_t)n * sizeof(int));
    int *queue = malloc((size_t)n * sizeof(int));
    unsigned char *queued = malloc((size_t)n);
    if (!neighbors || !queue || !queued) {
        free(neighbors);
        free(queue);
        free(queued);
        grid_free(&grid);
        return;
    }

    int next_cluster = rank * CLUSTER_OFFSET;
    for (int i = 0; i < n; i++) {
        if (pts[i].cluster_id != UNCLASSIFIED) {
            continue;
        }
        for (int j = 0; j < n; j++) {
            queued[j] = 0;
        }
        if (expand_cluster(&grid, pts, i, next_cluster, eps, min_pts, neighbors,
                           queue, queued)) {
            next_cluster++;
        }
    }

    free(neighbors);
    free(queue);
    free(queued);
    grid_free(&grid);
}
