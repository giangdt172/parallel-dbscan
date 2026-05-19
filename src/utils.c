#include "utils.h"

#include <errno.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

void register_mpi_point_type(MPI_Datatype *mpi_point) {
    const int blocks = 9;
    int blocklengths[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    MPI_Datatype types[9] = {MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE,
                             MPI_INT,    MPI_INT,    MPI_INT,
                             MPI_INT,    MPI_INT,    MPI_INT};
    MPI_Aint offsets[9];
    Point dummy = {0};
    MPI_Aint base;

    MPI_Get_address(&dummy, &base);
    MPI_Get_address(&dummy.x, &offsets[0]);
    MPI_Get_address(&dummy.y, &offsets[1]);
    MPI_Get_address(&dummy.z, &offsets[2]);
    MPI_Get_address(&dummy.cluster_id, &offsets[3]);
    MPI_Get_address(&dummy.global_id, &offsets[4]);
    MPI_Get_address(&dummy.is_border, &offsets[5]);
    MPI_Get_address(&dummy.is_core, &offsets[6]);
    MPI_Get_address(&dummy.owner_rank, &offsets[7]);
    MPI_Get_address(&dummy.is_ghost, &offsets[8]);

    for (int i = 0; i < blocks; i++) {
        offsets[i] -= base;
    }

    MPI_Type_create_struct(blocks, blocklengths, offsets, types, mpi_point);
    MPI_Type_commit(mpi_point);
}

int read_points_csv(const char *path, Point **points_out) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "failed to open %s: %s\n", path, strerror(errno));
        return -1;
    }

    int capacity = 1024;
    int count = 0;
    Point *points = malloc((size_t)capacity * sizeof(Point));
    if (!points) {
        fclose(fp);
        return -1;
    }

    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        double x;
        double y;
        double z;
        if (sscanf(line, " %lf , %lf , %lf", &x, &y, &z) != 3) {
            continue;
        }

        if (count == capacity) {
            capacity *= 2;
            Point *grown = realloc(points, (size_t)capacity * sizeof(Point));
            if (!grown) {
                free(points);
                fclose(fp);
                return -1;
            }
            points = grown;
        }

        points[count].x = x;
        points[count].y = y;
        points[count].z = z;
        points[count].cluster_id = UNCLASSIFIED;
        points[count].global_id = count;
        points[count].is_border = 0;
        points[count].is_core = 0;
        points[count].owner_rank = -1;
        points[count].is_ghost = 0;
        count++;
    }

    fclose(fp);
    *points_out = points;
    return count;
}

int write_points_csv(const char *path, Point *points, int n) {
    (void)mkdir("output", 0775);

    FILE *fp = fopen(path, "w");
    if (!fp) {
        fprintf(stderr, "failed to write %s: %s\n", path, strerror(errno));
        return -1;
    }

    fprintf(fp, "global_id,x,y,z,cluster_id\n");
    for (int i = 0; i < n; i++) {
        fprintf(fp, "%d,%.17g,%.17g,%.17g,%d\n", points[i].global_id,
                points[i].x, points[i].y, points[i].z, points[i].cluster_id);
    }

    fclose(fp);
    return 0;
}

int compare_points_by_global_id(const void *a, const void *b) {
    const Point *pa = a;
    const Point *pb = b;
    return (pa->global_id > pb->global_id) - (pa->global_id < pb->global_id);
}

void die_if(int condition, const char *message, MPI_Comm comm) {
    if (condition) {
        fprintf(stderr, "%s\n", message);
        MPI_Abort(comm, 1);
    }
}
