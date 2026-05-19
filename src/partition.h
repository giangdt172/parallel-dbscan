#ifndef PARTITION_H
#define PARTITION_H

#include <mpi.h>

#include "dbscan.h"

int partition_data(Point *all, int n, double eps, int nprocs, Point ***slabs_out,
                   int **sizes_out, double **z_min_out, double **z_max_out);
int scatter_slabs(Point **slabs, int *sizes, MPI_Datatype mpi_point,
                  Point **my_points, int *my_size, int rank);
void free_slabs(Point **slabs, int *sizes, int nprocs);

#endif
