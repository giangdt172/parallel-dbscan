#ifndef UTILS_H
#define UTILS_H

#include <mpi.h>

#include "dbscan.h"

void register_mpi_point_type(MPI_Datatype *mpi_point);
int read_points_csv(const char *path, Point **points_out);
int write_points_csv(const char *path, Point *points, int n);
int compare_points_by_global_id(const void *a, const void *b);
void die_if(int condition, const char *message, MPI_Comm comm);

#endif
