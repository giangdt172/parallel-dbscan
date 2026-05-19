#ifndef BORDER_H
#define BORDER_H

#include <mpi.h>

#include "dbscan.h"

void mark_border_points(Point *pts, int n, double slab_z_min, double slab_z_max,
                        double eps);
int collect_border_points(Point *pts, int n, Point **border_out);
int gather_border_points(Point *my_borders, int my_border_count,
                         MPI_Datatype mpi_point, Point **all_borders_out,
                         int *total_borders_out, int rank);

#endif
