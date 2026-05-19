#ifndef DBSCAN_H
#define DBSCAN_H

#define UNCLASSIFIED -1
#define NOISE -2
#define CLUSTER_OFFSET 1000000

typedef struct {
    double x;
    double y;
    double z;
    int cluster_id;
    int global_id;
    int is_border;
    int is_core;
    int owner_rank;
    int is_ghost;
} Point;

void run_local_dbscan(Point *pts, int n, double eps, int min_pts, int rank);

#endif
