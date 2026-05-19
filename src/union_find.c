#include "union_find.h"

#include <stdlib.h>

int uf_init(UnionFind *uf, int n) {
    uf->parent = malloc((size_t)n * sizeof(int));
    uf->rank = calloc((size_t)n, sizeof(int));
    uf->size = n;
    if (!uf->parent || !uf->rank) {
        free(uf->parent);
        free(uf->rank);
        uf->parent = NULL;
        uf->rank = NULL;
        uf->size = 0;
        return -1;
    }

    for (int i = 0; i < n; i++) {
        uf->parent[i] = i;
    }
    return 0;
}

int uf_find(UnionFind *uf, int x) {
    if (uf->parent[x] != x) {
        uf->parent[x] = uf_find(uf, uf->parent[x]);
    }
    return uf->parent[x];
}

void uf_union(UnionFind *uf, int a, int b) {
    int root_a = uf_find(uf, a);
    int root_b = uf_find(uf, b);

    if (root_a == root_b) {
        return;
    }

    if (uf->rank[root_a] < uf->rank[root_b]) {
        uf->parent[root_a] = root_b;
    } else if (uf->rank[root_a] > uf->rank[root_b]) {
        uf->parent[root_b] = root_a;
    } else {
        uf->parent[root_b] = root_a;
        uf->rank[root_a]++;
    }
}

void uf_free(UnionFind *uf) {
    free(uf->parent);
    free(uf->rank);
    uf->parent = NULL;
    uf->rank = NULL;
    uf->size = 0;
}
