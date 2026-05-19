#ifndef UNION_FIND_H
#define UNION_FIND_H

typedef struct {
    int *parent;
    int *rank;
    int size;
} UnionFind;

int uf_init(UnionFind *uf, int n);
int uf_find(UnionFind *uf, int x);
void uf_union(UnionFind *uf, int a, int b);
void uf_free(UnionFind *uf);

#endif
