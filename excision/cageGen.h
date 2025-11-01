
#ifndef CAGEGEN_H
#define CAGEGEN_H

#include <nauty.h>
#include <stdbool.h>

void completeGraph(graph *g, int *delVertices, int ndel, int n, int k, int minGirth, int maxm, bool verbose,
                   unsigned long long maxGraphsOut);

void allocMemCageGen(int maxn, int k);
void freeMemCageGen(int maxn, int k);

#endif //CAGEGEN_H
