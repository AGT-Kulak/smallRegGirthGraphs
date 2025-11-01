
#include <stdbool.h>
#include <nauty.h>
#include <naututil.h>
#include <gutils.h>

// Data structure for a graph
// Based on https://github.com/AGT-Kulak/girthDiamGen/blob/main/girthDiamGraph.c
struct graph {
    graph *nautyGraph;
    graph *gCan;
    int n, k, g, m;
    int numEdges; // Number of edges in total
    set* index; // Vertices of degree < k
    int** distMatrix; // 2D |V|x|V| distance matrix
    // Only lower triangular part is used: distMatrix[i][j] with i < j
    set** legalEdges; // legalEdges[i] contains the vertices i is allowed to connect to
};

//  Macro's for nauty representation
#define FOREACH(element,nautySet,m)\
for(int element = nextelement((nautySet),m,-1); (element) >= 0;\
(element) = nextelement((nautySet),m,(element)))

#define FOREACHAFTER(element,nautySet,m,afterElement)\
for(int element = nextelement((nautySet),m,(afterElement)); (element) >= 0;\
(element) = nextelement((nautySet),m,(element)))

#define REMOVEONEEDGE(g,i,j,maxm)\
DELELEMENT(GRAPHROW(g,i,maxm),j); DELELEMENT(GRAPHROW(g,j,maxm),i)

#define deg(g,v) setsize(GRAPHROW((g)->nautyGraph,(v),(g)->m), (g)->m)

// Use this macro when you are not sure which of the two vertices i or j is smaller
#define dist(g,i,j) (i < j ? (g)->distMatrix[i][j] : (g)->distMatrix[j][i])


//  Add one edge.
// Based on GenK2
#define addEdge(g,i,j) {ADDONEEDGE((g)->nautyGraph, (i), (j), (g)->m);\
if(deg((g), i) == (g)->k) DELELEMENT((g)->index, i);\
if(deg((g), j) == (g)->k) DELELEMENT((g)->index, j);\
}

//  Remove one edge.
// Based on GenK2
#define removeEdge(g,i,j) {REMOVEONEEDGE((g)->nautyGraph, (i), (j), (g)->m);\
if(deg((g), i) == (g)->k-1) ADDELEMENT((g)->index, i);\
if(deg((g), j) == (g)->k-1) ADDELEMENT((g)->index, j);\
}

// Data structures to do breadth-first-search and hold old legalEdges
// Source: EGR (https://github.com/JorikJooken/edgeGirthRegularGraphs)
int *distBFS1;
int *distBFS2;

int *bfsQueue;
int startQueue;
int endQueue;

int *lab, *ptn, *orbits;


// From Genk2
//  Uses Nauty to get canonical form.
void createCanonicalForm(struct graph *g, graph gCan[]) {
    DEFAULTOPTIONS_GRAPH(options);
    options.getcanon = TRUE;
    statsblk stats;
    densenauty(g->nautyGraph, lab, ptn, orbits, &options, &stats, g->m, g->n, gCan);
}


void doBFSTwoVertices(struct graph *g, int v1, int v2) {
    // Set distBFS to numVertices for all vertices
    for (int i = 0; i < g->n; i++)
        distBFS1[i] = distBFS2[i] = g->n;

    // BFS for v1
    startQueue = 0;
    endQueue = 0;
    bfsQueue[0] = v1;
    distBFS1[v1] = 0;
    while (startQueue <= endQueue) {
        int currVertex = bfsQueue[startQueue];
        startQueue++;
        FOREACH(neigh, GRAPHROW(g->nautyGraph,currVertex,g->m), g->m) {
            if (distBFS1[neigh] == g->n) {
                distBFS1[neigh] = distBFS1[currVertex] + 1;
                bfsQueue[++endQueue] = neigh;
            }
        }
    }

    // BFS for v2
    startQueue = 0;
    endQueue = 0;
    bfsQueue[0] = v2;
    distBFS2[v2] = 0;
    while (startQueue <= endQueue) {
        int currVertex = bfsQueue[startQueue];
        startQueue++;
        FOREACH(neigh, GRAPHROW(g->nautyGraph,currVertex,g->m), g->m) {
            if (distBFS2[neigh] == g->n) {
                distBFS2[neigh] = distBFS2[currVertex] + 1;
                bfsQueue[++endQueue] = neigh;
            }
        }
    }
}


// Checks if the vertices have enough legal choices, more specifically:
//  - if deg(v) < k, then need at least k - deg(v) legal choices
//  - else, nothing is checked
bool enoughChoicesLeftVertex(struct graph *g, int v) {
    return !(deg(g, v) < g->k && setsize(g->legalEdges[v], g->m) < g->k - deg(g, v));
}


// Returns true if all vertices have degree k; otherwise returns false
bool isKRegular(struct graph *g) {
    return setsize(g->index, g->m) == 0;
}


// Returns a vertex in index with the least amount of legalEdges larger than zero.
// If there is no such vertex, -1 is returned.
int getVertexMinLegalEdges(struct graph *g) {
    int vMin = -1;
    int minChoices = g->n;
    FOREACH(v, g->index, g->m) {
        if (setsize(g->legalEdges[v], g->m) < minChoices && setsize(g->legalEdges[v], g->m) != 0) {
            minChoices = setsize(g->legalEdges[v], g->m);
            vMin = v;
        }
    }
    return vMin;
}


bool makeVertexIllegalNoSave(struct graph *g, int v) {
    FOREACH(vLegal, g->legalEdges[v], g->m) {
        DELELEMENT(g->legalEdges[vLegal], v);
        if(!enoughChoicesLeftVertex(g, vLegal))
            return false;
    }
    EMPTYSET(g->legalEdges[v], g->m);
    return true;
}


bool makeEdgesIllegalDegKNoSave(struct graph *g, int v1, int v2) {
    if (deg(g, v1) == g->k)
        if (!makeVertexIllegalNoSave(g, v1))
            return false;
    if (deg(g, v2) == g->k)
        if (!makeVertexIllegalNoSave(g, v2))
            return false;
    return true;
}


bool makeEdgeIllegalNoSave(struct graph *g, int v1, int v2) {
    DELELEMENT(g->legalEdges[v1], v2);
    if(!enoughChoicesLeftVertex(g, v1))
        return false;
    DELELEMENT(g->legalEdges[v2], v1);
    return enoughChoicesLeftVertex(g, v2);
}


bool updateDistsAddEdgeNoSave(struct graph *g, int v1, int v2) {
    doBFSTwoVertices(g, v1, v2);

    // update distances and keep checking if enough choices left
    int newDist;
    FOREACH(v, g->index, g->m) {
        FOREACHAFTER(neigh, g->legalEdges[v], g->m,  v) {
            newDist = g->distMatrix[v][neigh];
            if (1 + distBFS1[v] + distBFS2[neigh] < newDist)
                newDist = 1 + distBFS1[v] + distBFS2[neigh];
            if (1 + distBFS2[v] + distBFS1[neigh] < newDist)
                newDist = 1 + distBFS2[v] + distBFS1[neigh];

            if (newDist < g->distMatrix[v][neigh]) {
                if (g->distMatrix[v][neigh] >= g->g - 1 && newDist < g->g - 1) {
                    DELELEMENT(g->legalEdges[v], neigh);
                    if (!enoughChoicesLeftVertex(g, v))
                        return false;
                    DELELEMENT(g->legalEdges[neigh], v);
                    if (!enoughChoicesLeftVertex(g, neigh))
                        return false;
                }
                g->distMatrix[v][neigh] = newDist;
            }
        }
    }
    return true;
}


void removeEdgeResetNoSave(struct graph *g, int v1, int v2) {
    // Remove edge
    removeEdge(g, v1, v2);

    FOREACH(i, g->index, g->m) {
        find_dist(g->nautyGraph, g->m, g->n, i, g->distMatrix[i]);
    }

    FOREACH(i, g->index, g->m) {
        FOREACHAFTER(j, g->index, g->m, i) {
            if (g->distMatrix[i][j] < g->g - 1) {
                DELELEMENT(g->legalEdges[i], j);
                DELELEMENT(g->legalEdges[j], i);
            } else {
                ADDELEMENT(g->legalEdges[i], j);
                ADDELEMENT(g->legalEdges[j], i);
            }
        }
    }
}


// Returns a graph of numVertices
struct graph makeEmptyGraph(int n, int k, int girth) {
    // From GenK2
    int m = SETWORDSNEEDED(n);
    struct graph g = { .n = n, .k = k, .g = girth, .m = m };

    // Allocate space for graph
    g.index = (set*)malloc(sizeof(set)*n);
    if (g.index == NULL) {
        fprintf(stderr,"Memory allocation index failed\n");
        exit(-1);
    }
    g.legalEdges = (set**)malloc(sizeof(set*)*n);
    if (g.legalEdges == NULL) {
        fprintf(stderr,"Memory allocation legalEdges failed\n");
        exit(-1);
    }
    g.distMatrix = (int**)malloc(sizeof(int*)*n);
    if (g.distMatrix == NULL) {
        fprintf(stderr,"Memory allocation distMatrix failed\n");
        exit(-1);
    }
    // Initialize every vertex as being legal to connect to every other vertex
    for (int i = 0; i < n; i++) {
        g.distMatrix[i] = (int*) malloc(sizeof(int)*n);
        if (g.distMatrix[i] == NULL) {
            fprintf(stderr,"Memory allocation g.distMatrix[%d] failed\n", i);
            exit(-1);
        }
        g.distMatrix[i][i] = 0;
        // Initialize values to n, which means they are not connected
        for (int j = i+1; j < n; j++) {
            g.distMatrix[i][j] = n;
        }

        g.legalEdges[i] = (set*) malloc((size_t)(m) * (size_t)(sizeof(set)));
        if (g.legalEdges[i] == NULL) {
            fprintf(stderr,"Memory allocation g.legalEdges[%d] failed\n", i);
            exit(-1);
        }

        // We initilaize the legalEdges to be empty! Later on this will be filled in
        EMPTYSET(g.legalEdges[i], g.m);
    }
    g.nautyGraph = (graph*)malloc((size_t)(m) * (size_t)(n * sizeof(graph)));
    if (g.nautyGraph == NULL) {
        fprintf(stderr,"Memory allocation nautyGraph failed\n");
        exit(-1);
    }

    FILLSET(g.index, m, n);

    EMPTYGRAPH(g.nautyGraph, m, n);

    // Initialize distance matrix
    for(int i = 0; i < n; i++) {
        g.distMatrix[i][i] = 0;
        // Initialize values to n, which means they are not connected
        for (int j = i+1; j < n; j++) {
            g.distMatrix[i][j] = n;
        }
    }

    return g;
}

// Frees allocated memory of the graph g
void deleteGraph(struct graph *g) {
    for (int i = 0; i < g->n; i++) {
        free(g->legalEdges[i]);
        free(g->distMatrix[i]);
    }
    free(g->legalEdges);
    free(g->distMatrix);
    free(g->index);
    free(g->nautyGraph);
}


void allocMemRegGraph(int maxn) {
    distBFS1 = (int*)malloc(sizeof(int)*maxn);
    if (distBFS1 == NULL) {
        fprintf(stderr,"Memory allocation distBFS1 failed\n");
        exit(-1);
    }

    distBFS2 = (int*)malloc(sizeof(int)*maxn);
    if (distBFS2 == NULL) {
        fprintf(stderr,"Memory allocation distBFS2 failed\n");
        exit(-1);
    }

    bfsQueue = (int*)malloc(sizeof(int)*maxn);
    if (bfsQueue == NULL) {
        fprintf(stderr,"Memory allocation bfsQueue failed\n");
        exit(-1);
    }

    lab = (int*)malloc(sizeof(int)*maxn);
    if (lab == NULL) {
        fprintf(stderr,"Memory allocation lab failed\n");
        exit(-1);
    }

    ptn = (int*)malloc(sizeof(int)*maxn);
    if (ptn == NULL) {
        fprintf(stderr,"Memory allocation ptn failed\n");
        exit(-1);
    }

    orbits = (int*)malloc(sizeof(int)*maxn);
    if (orbits == NULL) {
        fprintf(stderr,"Memory allocation orbits failed\n");
        exit(-1);
    }
}


void freeMemRegGraph() {
    free(lab);
    free(ptn);
    free(orbits);
    free(distBFS1);
    free(distBFS2);
    free(bfsQueue);
}