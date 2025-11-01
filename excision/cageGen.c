#include <stdbool.h>
#include <math.h>

#include "../regGraph.c"
#include <nauty.h>
#include <gtools.h>
#include <naututil.h>

#include "../cageGen.h"

/************************************************
 * Data structures
 ***********************************************/

//  Struct keeping counters
// based on GenK2
struct counters {
    long long unsigned int nOfGraphsVisited;
    long long unsigned int nOfPrunedDegK;
    long long unsigned int nOfPrunedAddEdge;
    long long unsigned int nOfKRegMinGirthGraphsFound;
    long long unsigned int nOfPrunedAlreadyVisited;
};

struct counters counters;


//  Struct for passing options.
// based on GenK2
struct options {
    int n, k, girth;
    int partialLevel;
    bool verbose; // True -> print more verbose output
    unsigned long long maxGraphsOut;
};


/************************************************
 * Definition's for Nauty's splay tree (from GenK2)
 ***********************************************/

typedef struct SPLAYNODE {
    graph* canonForm;
    struct SPLAYNODE *left, *right, *parent;
} SPLAYNODE;


// Graphs called with the backtrack method
SPLAYNODE ***visitedGraphs;
int nrVisitedGraphs;

#define SCAN_ARGS

#define ACTION(p)

#define INSERT_ARGS , graph gCan[], int n, int m, bool *isPresent

int compareSplayNodeToGraph(SPLAYNODE* p, graph gCan[], int n, int m);

#define COMPARE(p) compareSplayNodeToGraph(p, gCan, n, m);

#define PRESENT(p) {(*isPresent) = true;}

#define NOT_PRESENT(p) {p->canonForm = gCan; (*isPresent) = false;}

#define LOOKUP_ARGS , graph gCan[], int n, int m

#include "nauty/splay.c"


int compareSplayNodeToGraph(SPLAYNODE* p, graph gCan[], int n, int m) {
    return memcmp(p->canonForm, gCan, m * n * sizeof(graph));
}


bool addToVisitedGraphs(struct graph *g) {
    bool isPresent;
    graph* gCan = malloc(sizeof(graph)*g->n*g->m);
    createCanonicalForm(g, gCan);
    splay_insert(&visitedGraphs[g->n][g->numEdges], gCan, g->n, g->m, &isPresent);
    if(isPresent) {
        free(gCan);
    } else {
        nrVisitedGraphs++;
    }
    return isPresent;
}


int freeSplayNode(SPLAYNODE *splayNode) {
    if(splayNode != NULL) {
        int l = freeSplayNode(splayNode->left);
        int r = freeSplayNode(splayNode->right);
        free(splayNode->canonForm);
        free(splayNode);
        return r+l+1;
    }
    return 0;
}

int freeSplayTrees(int maxn, int k) {
    int sum = 0;
    for(int i = 0; i <= maxn; i++) {
        int maxedges_i = i * k >> 1;
        for (int j = 0; j <= maxedges_i; j++) {
            sum += freeSplayNode(visitedGraphs[i][j]);
            visitedGraphs[i][j] = NULL;
        }
    }
    return sum;
}





/************************************************
 * Main graph generator functions
 ***********************************************/


// Recursive backtracking function
void backtrack(struct graph *g, struct options *options, int currentVertex, int searchDepth) {

    if (counters.nOfKRegMinGirthGraphsFound >= options->maxGraphsOut)
        return;

    counters.nOfGraphsVisited++;

    // Returns true if this graph has already been visited
    if(g->numEdges <= options->partialLevel && addToVisitedGraphs(g)) {
        counters.nOfPrunedAlreadyVisited++;
        return;
    }

    if (isKRegular(g)) {
        counters.nOfKRegMinGirthGraphsFound++;
        if (options->verbose)
            fprintf(stderr, "n=%d, k=%d, minG=%d\n", g->n, g->k, g->g);
        writeg6(stdout, g->nautyGraph, g->m, g->n);
        return;
    }

    if (deg(g,currentVertex) == g->k) {
        // Only choose vertex with degree < minDeg
        currentVertex = getVertexMinLegalEdges(g);
        if (currentVertex == -1) {
            // At this point there exists a vertex, not yet of degree k,
            // that has no legal choices left. We abort.
            return;
        }
    }

    set* potentialNeighbrs = (set*)malloc((size_t)g->m * (size_t)(sizeof(set)));
    if (potentialNeighbrs == NULL) {
        fprintf(stderr,"Error allocating memory for potentialNeighbrs.\n");
        exit(-1);
    }
    EMPTYSET(potentialNeighbrs, g->m);
    FOREACH(v, g->legalEdges[currentVertex], g->m) {
        ADDELEMENT(potentialNeighbrs, v);
    }

    FOREACH(otherV, potentialNeighbrs, g->m) {
        // otherV might have been made illegal in the meanwhile
        if(!ISELEMENT(g->legalEdges[currentVertex], otherV)) {
            continue;
        }

        // Add edge
        addEdge(g, currentVertex, otherV);

        bool stillLegal = makeEdgesIllegalDegKNoSave(g, currentVertex, otherV);

        if (stillLegal) {
            stillLegal = updateDistsAddEdgeNoSave(g, currentVertex, otherV);
            g->numEdges++;
            if(stillLegal) {
                backtrack(g, options, currentVertex,searchDepth+1);
            }
            g->numEdges--;
        } else {
            counters.nOfPrunedDegK++;
        }

        // Remove edge
        removeEdgeResetNoSave(g, currentVertex, otherV);

        // Still leave added edge to be illegal
        if (!makeEdgeIllegalNoSave(g, currentVertex, otherV)) {
            break;
        }
    }

    FOREACH(otherV, potentialNeighbrs, g->m) {
        makeEdgeIllegalNoSave(g, currentVertex, otherV);
    }
    free(potentialNeighbrs);
}


// Compute distances in the graph g between vertices which are element
// of g->index.
bool computeDistsIndex(struct graph *g) {
    // Only save distance between v1 and v2 if v1 < v2
    FOREACH(v1, g->index, g->m) {

        // Don't process the last vertex in the index
        if (nextelement(g->index, g->m, v1) < 0) {
            if (!enoughChoicesLeftVertex(g, v1))
                return false;
            break;
        }

        for (int i = 0; i < g->n; i++)
            g->distMatrix[v1][i] = g->n;

        startQueue = 0;
        endQueue = 0;
        bfsQueue[0] = v1;
        g->distMatrix[v1][v1] = 0;
        while (startQueue <= endQueue) {
            int currV = bfsQueue[startQueue++];
            FOREACH(neigh, GRAPHROW(g->nautyGraph, currV, g->m), g->m) {
                if (g->distMatrix[v1][neigh] == g->n) {
                    // ADDELEMENT(visited, neigh);
                    g->distMatrix[v1][neigh] = g->distMatrix[v1][currV] + 1;
                    // Only add to queue if distance is less then g-2
                    if (g->distMatrix[v1][neigh] < g->g - 2) {
                        bfsQueue[++endQueue] = neigh;
                    }
                }
            }
        }

        // Now add all vertices distant enough to legal edges
        FOREACHAFTER(v2, g->index, g->m, v1) {
            if (g->distMatrix[v1][v2] == g->n) {
                ADDELEMENT(g->legalEdges[v1], v2);
                ADDELEMENT(g->legalEdges[v2], v1);
            }
        }

        if (!enoughChoicesLeftVertex(g, v1))
            return false;
    }

    return true;
}


// Prints information about the execution of the program.
void printExecutionInformation(struct options *options) {
    if (options->verbose) {
        fprintf(stderr, "\n--- Information (k,g)-graph generation ---\n");

        fprintf(stderr, "Number of %d-regular graphs found with %d vertices, girth at least %d: %llu\n\n",
                options->k, options->n, options->girth, counters.nOfKRegMinGirthGraphsFound);

        // fprintf(stderr,"Number of graphs visited with %d vertices: %llu\n",
        //     options->n, counters.nOfGraphsVisited);

        // fprintf(stderr,"Number of graphs pruned because already visited: %llu\n",
        //     counters.nOfPrunedAlreadyVisited);
    }
}




void completeGraph(graph *startG, int *del, int ndel, int n, int k, int minGirth, int m, bool verbose,
                   unsigned long long maxGraphsOut) {
    // Based on writeone from nauty
    int nx = n - ndel;
    int mx = SETWORDSNEEDED(nx);

    struct graph g = makeEmptyGraph(nx, k, minGirth);

    DYNALLSTAT(int,lab,lab_sz);
    DYNALLOC1(int,lab,lab_sz,nx,"delptg");

    int i, j, l;
    j = 0;
    for (i = 0; i < del[0]; ++i) lab[j++] = i;
    for (l = 1; l < ndel; ++l)
        for (i = del[l-1]+1; i < del[l]; ++i) lab[j++] = i;
    for (i = del[ndel-1]+1; i < n; ++i) lab[j++] = i;

    graph *gi, *gxi;
    for (i = 0, gxi = (set*)g.nautyGraph; i < nx; ++i, gxi += mx) {
        gi = GRAPHROW(startG,lab[i],m);
        for (j = i+1; j < nx; ++j) {
            l = lab[j];
            if (ISELEMENT(gi,l) && !ISELEMENT(GRAPHROW(g.nautyGraph, i, g.m), j)) {
                addEdge(&g, i, j);
                g.numEdges++;
            }
        }
    }

    bool stillLegal = computeDistsIndex(&g);

    if (stillLegal) {
        struct options options = {
            .n = nx, .k = k, .girth = minGirth, .partialLevel = INT_MAX, .verbose = verbose,
            .maxGraphsOut = maxGraphsOut
        };
        int currentVertex = getVertexMinLegalEdges(&g);
        backtrack(&g, &options, currentVertex, 0);
        printExecutionInformation(&options);
    }

    deleteGraph(&g);
}



void allocMemCageGen(int maxn, int k) {
    visitedGraphs = (SPLAYNODE ***) malloc(sizeof(SPLAYNODE**) * (maxn+1));
    if (visitedGraphs == NULL) {
        fprintf(stderr,"Error allocating memory for visitedGraphs.\n");
        exit(-1);
    }

    for (int i = 0; i <= maxn; i++) {
        int maxedges_i = i * k >> 1;

        visitedGraphs[i] = (SPLAYNODE **) malloc(sizeof(SPLAYNODE*) * (maxedges_i+1));
        if (visitedGraphs[i] == NULL) {
            fprintf(stderr,"Error allocating memory for visitedGraphs[%d].\n", i);
            exit(-1);
        }

        for (int j = 0; j <= maxedges_i; j++) {
            visitedGraphs[i][j] = NULL;
        }
    }

    allocMemRegGraph(maxn);
}

void freeMemCageGen(int maxn, int k) {
    freeSplayTrees(maxn, k);
    for (int i = 0; i <= maxn; i++) {
        int maxedges_i = i * k >> 1;
        for (int j = 0; j <= maxedges_i; j++) {
            free(visitedGraphs[i][j]);
        }
    }
    freeMemRegGraph();
}





