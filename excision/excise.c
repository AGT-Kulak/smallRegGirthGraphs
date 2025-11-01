#include <stdio.h>
#include <stdbool.h>
#include <getopt.h>

#include "cageGen.h"
#include <nauty.h>
#include <gtools.h>
#include <gutils.h>


/************************************************
 *  Excision program for (4,12), (6,12) and
 *  (k,8) where k=8,10,12 or 14
 ***********************************************/


#define USAGE \
"\nUsage: ./excise [-h -m -v]\n\n"

#define HELPTEXT \
"Finds specific (k,g-1)-graphs from given (k,g)-cages via stdin in graph6 format.\n\
This works for the input (k,g)-cages with (k,g) in { (4,12), (6,12), (8,8), (10,8),\n\
(12,8), (14,8) }. Found (k,g-1)-graphs are written to stdout in graph6 format.\n\
Auxiliary information of program execution is written to stderr.\n\n\
Underneath are the optional arguments.\n\
    -m#, --maxGraphsOut=#\n\
        the maximum number of graphs outputted for an input graph.\n\
        If this value is not set, the maximum number of outputted graphs is not limited.\n\
    -h, --help\n\
        print this help message\n\
    -v, --verbose\n\
        more verbose output on program execution.\n"


/************************************************
 *  Macros
 ***********************************************/

//  Macro for nauty representation
#define FOREACH(element,nautySet,m)\
for(int element = nextelement((nautySet),m,-1); (element) >= 0;\
(element) = nextelement((nautySet),m,(element)))

#define EVEN(n) (n % 2 == 0)


/************************************************
 *  Global variables
 ***********************************************/

int maxm;
unsigned long long maxGraphsOut = ULLONG_MAX;
bool verbose = false;


/************************************************
*  Construction functions
***********************************************/

// Given the set of vertices internalVertices, puts in leaves each vertex v
// which is adjacent to a vertex in internalVertices, but v is not element of internalVertices
void makeLeaves(graph *g, set* internalVertices, set* leaves) {
    EMPTYSET(leaves, maxm);
    FOREACH(iv, internalVertices, maxm) {
        FOREACH(nbr, GRAPHROW(g, iv, maxm), maxm) {
            if (!ISELEMENT(internalVertices, nbr) && !ISELEMENT(leaves, nbr)) {
                ADDELEMENT(leaves, nbr);
            }
        }
    }
}

// Based on output of Chat-GPT
// Completes the graph to a k-regular graph of girth at least minGirth
void eachComb(graph *g, int arr[], int start, int end, int index, int combSize,
              int* del, set* internalVertices, set* leaves,
              int n, int k, int minGirth) {
    if (index == combSize) {
        makeLeaves(g, internalVertices, leaves);
        int ctrDel = 0;
        FOREACH(el, internalVertices, maxm) {
            del[ctrDel++] = el;
        }
        completeGraph(g, del, ctrDel, n, k, minGirth, maxm, verbose, maxGraphsOut);
        return;
    }

    for (int i = start; i <= end && end - i >= combSize - index; ++i) {
        DELELEMENT(internalVertices, arr[i]);
    }
    makeLeaves(g, internalVertices, leaves);
    int ctrDel = 0;
    FOREACH(el, internalVertices, maxm) {
        del[ctrDel++] = el;
    }
    completeGraph(g, del, ctrDel, n, k, minGirth, maxm, verbose, maxGraphsOut);
}

void doExcision(graph *g, set* internalVertices, set* leaves, int startVertex1, int startVertex2, int halfGirth,
                     int n, int k, int **dist) {

    find_dist(g, maxm, n, startVertex2, dist[startVertex2]);

    set* middle = (set*)malloc((size_t)(maxm) * (size_t)(sizeof(set)));
    if (middle == NULL) {
        fprintf(stderr,"Error allocating memory for middle.\n");
        exit(-1);
    }
    EMPTYSET(middle, maxm);

    set* currFront = (set*)malloc((size_t)(maxm) * (size_t)(sizeof(set)));
    if (currFront == NULL) {
        fprintf(stderr,"Error allocating memory for currFront.\n");
        exit(-1);
    }
    EMPTYSET(currFront, maxm);

    set* nextFront = (set*)malloc((size_t)(maxm) * (size_t)(sizeof(set)));
    if (nextFront == NULL) {
        fprintf(stderr,"Error allocating memory for nextFront.\n");
        exit(-1);
    }
    EMPTYSET(nextFront, maxm);

    int numMiddleArr = 0;
    int* middleArr = (int*)malloc(n * sizeof(set));
    if (middleArr == NULL) {
        fprintf(stderr,"Error allocating memory for middleArr.\n");
        exit(-1);
    }

    for (int v = 0; v < n; v++) {
        if (dist[startVertex1][v] == halfGirth/2 && dist[startVertex2][v] == halfGirth/2) {
            ADDELEMENT(middle, v);
            middleArr[numMiddleArr++] = v;
            ADDELEMENT(currFront, v);
            ADDELEMENT(internalVertices, v);
        }
    }

    int currDist = halfGirth/2-1;

    bool addedOneExtra = false;
    while (currDist > 0) {
        for (int v = 0; v < n; v++) {
            bool nbrInCurrFront = false;
            FOREACH(nbr, GRAPHROW(g, v, maxm), maxm) {
                if (ISELEMENT(currFront, nbr)) {
                    nbrInCurrFront = true;
                    break;
                }
            }
            if (nbrInCurrFront) {
                if (dist[startVertex1][v] == currDist || dist[startVertex2][v] == currDist) {
                    if (currDist == 1 || currDist == 2 && !(k == 4 && halfGirth == 6))
                        ADDELEMENT(internalVertices, v);
                    ADDELEMENT(nextFront, v);

                    // Add extra vertex for (4,12)
                    if (!addedOneExtra && currDist == 2 && k == 4 && halfGirth == 6) {
                        addedOneExtra = true;
                        ADDELEMENT(internalVertices, v);
                    }
                }
            }
        }
        EMPTYSET(currFront, maxm);
        FOREACH(el, nextFront, maxm) {
            ADDELEMENT(currFront, el);
        }
        EMPTYSET(nextFront, maxm);
        currDist--;
    }

    // Add start and end vertex
    ADDELEMENT(internalVertices, startVertex1);
    ADDELEMENT(internalVertices, startVertex2);


    int combSize = 0;
    if (k == 6 && halfGirth == 6) {
        // Remove 3 vertices in middle array from excision set, otherwise 0
        combSize = 3;
    }
    eachComb(g, middleArr, 0, numMiddleArr - 1, 0, combSize, dist[0],
                 internalVertices, leaves, n, k, halfGirth*2-1);

    free(middle);
    free(middleArr);
    free(currFront);
    free(nextFront);
}




int main(int argc, char ** argv) {

    int opt;
    while (true) {
        int option_index = 0;
        static struct option long_options[] =
        {
            {"maxGraphsOut", required_argument, NULL, 'm'},
            {"verbose", no_argument, NULL, 'v'},
            {"help", no_argument, NULL, 'h'}
        };

        opt = getopt_long(argc, argv, "hm:v", long_options, &option_index);
        if (opt == -1) break;
        switch(opt) {
            case 'm':
                maxGraphsOut = (int) strtol(optarg, NULL, 10);
                break;
            case 'v':
                verbose = true;
                break;
            case 'h':
                fprintf(stderr, "%s\n", USAGE);
                fprintf(stderr, "%s", HELPTEXT);
                return 0;
            case '?':
                fprintf(stderr,"Error: Unknown option: %c\n", optopt);
                fprintf(stderr, "%s\n", USAGE);
                fprintf(stderr,"Use %s --help for more detailed instructions.\n", argv[0]);
                return 1;
        }
    }

    int n,initialGirth,k;
    int minDeg, minCount, maxDeg, maxCount;
    unsigned long numEdges;
    boolean eulerian;

    clock_t start = clock();

    //  Start looping over lines of stdin.
    char *graphString = NULL;
    size_t size;
    int ctrAllGraphs = 0;
    while(getline(&graphString, &size, stdin) != -1) {
        ctrAllGraphs++;

        n = graphsize(graphString);

        maxm = SETWORDSNEEDED(n);
        DYNALLSTAT(graph,g,g_sz);
        DYNALLOC2(graph,g,g_sz,maxm,n,"malloc");
        DYNALLSTAT(set,conSet,s_sz);
        DYNALLOC1(set,conSet,s_sz,maxm,"malloc");
        EMPTYSET(conSet,s_sz);
        DYNALLSTAT(set,leaves,l_sz);
        DYNALLOC1(set,leaves,l_sz,maxm,"malloc");
        EMPTYSET(leaves,l_sz);

        DYNALLSTAT(set,orbVisited,o_sz);
        DYNALLOC1(set,orbVisited,o_sz,maxm,"malloc");

        DYNALLSTAT(int,lab,lab_sz);
        DYNALLSTAT(int,ptn,ptn_sz);
        DYNALLSTAT(int,orbits,orbits_sz);
        DYNALLOC1(int,lab,lab_sz,n,"malloc");
        DYNALLOC1(int,ptn,ptn_sz,n,"malloc");
        DYNALLOC1(int,orbits,orbits_sz,n,"malloc");
        static DEFAULTOPTIONS_GRAPH(options);
        statsblk stats;

        stringtograph(graphString,g,maxm);

        degstats(g, maxm, n, &numEdges, &minDeg, &minCount, &maxDeg, &maxCount, &eulerian);

        if (minDeg != maxDeg) {
            fprintf(stderr,"Input graph %d is not regular!\n", ctrAllGraphs);
            continue;
        }
        k = minDeg;

        initialGirth = girth(g, maxm, n);

        if (!((initialGirth == 12 && (k == 4 || k == 6)) ||
              (initialGirth == 8 && k >= 8 && k <= 14 && EVEN(k)))) {
            fprintf(stderr,"Input graph %d is a (%d,%d)-graph, which is not supported.\n", ctrAllGraphs, k, initialGirth);
            continue;
        }

        int **dist = (int **)malloc(n * sizeof(int *));
        if (dist == NULL) {
            fprintf(stderr,"Memory allocation dist failed\n");
            return -1;
        }
        for (int i = 0; i < n; i++) {
            dist[i] = (int *)malloc(n * sizeof(int));
            if (dist[i] == NULL) {
                fprintf(stderr,"Memory allocation dist[%d] failed\n", i);
                return -1;
            }
        }

        densenauty(g, lab, ptn, orbits, &options, &stats, maxm, n, NULL);

        int numOrbits = 0;
        for (int i = 0; i < n; i++) {
            if (orbits[i] == i) {
                numOrbits++;
            }
        }

        fprintf(stderr, "Graph %d: n=%d, k=%d, g=%d, #o=%d\n", ctrAllGraphs, n, k, initialGirth, numOrbits);

        EMPTYSET(conSet, maxm);
        EMPTYSET(leaves, maxm);

        int halfGirth = initialGirth/2;

        allocMemCageGen(n, k);

        for (int i = 0; i < n; i++) {

            if (i == 0 && numOrbits > 1)
                continue;

            if (orbits[i] == i) {
                find_dist(g, maxm, n, i, dist[i]);

                EMPTYSET(orbVisited,o_sz);

                for (int j = i+1; j < n; j++) {
                    if (ISELEMENT(orbVisited, orbits[j]))
                        continue;
                    if (dist[i][j] == halfGirth) {
                        ADDELEMENT(orbVisited, orbits[j]);

                        if (verbose)
                            fprintf(stderr, "Delete set with u=%d v=%d at distance %d\n", i, j, halfGirth);
                        doExcision(g, conSet, leaves, i, j, halfGirth, n, k, dist);

                        EMPTYSET(conSet, maxm);
                        EMPTYSET(leaves, maxm);
                    }
                }
            }
        }

        for (int i = 0; i < n; i++) {
            free(dist[i]);
        }
        free(dist);

        freeMemCageGen(n, k);
    }

    if (verbose)
        fprintf(stderr, "Processed %d graph(s)\n", ctrAllGraphs);

    free(graphString);

    clock_t end = clock();
    double timeSpent = (double)(end - start) / CLOCKS_PER_SEC;

    fprintf(stderr, "Time excision: %f s\n", timeSpent);

    return 0;
}