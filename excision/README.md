# Excision

This repository part contains code and data related to the excision methods from the manuscript 
"G. Exoo, J. Goedgebeur, J. Jooken, L. Stubbe and T. Van den Eede. New small regular graphs of given girth: the cage problem and beyond, manuscript".

## Data

The directory `graphs/startGraphs` contains the $(k,g)$-graphs ($k$-regular graphs of girth $g$) in graph6 format which 
were used to excise a set of vertices, resulting in record $(k,g-1)$-graphs. More precisely, the file 
`k<x>_g<y>_n<z>.g6` contains a (`<x>`,`<y>`)-graph of order `<z>`.

The record graphs are available in graph6 format in `graphs/recordGraphs` using the same filename format. 
For all $(k,g)$, except $(4,12)$, we generated 100 record $(k,g)$-graphs (of the same order), while the program could
have generated more. For $(4,12)$ we only obtained one graph. The files `k6_g11_n7783.zip` and `k14_g7_n4716.zip` first 
need to be unzipped in order to obtain the graphs in graph6 format.

## Code

### Compilation

First, compile the C code, as follows.
```
make
```

This creates the executable `excise`.

### Execution

Usage: `./excise [-h -m -v]`


Finds specific (k,g-1)-graphs from given (k,g)-cages via stdin in graph6 format.
This works for the input (k,g)-cages with (k,g) in { (4,12), (6,12), (8,8), (10,8),
(12,8), (14,8) }. Found (k,g-1)-graphs are written to stdout in graph6
format. Auxiliary information of program execution is written to stderr.

Underneath are the optional arguments.

    -m#, --maxGraphsOut=#
        the maximum number of graphs outputted for an input graph.
        If this value is not set, the maximum number of outputted graphs is not limited.
    -h, --help
        print this help message
    -v, --verbose
        more verbose output on program execution.


### Example
To obtain 20 $(8,7)$-graphs from the $(8,8)$-cage. Execute the following command.
```
./excise -m20 <graphs/startGraphs/k8_g8_n800.g6
```
This directs the $(8,7)$-graphs to stdout. If you want to capture them in a file, you can execute the following command for instance.
```
./excise -m20 <graphs/startGraphs/k8_g8_n800.g6 1>graphs/recordGraphs/k8_g7_n774.g6
```