// The original (pre-optimization) PILOS filter, kept for comparisons: -filter PLold.
#pragma once
#include "../GrM.h"

namespace pilos_old
{
    int SpectralMatching(int sizd, Graph *data_graph, Graph *query_graph, int twohop, ui **&candidates, ui *&candidates_count, float **&EWeight, float **&eigenVD1, int alpha, int beta, Edges ***edge_matrix, float *&eigenQS);
}
