#include <iostream>
#include <vector>
#include <Eigen/Core>
#include "../GrM.h"
using namespace std;
using namespace Eigen;

class CSV
{
public:
    // field order chosen to avoid padding: 24 + 8 + 4 + 4 + 6 bools = 48 bytes
    vector<pair<VertexID, VertexID>> edges;
    int *Nedge = nullptr;
    VertexID ID;
    ui aux = 0; // scratch: edge counts while building the edges and during the initial pruning
    bool NedgeC = false;
    bool change = true;
    bool Ichange = true;
    bool IPchange = true;
    bool deleted = false;
    bool edgesDirty = false; // some edge marked removed (first == 1000000) since the last clearWrong

public:
    CSV(int eigens, VertexID IDV, ui maxDeg)
    {

        ID = IDV;
        deleted = false;
        change = true;
        Ichange = true;
    }

    CSV(ui IDV)
    {
        ID = IDV;
        deleted = false;
        change = true;
        Ichange = true;
    }

    CSV()
    {
        ID = -1;
    }
};
