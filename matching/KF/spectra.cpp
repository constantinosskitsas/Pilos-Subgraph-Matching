
#include "spectra.h"
#include "../../graph/graph.h"
#include <unordered_map>
#include "../eigenHelper.h"
#include "../GrM.h"
#include "../IO.h"
#include "../Experiments.h"
#include <utility/graphoperations.h>
#include <numeric>
#include <mutex>
#include <functional>
#include <algorithm>
#include <cstring>
#include "../EvaluateQuery.h"
using namespace std;
using namespace Eigen;
using namespace std::chrono;
std::mutex fcsMutex;
std::mutex Mymutex;
std::mutex Mymutex1;
std::mutex mtx;

// Phase timers for the PILOS filter; compiled in only with -DPILOS_PROFILE.
#ifdef PILOS_PROFILE
#define PROF_DECL auto __pt = std::chrono::high_resolution_clock::now();
#define PROF_MARK(name)                                                                                     \
    {                                                                                                      \
        auto __now = std::chrono::high_resolution_clock::now();                                            \
        std::cerr << "PROF " << name << " " << std::chrono::duration<double, std::milli>(__now - __pt).count() \
                  << " ms" << std::endl;                                                                   \
        __pt = __now;                                                                                      \
    }
#include <x86intrin.h>
struct ProfAcc
{
    const char *name;
    unsigned long long cyc = 0, n = 0;
    ProfAcc(const char *nm) : name(nm) {}
    ~ProfAcc() { std::cerr << "ACC " << name << " " << cyc / 1e6 << " Mcyc n=" << n << std::endl; }
};
#define ACC_DEF(var, name) static ProfAcc var(name);
#define ACC_BEGIN unsigned long long __acc_t0 = __rdtsc();
#define ACC_END(var)                       \
    {                                      \
        unsigned long long __t1 = __rdtsc(); \
        var.cyc += __t1 - __acc_t0;        \
        var.n++;                           \
        __acc_t0 = __t1;                   \
    }
#else
#define PROF_DECL
#define PROF_MARK(name)
#define ACC_DEF(var, name)
#define ACC_BEGIN
#define ACC_END(var)
#endif

// Per-query data shared by the PILOS refinement steps (built once per query).
//  - nl1/nl2: label counts of the 1-hop / 2-hop query neighbourhood as flat arrays
//    (qsiz x L) instead of std::map copies; nl1keys/nl2keys = number of distinct labels.
//  - nbrs: sorted query adjacency; pos[a*qsiz+b] = index of b in nbrs[a] (or -1).
//    CSV::Nedge is indexed by that position, so it needs deg(u) ints instead of qsiz.
struct PilosQuery
{
    int qsiz = 0;
    int L = 0;
    std::vector<int> label;
    std::vector<int> nl1, nl2;
    std::vector<int> nl1keys, nl2keys;
    std::vector<std::vector<ui>> nbrs;
    std::vector<int> pos;
    std::vector<int> rem; // scratch: remaining label counts (size L)

    void build(Graph *query_graph, const vector<map<ui, int>> &NLabel, const vector<map<ui, int>> &NLabel2)
    {
        qsiz = query_graph->getVerticesCount();
        L = query_graph->getLabelsCount();
        label.resize(qsiz);
        for (int u = 0; u < qsiz; u++)
            label[u] = query_graph->getVertexLabel(u);
        nl1.assign((size_t)qsiz * L, 0);
        nl2.assign((size_t)qsiz * L, 0);
        nl1keys.resize(qsiz);
        nl2keys.resize(qsiz);
        for (int u = 0; u < qsiz; u++)
        {
            for (auto &kv : NLabel[u])
                nl1[(size_t)u * L + kv.first] = kv.second;
            for (auto &kv : NLabel2[u])
                nl2[(size_t)u * L + kv.first] = kv.second;
            nl1keys[u] = NLabel[u].size();
            nl2keys[u] = NLabel2[u].size();
        }
        nbrs.resize(qsiz);
        pos.assign((size_t)qsiz * qsiz, -1);
        for (int u = 0; u < qsiz; u++)
        {
            ui cnt;
            const VertexID *nb = query_graph->getVertexNeighbors(u, cnt);
            nbrs[u].assign(nb, nb + cnt);
            std::sort(nbrs[u].begin(), nbrs[u].end());
            for (ui p = 0; p < cnt; p++)
                pos[(size_t)u * qsiz + nbrs[u][p]] = p;
        }
        rem.resize(L > 0 ? L : 1);
    }
    inline int P(int a, int b) const { return pos[(size_t)a * qsiz + b]; }

    // Position lookup of a candidate in a row. FCS[q] holds data vertices of label(q) sorted
    // by ID (deleted entries stay until the row is compacted). lrank[v] is v's rank among the
    // data vertices of its label in ID order, so a row is a subset of its label's ranks and
    // is stored as a bitmap over them with the number of set bits before every word:
    // index of v in FCS[q] = cnt[q][w] + popcount(bits[q][w] below v's bit), w = lrank[v]/64.
    // (Same result as the binary search over the row's IDs; smaller than the IDs.)
    // lrank is read at random data vertices, so it pays off only while it stays in cache:
    // for larger data graphs the rows keep their sorted IDs and find binary-searches them.
    static constexpr ui RANK_MAX_VERTICES = 2000000;
    bool useRank = false;
    std::vector<std::vector<VertexID>> ids; // binary-search mode: FCS[q][*].ID
    std::vector<ui> lrank;
    std::vector<ui> labelSize;
    std::vector<std::vector<unsigned long long>> bits;
    std::vector<std::vector<ui>> cnt;
    void buildRank(const Graph *data_graph)
    {
        const ui n = data_graph->getVerticesCount();
        useRank = n <= RANK_MAX_VERTICES;
        if (!useRank)
            return;
        labelSize.assign(data_graph->getLabelsCount() + 1, 0);
        lrank.resize(n);
        for (ui v = 0; v < n; v++)
        {
            const LabelID l = data_graph->getVertexLabel(v);
            if (l >= labelSize.size())
                labelSize.resize(l + 1, 0);
            lrank[v] = labelSize[l]++;
        }
    }
    // recompute the bitmap words and counts of row q from bitmap word w0 on
    void rebuildRow(const vector<vector<CSV>> &FCS, int q, size_t w0)
    {
        const auto &row = FCS[q];
        auto &bw = bits[q];
        auto &cw = cnt[q];
        std::fill(bw.begin() + std::min(w0, bw.size()), bw.end(), 0ULL);
        // first row entry whose rank falls in word w0 or later (row sorted by ID = by rank)
        size_t lo = 0, hi = row.size();
        while (lo < hi)
        {
            size_t mid = (lo + hi) >> 1;
            if ((lrank[row[mid].ID] >> 6) < w0)
                lo = mid + 1;
            else
                hi = mid;
        }
        for (size_t j = lo; j < row.size(); j++)
        {
            const ui r = lrank[row[j].ID];
            bw[r >> 6] |= 1ULL << (r & 63);
        }
        ui c = (w0 == 0) ? 0 : cw[w0 - 1] + (ui)__builtin_popcountll(bw[w0 - 1]);
        for (size_t w = w0; w < bw.size(); w++)
        {
            cw[w] = c;
            c += (ui)__builtin_popcountll(bw[w]);
        }
    }
    // after compaction of row q from index m (entries before m unchanged)
    void rowCompacted(const vector<vector<CSV>> &FCS, int q, size_t m)
    {
        const auto &row = FCS[q];
        if (!useRank)
        {
            auto &v = ids[q];
            v.resize(row.size());
            for (size_t j = m; j < row.size(); j++)
                v[j] = row[j].ID;
            return;
        }
        // every removed entry has a larger rank than row[m-1], so bitmap words below
        // row[m-1]'s word are unchanged
        rebuildRow(FCS, q, m == 0 ? 0 : (lrank[row[m - 1].ID] >> 6));
    }
    void buildFind(const vector<vector<CSV>> &FCS)
    {
        if (!useRank)
        {
            ids.assign(qsiz, {});
            for (int q = 0; q < qsiz; q++)
                rowCompacted(FCS, q, 0);
            return;
        }
        bits.assign(qsiz, {});
        cnt.assign(qsiz, {});
        for (int q = 0; q < qsiz; q++)
        {
            const LabelID l = label[q];
            const size_t words = ((l < (int)labelSize.size() ? labelSize[l] : 0) + 63) / 64;
            bits[q].assign(words, 0ULL);
            cnt[q].assign(words, 0);
            rebuildRow(FCS, q, 0);
        }
    }
    // index of candidate IDC in FCS[IDQ] (same result as findIndBS: IDs are unique)
    inline VertexID find(VertexID IDC, VertexID IDQ) const
    {
        if (!useRank)
        {
            const std::vector<VertexID> &v = ids[IDQ];
            auto it = std::lower_bound(v.begin(), v.end(), IDC);
            if (it == v.end() || *it != IDC)
            {
                cout << "error Prob" << endl;
                cout << IDC << "IDC,IDQ" << IDQ << endl;
                return -10000;
            }
            return (VertexID)(it - v.begin());
        }
        const ui r = lrank[IDC];
        const size_t w = r >> 6;
        const auto &bw = bits[IDQ];
        if (w >= bw.size() || !((bw[w] >> (r & 63)) & 1ULL))
        {
            cout << "error Prob" << endl;
            cout << IDC << "IDC,IDQ" << IDQ << endl;
            return -10000;
        }
        return cnt[IDQ][w] + (VertexID)__builtin_popcountll(bw[w] & ((1ULL << (r & 63)) - 1));
    }

    // Row bookkeeping, so that passes and compactions only touch what changed:
    //  rowMin[q]: smallest index in FCS[q] deleted since the row was last compacted
    //             (NONE = none); rowDel[q]: how many.
    //  edgeDirtyList[q]: indices in FCS[q] whose edgesDirty went from false to true.
    //  pend[q]:   bitmap with a bit for every j where FCS[q][j].IPchange was set to true and
    //             RefinementNV has not visited it since (a superset of IPchange && !deleted).
    static constexpr size_t NONE = (size_t)-1;
    mutable std::vector<size_t> rowMin;
    mutable std::vector<size_t> rowDel;
    mutable std::vector<std::vector<ui>> edgeDirtyList;
    mutable std::vector<std::vector<unsigned long long>> pend;
    inline void markDeleted(int q, size_t idx) const
    {
        if (idx < rowMin[q])
            rowMin[q] = idx;
        rowDel[q]++;
    }
    inline void markEdgeRemoved(int q, size_t idx, CSV &c) const
    {
        if (!c.edgesDirty)
        {
            c.edgesDirty = true;
            edgeDirtyList[q].push_back((ui)idx);
        }
    }
    inline void setPend(int q, size_t idx) const { pend[q][idx >> 6] |= 1ULL << (idx & 63); }
    // recompute pend[q] for indices >= from (after a compaction moved them)
    void rebuildPend(const vector<vector<CSV>> &FCS, int q, size_t from)
    {
        const auto &row = FCS[q];
        auto &pw = pend[q];
        pw.resize((row.size() + 63) / 64);
        size_t w0 = from >> 6;
        if (w0 < pw.size())
        {
            pw[w0] &= (from & 63) ? ((1ULL << (from & 63)) - 1) : 0ULL;
            std::fill(pw.begin() + w0 + 1, pw.end(), 0ULL);
        }
        for (size_t j = from; j < row.size(); j++)
            if (row[j].IPchange && !row[j].deleted)
                pw[j >> 6] |= 1ULL << (j & 63);
    }
    void initRows(const vector<vector<CSV>> &FCS)
    {
        rowMin.assign(qsiz, NONE);
        rowDel.assign(qsiz, 0);
        edgeDirtyList.assign(qsiz, {});
        pend.assign(qsiz, {});
        for (int q = 0; q < qsiz; q++)
            rebuildPend(FCS, q, 0);
    }

};

// After the edge lists are sorted by query vertex, entries only change by being overwritten
// with first = 1000000 (and later compacted, order preserved). lower_bound on such a list
// returns a position at or before the first live entry with first >= q, and no entry before
// it can have first == q, so a forward scan from here finds the same entry as a scan from 0.
// Before sort_edges the lists are sorted by (first, second) (insertion order of
// EdgesCSBasicRL), again up to entries overwritten with first = 1000000; same argument.
static inline size_t edgePairLowerBound(const vector<pair<VertexID, VertexID>> &e, ui q, VertexID v)
{
    size_t lo = 0, hi = e.size();
    while (lo < hi)
    {
        size_t mid = (lo + hi) >> 1;
        if (e[mid].first < q || (e[mid].first == q && e[mid].second < v))
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

static inline size_t edgeLowerBound(const vector<pair<VertexID, VertexID>> &e, ui q)
{
    size_t lo = 0, hi = e.size();
    while (lo < hi)
    {
        size_t mid = (lo + hi) >> 1;
        if (e[mid].first < q)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

// Query vertices reached by the local neighbourhood of the current candidate: marks carry the
// candidate's stamp, so nothing is cleared between candidates, and count is the number of
// distinct query vertices marked (the former count of flagq[] == 1 over all query vertices).
struct QMarks
{
    ui *flagq;
    ui stamp = 0;
    ui count = 0;
    size_t n = 0;
    inline void start(ui first)
    {
        if (++stamp == 0) // wrapped: clear once
        {
            std::fill(flagq, flagq + n, 0);
            stamp = 1;
        }
        flagq[first] = stamp;
        count = 1;
    }
    inline void mark(ui x)
    {
        if (flagq[x] != stamp)
        {
            flagq[x] = stamp;
            count++;
        }
    }
};

inline bool OHEPM(CSV &cvertex, ui *flag, QMarks &flagq, ui *updated_flag, int *IDDLC,
                  LMCell **LM, int *rem2, const int *qlabel, vector<pair<VertexID, VertexID>> &q_curr, ui Omax)
{
    // flag[x] = local index + 1 (0 = unseen); updated_flag lists the flagged vertices.
    flag[cvertex.ID] = 1;
    updated_flag[0] = cvertex.ID;
    IDDLC[0]++;
    for (size_t k = 0; k < cvertex.edges.size(); k++)
    {
        const auto e = cvertex.edges[k];
        if (e.first == 1000000)
            continue;
        flagq.mark(e.first);
        if (flag[e.second] == 0)
        {
            flag[e.second] = IDDLC[0] + 1;
            updated_flag[IDDLC[0]] = e.second;
            IDDLC[0]++;
            if (IDDLC[1] > 0)
            {
                int labela = qlabel[e.first];
                if (--rem2[labela] == 0)
                    IDDLC[1]--;
            }
            if ((IDDLC[0]) > Omax)
            {
                return true;
            }
            else
            {
                LM[0][IDDLC[0] - 1] = -1;
                LM[IDDLC[0] - 1][0] = -1;
            }
        }
        q_curr.emplace_back(e);
    }
    return true;
}

inline bool OneHopEigenPM(CSV &cvertex, unordered_map<ui, ui> &ID, ui *&SID, int *IDDLC,
                          float **&LM, map<ui, int> &EvalNeigb2, map<ui, int> &EvalNeigb, Graph *query_graph, vector<pair<VertexID, VertexID>> &q_curr, ui Omax)
{

    ID.insert({cvertex.ID, 0});
    IDDLC[0] = 1;
    VertexID vx1 = 0;
    VertexID vx2 = 0;
    ui count2 = 0;
    ui stop = EvalNeigb2.size();
    ui labela = 0;
    for (int k = 0; k < cvertex.edges.size(); k++)
    {
        if (cvertex.edges[k].first == 1000000)
            continue;

        SID[cvertex.edges[k].first] = 1;
        auto result = ID.insert({cvertex.edges[k].second, IDDLC[0]});

        if (result.second)
        {
            if (IDDLC[1] > 0)
            {
                labela = query_graph->getVertexLabel(cvertex.edges[k].first);
                EvalNeigb2[labela]--;
                EvalNeigb[labela]--;
                if (EvalNeigb2[labela] == 0)
                    IDDLC[1]--;
                if (EvalNeigb[labela] == 0)
                    IDDLC[2]--;
            }
            if (IDDLC[0] > Omax)
            {
                return true;
            }
            else
            {
                LM[0][IDDLC[0]] = -1;
                LM[IDDLC[0]][0] = -1;
                IDDLC[0]++;
            }
        }
        q_curr.emplace_back(cvertex.edges[k]);
    }
    return true;
}
/*Second Hop Evaluation
 *Omax size limit to calculate eigenvalues and Omax2 limit of 2-hop
 * Extension of degree and Neighborhood safety pruning
 *Add edges in triplet format.
 */

inline bool SecHopEigenLM(vector<pair<VertexID, VertexID>> &q_curr, unordered_map<ui, ui> &ID, ui *&SID, map<ui, int> &EvalNeigb2,
                          int *IDDLC, vector<vector<CSV>> &FCS, float **&LM, Graph *query_graph, ui Omax, int qID, CSV &cvertex)
{
    pair<VertexID, VertexID> temp1;
    VertexID tempxx = 0;
    vector<VertexID> temp2;
    VertexID vx1 = 0;
    VertexID vx2 = 0;
    VertexID DN = 0;
    unordered_set<ui> EdgeF;
    int kk = 0;
    ui labela = 0;
    VertexID vtemp = 0;
    vector<ui> tempx;
    ui counter = 0;
    kk = 0;
    while (kk < q_curr.size())
    {
        temp1 = q_curr[kk];
        kk++;
        if (temp1.first == 1000000)
        {
            continue;
        }
        tempxx = findIndBS(FCS, temp1.second, temp1.first);
        vx1 = ID[FCS[temp1.first][tempxx].ID];
        for (int i = 0; i < FCS[temp1.first][tempxx].edges.size(); i++)
        {

            if (FCS[temp1.first][tempxx].edges[i].first == 1000000 || FCS[temp1.first][tempxx].edges[i].first == qID || FCS[temp1.first][tempxx].edges[i].second == cvertex.ID)
                continue;
            SID[FCS[temp1.first][tempxx].edges[i].first] = 1;
            vtemp = FCS[temp1.first][tempxx].edges[i].second;
            auto [it1, success] = ID.try_emplace(vtemp, IDDLC[0]);

            if (success)
            {
                vx2 = IDDLC[0];
                IDDLC[0]++;
                if (IDDLC[1] > 0)
                {
                    labela = query_graph->getVertexLabel(FCS[temp1.first][tempxx].edges[i].first);
                    EvalNeigb2[labela]--;
                    if (EvalNeigb2[labela] == 0)
                        IDDLC[1]--;
                }
                if (IDDLC[0] > Omax)

                {
                    return true;
                }
            }
            else
            {
                vx2 = ID[vtemp];
            }

            LM[vx1][vx2] = -1;
            LM[vx2][vx1] = -1;
        }
    }
    q_curr.clear();
    return (true);
}

// Positions of the q_curr neighbours in their rows, looked up PF entries ahead of use (so
// the gather loops find the records already in cache); only a few entries ahead are done,
// as the gathers usually stop early.
struct QcurrAhead
{
    static constexpr size_t PF = 6, RING = 8;
    const vector<pair<VertexID, VertexID>> &qc;
    vector<vector<CSV>> &FCS;
    const PilosQuery &Q;
    VertexID ring[RING];
    QcurrAhead(const vector<pair<VertexID, VertexID>> &q, vector<vector<CSV>> &F, const PilosQuery &QQ) : qc(q), FCS(F), Q(QQ)
    {
        for (size_t k = 0; k < PF && k < qc.size(); k++)
            look(k);
    }
    inline void look(size_t k)
    {
        if (qc[k].first == 1000000)
            return;
        ring[k % RING] = Q.find(qc[k].second, qc[k].first);
        __builtin_prefetch(&FCS[qc[k].first][ring[k % RING]]);
    }
    // record of entry kk (live); issues the lookups and prefetches for the following entries
    inline CSV &at(size_t kk)
    {
        if (kk + PF < qc.size())
            look(kk + PF);
        if (kk + 2 < qc.size() && qc[kk + 2].first != 1000000)
            __builtin_prefetch(FCS[qc[kk + 2].first][ring[(kk + 2) % RING]].edges.data());
        return FCS[qc[kk].first][ring[kk % RING]];
    }
};

inline bool SHEigenb(vector<pair<VertexID, VertexID>> &q_curr, ui *flag, QMarks &flagq, ui *updated_flag, int *rem2,
                     int *IDDLC, vector<vector<CSV>> &FCS, const PilosQuery &Q, LMCell **LM, const int *qlabel, ui Omax, int qID, CSV &cvertex, int beta)
{
    ui counter = 0;
    ui omaxUP = beta;
    QcurrAhead ahead(q_curr, FCS, Q);
#ifdef PILOS_PROFILE
    struct GStat
    {
        unsigned long long calls = 0, entries = 0, edges = 0, budget = 0, distinct = 0, qcurr = 0;
        ~GStat() { std::cerr << "STAT shEigenb calls=" << calls << " qcurr=" << qcurr << " entries=" << entries << " edges=" << edges << " exit_budget=" << budget << " exit_distinct=" << distinct << std::endl; }
    };
    static GStat gs;
    gs.calls++;
    gs.qcurr += q_curr.size();
#endif
    for (size_t kk = 0; kk < q_curr.size(); kk++)
    {
        const auto temp1 = q_curr[kk];
        if (temp1.first == 1000000)
            continue;
        CSV &nb = ahead.at(kk);
#ifdef PILOS_PROFILE
        gs.entries++;
        gs.edges += nb.edges.size();
#endif
        VertexID vx1 = flag[nb.ID] - 1;
        VertexID vx2;
        for (size_t i = 0; i < nb.edges.size(); i++)
        {
            counter++;
            const ui tlqb = nb.edges[i].first;
            const VertexID vtemp = nb.edges[i].second;
            if (tlqb == 1000000 || tlqb == (ui)qID || vtemp == cvertex.ID)
                continue;
            flagq.mark(tlqb);
            if (flag[vtemp] == 0)
            {
                if ((IDDLC[0]) > Omax)
                {
#ifdef PILOS_PROFILE
                    gs.distinct++;
#endif
                    return true;
                }
                flag[vtemp] = IDDLC[0] + 1;
                updated_flag[IDDLC[0]] = vtemp;
                vx2 = IDDLC[0];
                IDDLC[0]++;
                if (IDDLC[1] > 0)
                {
                    if (--rem2[qlabel[tlqb]] == 0)
                        IDDLC[1]--;
                }
            }
            else
            {
                vx2 = flag[vtemp] - 1;
            }
            LM[vx1][vx2] = -1;
            LM[vx2][vx1] = -1;

            if (counter > omaxUP)
            {
#ifdef PILOS_PROFILE
                gs.budget++;
#endif
                IDDLC[0] = Omax + 1;
                return true;
            }
        }
    }
    q_curr.clear();
    return (true);
}

inline bool SHEigen(vector<pair<VertexID, VertexID>> &q_curr, ui *flag, QMarks &flagq, ui *updated_flag, int *rem2,
                    int *IDDLC, vector<vector<CSV>> &FCS, const PilosQuery &Q, LMCell **LM, const int *qlabel, ui Omax, int qID, CSV &cvertex)
{
    QcurrAhead ahead(q_curr, FCS, Q);
#ifdef PILOS_PROFILE
    struct GStat
    {
        unsigned long long calls = 0, entries = 0, edges = 0, exceed = 0, qcurr = 0;
        ~GStat() { std::cerr << "STAT shEigen calls=" << calls << " qcurr=" << qcurr << " entries=" << entries << " edges=" << edges << " exceed=" << exceed << std::endl; }
    };
    static GStat gs;
    gs.calls++;
    gs.qcurr += q_curr.size();
#endif
    for (size_t kk = 0; kk < q_curr.size(); kk++)
    {
        const auto temp1 = q_curr[kk];
        if (temp1.first == 1000000)
            continue;
        CSV &nb = ahead.at(kk);
        VertexID vx1 = flag[nb.ID] - 1;
        VertexID vx2;
#ifdef PILOS_PROFILE
        gs.entries++;
#endif
        for (size_t i = 0; i < nb.edges.size(); i++)
        {
#ifdef PILOS_PROFILE
            gs.edges++;
#endif
            const ui tlqb = nb.edges[i].first;
            const VertexID vtemp = nb.edges[i].second;
            if (tlqb == 1000000 || tlqb == (ui)qID || vtemp == cvertex.ID)
                continue;
            flagq.mark(tlqb);
            if (flag[vtemp] == 0)
            {
                flag[vtemp] = (IDDLC[0] + 1);
                updated_flag[IDDLC[0]] = vtemp;
                vx2 = IDDLC[0];
                IDDLC[0]++;
                if (IDDLC[1] > 0)
                {
                    if (--rem2[qlabel[tlqb]] == 0)
                        IDDLC[1]--;
                }
                if (IDDLC[0] > Omax)
                {
#ifdef PILOS_PROFILE
                    gs.exceed++;
#endif
                    return true;
                }
            }
            else
            {
                vx2 = flag[vtemp] - 1;
            }
            LM[vx1][vx2] = -1;
            LM[vx2][vx1] = -1;
        }
    }
    q_curr.clear();
    return (true);
}

inline bool SecHopEigenLMbeta(vector<pair<VertexID, VertexID>> &q_curr, unordered_map<ui, ui> &ID, ui *&SID, map<ui, int> &EvalNeigb2,
                              int *IDDLC, vector<vector<CSV>> &FCS, float **&LM, Graph *query_graph, ui Omax, int qID, CSV &cvertex, int beta)
{
    pair<VertexID, VertexID> temp1;
    VertexID tempxx = 0;
    vector<VertexID> temp2;
    VertexID vx1 = 0;
    VertexID vx2 = 0;
    VertexID DN = 0;
    unordered_set<ui> EdgeF;
    int kk = 0;
    ui labela = 0;
    VertexID vtemp = 0;
    vector<ui> tempx;
    ui counter = 0;
    kk = 0;
    ui omaxUP = beta;
    while (kk < q_curr.size())
    {
        temp1 = q_curr[kk];
        kk++;
        if (temp1.first == 1000000)
        {

            continue;
        }

        tempxx = findIndBS(FCS, temp1.second, temp1.first);
        vx1 = ID[FCS[temp1.first][tempxx].ID];
        for (int i = 0; i < FCS[temp1.first][tempxx].edges.size(); i++)
        {
            counter++;
            if (FCS[temp1.first][tempxx].edges[i].first == 1000000 || FCS[temp1.first][tempxx].edges[i].first == qID || FCS[temp1.first][tempxx].edges[i].first == qID || FCS[temp1.first][tempxx].edges[i].second == cvertex.ID)
                continue;
            SID[FCS[temp1.first][tempxx].edges[i].first] = 1;
            vtemp = FCS[temp1.first][tempxx].edges[i].second;
            auto [it1, success] = ID.try_emplace(vtemp, IDDLC[0]);

            if (success)
            {
                vx2 = IDDLC[0];
                IDDLC[0]++;
                if (IDDLC[1] > 0)
                {
                    labela = query_graph->getVertexLabel(FCS[temp1.first][tempxx].edges[i].first);
                    EvalNeigb2[labela]--;
                    if (EvalNeigb2[labela] == 0)
                        IDDLC[1]--;
                }
                if (IDDLC[0] > Omax)
                {
                    return true;
                }
            }
            else
            {
                vx2 = ID[vtemp];
            }
            LM[vx1][vx2] = -1;
            LM[vx2][vx1] = -1;
            if (counter > omaxUP)
            {
                IDDLC[0] = Omax + 1;
                return true;
            }
        }
    }
    q_curr.clear();
    return (true);
}

void ExtractSecHopIndex(vector<ui> &Deg, int **&Qindex2, Graph *query_graph, int qsiz)
{
    const VertexID *u_nbrs;
    ui u_nbrs_count;
    const VertexID *u_nbrsN;
    ui u_nbrs_countN;
    set<ui> QueryVec;
    ui labela = 0;
    for (int i = 0; i < qsiz; i++)
    {
        QueryVec.insert(i);
        for (int j = 0; j < u_nbrs_count; j++)
        { // First hop
            Qindex2[i][query_graph->getVertexLabel(u_nbrs[j])]++;
            QueryVec.insert(u_nbrs[j]).second;
            // second Hop
            u_nbrsN = query_graph->getVertexNeighbors(u_nbrs[j], u_nbrs_countN);
            for (int k = 0; k < u_nbrs_countN; k++)
            {

                if (QueryVec.insert(u_nbrsN[k]).second)
                {
                    Qindex2[i][query_graph->getVertexLabel(u_nbrsN[k])]++;
                }
            }
        }
        Deg.emplace_back(QueryVec.size());
        QueryVec.clear();
    }
}

/*Extract Label Information for the query for 2hops
 *Createas a map with Label ID and count that we can easily compare
 *with a candidate node. Self Included!
 */
void ExtractUI2h(vector<ui> &Deg, vector<map<ui, int>> &QueryNlabel2, Graph *query_graph, int qsiz, int **&VS)
{
    const VertexID *u_nbrs;
    ui u_nbrs_count;
    const VertexID *u_nbrsN;
    ui u_nbrs_countN;
    set<ui> QueryVec;
    map<ui, int> QueryVec1;
    ui labela = 0;
    // VS (and the qsiz x qsiz helper matrix) are only built when requested.
    const bool wantVS = (VS != NULL);
    std::vector<int> matrixStore(wantVS ? (size_t)qsiz * qsiz : 0, -1);
    auto matrix = [&](int r, int c) -> int & { return matrixStore[(size_t)r * qsiz + c]; };
    for (int i = 0; i < qsiz; i++)
    {
        QueryVec.insert(i);
        u_nbrs = query_graph->getVertexNeighbors(i, u_nbrs_count);

        for (int j = 0; j < u_nbrs_count; j++)
        { // First hop
            if (QueryVec.insert(u_nbrs[j]).second)
            {
                if (wantVS)
                {
                    matrix(i, u_nbrs[j]) = i;
                    matrix(u_nbrs[j], i) = i;
                }
                labela = query_graph->getVertexLabel(u_nbrs[j]);
                if (QueryVec1.count(labela) == 0)
                {
                    // Key does not exist, add it with a value of 1
                    QueryVec1[labela] = 1;
                }
                else
                {
                    // Key exists, increment its value
                    QueryVec1[labela]++;
                }
            }
            // second Hop
            u_nbrsN = query_graph->getVertexNeighbors(u_nbrs[j], u_nbrs_countN);
            for (int k = 0; k < u_nbrs_countN; k++)
            {
                if (wantVS)
                {
                    matrix(u_nbrsN[k], u_nbrs[j]) = i;
                    matrix(u_nbrs[j], u_nbrsN[k]) = i;
                }
                if (u_nbrsN[k] == i)
                    continue;
                labela = query_graph->getVertexLabel(u_nbrsN[k]);
                if (QueryVec.insert(u_nbrsN[k]).second)
                {
                    if (QueryVec1.count(labela) == 0)
                    {
                        // Key does not exist, add it with a value of 1
                        QueryVec1[labela] = 1;
                    }
                    else
                    {
                        // Key exists, increment its value
                        QueryVec1[labela]++;
                    }
                }
            }
        }
        if (wantVS)
        {
            for (int dd = 0; dd < qsiz; dd++)
            {
                int sumr = 0;
                for (int kk = 0; kk < qsiz; kk++)
                {
                    if (matrix(dd, kk) == i)
                        sumr++;
                }
                VS[i][dd] = sumr;
            }
        }
        Deg.emplace_back(QueryVec.size());
        QueryVec.clear();
        QueryNlabel2.emplace_back(QueryVec1);
        QueryVec1.clear();

        if (wantVS)
            std::sort(VS[i], VS[i] + qsiz, std::greater<int>());

    } 
}

// Neighbourhood label check of a candidate against its query vertex (1-hop label counts).
// rem is a scratch copy of the query vertex's label counts; nkeys = number of distinct labels.
inline bool OneHopEigenVG(CSV &cvertex, const int *need, int nkeys, int L, int *rem, const int *qlabel, ui *flag, ui *updated_flag)
{
    std::memcpy(rem, need, sizeof(int) * L);
    int count2 = 0;
    ui updated_flag_count = 0;
    bool ok = false;
    for (size_t k = 0; k < cvertex.edges.size(); k++)
    {
        const auto e = cvertex.edges[k];
        if (e.first == 1000000)
            continue;
        const int labela = qlabel[e.first];
        // check label only if it did not pass the check yet
        if (rem[labela] <= 0)
            continue;
        // Count only unique ID
        if (flag[e.second] != 1)
        {
            flag[e.second] = 1;
            updated_flag[updated_flag_count++] = e.second;
            if (--rem[labela] == 0)
            {
                count2++;
                if (count2 == nkeys)
                {
                    ok = true;
                    break;
                }
            }
        }
    }
    for (ui aa = 0; aa < updated_flag_count; aa++)
        flag[updated_flag[aa]] = 0;
    return ok;
}

void allocateBufferFCS1(vector<vector<CSV>> &FCS, const Graph *query_graph, ui **&candidates,
                        ui *&candidates_count, float **&EWeight)
{
    ui query_vertex_num = query_graph->getVerticesCount();
    candidates_count = new ui[query_vertex_num];
    memset(candidates_count, 0, sizeof(ui) * query_vertex_num);

    candidates = new ui *[query_vertex_num];
    //EWeight = new float *[query_vertex_num];
    for (ui i = 0; i < query_vertex_num; ++i)
    {
        candidates[i] = new ui[FCS[i].size()];
        //EWeight[i] = new float[FCS[i].size()];
    }
}
/*Extract Label Information for the query
 *Createas a map with Label ID and count that we can easily compare
 *with a candidate node
 */
void ExtractNImap(vector<map<ui, int>> &QueryNlabel, Graph *query_graph, int qsiz)
{
    const VertexID *u_nbrs;

    ui u_nbrs_count;
    for (int i = 0; i < qsiz; i++)
    {
        u_nbrs = query_graph->getVertexNeighbors(i, u_nbrs_count);
        map<ui, int> QueryVec;
        for (int j = 0; j < u_nbrs_count; j++)
        {
            ui labela = query_graph->getVertexLabel(u_nbrs[j]);
            if (QueryVec.count(labela) == 0)
            {
                // Key does not exist, add it with a value of 1
                QueryVec[labela] = 1;
            }
            else
            {
                // Key exists, increment its value
                QueryVec[labela]++;
            }
        }
        QueryNlabel.emplace_back(QueryVec);
        QueryVec.clear();
    }
}


/*Initial Pruning. After the CS creation we remove nodes that have
 *less edges that their CS.
 */
bool InitPrunTCSR(vector<vector<CSV>> &FCS, int qsiz, Graph *query_graph, const PilosQuery &Q)
{
    int jj = 0;
    ui VDP;
    VertexID i = 0;
    VertexID rev;
    bool ret = false;
    for (VertexID kk = 0; kk < qsiz; kk++)
    {
        jj = FCS[kk].size();
        VDP = query_graph->getVertexDegree(kk);
        while (jj > 0)
        {
            jj--;
            if (FCS[kk][jj].Ichange == true)
            {
                if (FCS[kk][jj].edges.size() == 0)
                {
                    ret = true;
                    FCS[kk][jj].deleted = true;
                }
                // pruning rule
                else if (FCS[kk][jj].edges.size() < VDP)
                {
                    i = 0;

                    while (i < FCS[kk][jj].edges.size())
                    {
                        if (FCS[kk][jj].edges[i].first == 1000000)
                        {
                            i++;
                            continue;
                        }
                        rev = Q.find(FCS[kk][jj].edges[i].second, FCS[kk][jj].edges[i].first);
                        FCS[FCS[kk][jj].edges[i].first][rev].Ichange = true;
                        for (size_t dd = edgePairLowerBound(FCS[FCS[kk][jj].edges[i].first][rev].edges, kk, FCS[kk][jj].ID); dd < FCS[FCS[kk][jj].edges[i].first][rev].edges.size(); dd++)
                            if (FCS[FCS[kk][jj].edges[i].first][rev].edges[dd].first == kk && FCS[FCS[kk][jj].edges[i].first][rev].edges[dd].second == FCS[kk][jj].ID)
                            {
                                FCS[FCS[kk][jj].edges[i].first][rev].edges[dd].first = 1000000;
                                FCS[FCS[kk][jj].edges[i].first][rev].edgesDirty = true;
                                i++;
                                break;
                            }
                    }
                    FCS[kk][jj].deleted = true;
                    ret = true;
                }

                FCS[kk][jj].Ichange = false;
            }
        }
    }

    return ret;
}


/* Initial pruning: a candidate keeps fewer live CS edges than the degree of its query vertex
** (or none) -> removed, repeatedly. This is a peeling process whose result is its unique
** fixpoint (the largest candidate set where every candidate has >= deg(q) live edges, as in
** k-core peeling), independent of the order of deletions. The former version (InitPrunTCSR)
** reached it with one full scan + one full compaction per round (26 rounds on large queries);
** here deletions update live counts immediately and the space is compacted once.
** Surviving candidates keep their edge lists in the same order minus the removed endpoints.
*/
// Initial pruning, same passes as the original "while (InitPrunTCSR) clearWrong" loop:
// rows in increasing query vertex order, each row from its last entry to its first; an entry
// is examined when its Ichange flag is set (all at the start, then by the deletion of a
// neighbour) and is deleted when its edge list (marked edges of the current pass included,
// as the original compared edges.size()) is empty or shorter than the query degree; its
// edges are then marked removed in the neighbours. Between passes the marked edges are
// compacted, as clearWrong did. The order matters (later checks see the marks of the pass)
// and is kept; the passes visit only the flagged entries through per-row bitmaps instead of
// scanning every candidate, and deleted entries stay in their rows (skipped) until the
// compaction at the end, as nothing reads them.
bool InitPrunExact(vector<vector<CSV>> &FCS, Graph *query_graph, const PilosQuery &Q)
{
    const int qsiz = Q.qsiz;
    std::vector<std::vector<unsigned long long>> ib(qsiz); // bit j: FCS[kk][j].Ichange
    for (int kk = 0; kk < qsiz; kk++)
    {
        const size_t n = FCS[kk].size();
        ib[kk].assign((n + 63) / 64, 0ULL);
        for (size_t j = 0; j < n; j++)
            if (FCS[kk][j].Ichange)
                ib[kk][j >> 6] |= 1ULL << (j & 63);
    }
    bool any = false;
    std::vector<std::pair<ui, ui>> dirty; // edge lists with marks in this pass
    bool ret = true;
    while (ret)
    {
        ret = false;
        for (int kk = 0; kk < qsiz; kk++)
        {
            const ui VDP = query_graph->getVertexDegree(kk);
            auto &bw = ib[kk];
            // descending sweep; bits set below the cursor during the sweep are still seen
            // in this pass (the word is re-read), bits set above it wait for the next one
            for (size_t w = bw.size(); w-- > 0;)
            {
                int top = 63;
                while (top >= 0)
                {
                    const unsigned long long mword = bw[w] & (top == 63 ? ~0ULL : ((1ULL << (top + 1)) - 1));
                    if (mword == 0)
                        break;
                    const int b = 63 - __builtin_clzll(mword);
                    bw[w] &= ~(1ULL << b);
                    top = b - 1;
                    const size_t jj = (w << 6) + b;
                    CSV &cv = FCS[kk][jj];
                    if (cv.deleted) // removed by the compaction after an earlier pass
                        continue;
                    if (cv.edges.size() == 0)
                    {
                        ret = true;
                        cv.deleted = true;
                    }
                    else if (cv.edges.size() < VDP)
                    {
                        for (size_t e = 0; e < cv.edges.size(); e++)
                        {
                            const ui qn = cv.edges[e].first;
                            if (qn == 1000000)
                                continue;
                            const VertexID rev = Q.find(cv.edges[e].second, qn);
                            CSV &nb = FCS[qn][rev];
                            nb.Ichange = true;
                            ib[qn][rev >> 6] |= 1ULL << (rev & 63);
                            for (size_t dd = edgePairLowerBound(nb.edges, kk, cv.ID); dd < nb.edges.size(); dd++)
                                if (nb.edges[dd].first == (ui)kk && nb.edges[dd].second == cv.ID)
                                {
                                    nb.edges[dd].first = 1000000;
                                    if (!nb.edgesDirty)
                                    {
                                        nb.edgesDirty = true;
                                        dirty.emplace_back(qn, rev);
                                    }
                                    break;
                                }
                        }
                        cv.deleted = true;
                        ret = true;
                    }
                    cv.Ichange = false;
                }
            }
        }
        if (ret)
        {
            any = true;
            for (auto &d : dirty) // clearWrong: drop the marked edges
            {
                CSV &c = FCS[d.first][d.second];
                auto ne = remove_if(c.edges.begin(), c.edges.end(), [](const pair<VertexID, VertexID> &edge)
                                    { return edge.first == 1000000; });
                c.edges.erase(ne, c.edges.end());
                c.edgesDirty = false;
            }
            dirty.clear();
        }
    }
    return any;
}

/*Add edges to the candidate space based on the paper rules.
 */

// The edge lists are built in the same order as the former single loop. When the candidate
// space is dense (many matches per scanned candidate, measured on a sample at the start of a
// counting pass) the loops run twice: the first pass counts the edges each candidate gets
// (kept in CSV::aux, free at this point) and the second appends into exactly reserved lists,
// which removes the vector regrowth and its spare capacity. When it is sparse the counting
// pass would cost more than the regrowth it saves, so it is abandoned and a single pass runs.
// Either way the edge lists are identical. The label-offset entry and the neighbour slice of
// candidates further down the (ID-sorted) row are prefetched.
void EdgesCSBasicRL(vector<vector<CSV>> &FCS, int qsiz, int dsiz, Graph *data_graph, Graph *query_graph, ui *&flag, ui *&updated_flag)
{
    for (int a = 0; a < qsiz; a++)
        for (auto &c : FCS[a])
            c.aux = 0;
    // candidate scans of a pass; the density is measured on the first 1/32 of them
    unsigned long long totalScans = 0;
    for (VertexID a = 0; a < (VertexID)qsiz; a++)
    {
        ui cnt = 0;
        const VertexID *nb = query_graph->getVertexNeighbors(a, cnt);
        for (ui c = 0; c < cnt; c++)
            if (nb[c] >= a)
                totalScans += FCS[a].size();
    }
    const unsigned long long SAMPLE_SCANS = std::max<unsigned long long>(20000, totalScans / 32);
    // returns false when the counting pass decided to stop (sparse sample)
    auto run = [&](bool counting) -> bool
    {
        constexpr double DENSE_HITS_PER_SCAN = 1.5;
        unsigned long long hits = 0, scans = 0;
        bool decided = !counting;
        for (VertexID a = 0; a < (VertexID)qsiz; a++)
        {
            ui u_nbrs_count = 0;
            const VertexID *u_nbrs = query_graph->getVertexNeighbors(a, u_nbrs_count);
            vector<CSV> &rowA = FCS[a];
            const size_t sizA = rowA.size();
            for (VertexID c = 0; c < u_nbrs_count; c++)
            {
                // query neighbours with a smaller id already added this edge set
                const VertexID cne = u_nbrs[c];
                if (cne < a)
                    continue;
                vector<CSV> &rowN = FCS[cne];
                for (size_t nn = 0; nn < rowN.size(); nn++)
                    flag[rowN[nn].ID] = nn + 1;
                // Candidates of cne all carry cne's label, so only that label's slice of the
                // (label, id)-sorted adjacency can hit the flag: same matches, same order.
                const LabelID cneLabel = query_graph->getVertexLabel(cne);
                constexpr size_t PF1 = 16, PF2 = 8, PF3 = 4; // prefetch distances (offset entry, slice, flags)
                for (size_t b = 0; b < sizA; b++)
                {
                    if (b + PF1 < sizA)
                        __builtin_prefetch(data_graph->labelOffsetAddress(rowA[b + PF1].ID, cneLabel));
                    if (b + PF2 < sizA)
                    {
                        ui cntP;
                        __builtin_prefetch(data_graph->getNeighborsByLabel(rowA[b + PF2].ID, cneLabel, cntP));
                    }
                    if (b + PF3 < sizA)
                    {
                        ui cntP;
                        const VertexID *sp = data_graph->getNeighborsByLabel(rowA[b + PF3].ID, cneLabel, cntP);
                        for (ui e = 0; e < cntP && e < 4; e++)
                            __builtin_prefetch(&flag[sp[e]]);
                    }
                    CSV &cv = rowA[b];
                    const VertexID VID = cv.ID;
                    ui u_nbrs_countD = 0;
                    const VertexID *u_nbrsD = data_graph->getNeighborsByLabel(VID, cneLabel, u_nbrs_countD);
                    if (counting)
                    {
                        ui cnt = 0;
                        for (ui e = 0; e < u_nbrs_countD; e++)
                        {
                            const ui f = flag[u_nbrsD[e]];
                            if (f != 0)
                            {
                                cnt++;
                                rowN[f - 1].aux++;
                            }
                        }
                        cv.aux += cnt;
                        hits += cnt;
                    }
                    else
                    {
                        for (ui e = 0; e < u_nbrs_countD; e++)
                        {
                            const VertexID NID = u_nbrsD[e];
                            const ui f = flag[NID];
                            if (f != 0)
                            {
                                cv.edges.emplace_back(cne, NID);
                                rowN[f - 1].edges.emplace_back(a, VID);
                            }
                        }
                    }
                }
                scans += sizA;
                for (size_t nn = 0; nn < rowN.size(); nn++)
                    flag[rowN[nn].ID] = 0;
                if (!decided && scans >= SAMPLE_SCANS)
                {
                    decided = true;
                    if ((double)hits < DENSE_HITS_PER_SCAN * (double)scans)
                        return false;
                }
            }
        }
        return true;
    };
    if (run(true))
    {
        for (int a = 0; a < qsiz; a++)
            for (auto &c : FCS[a])
            {
                c.edges.reserve(c.aux);
                c.aux = 0;
            }
    }
    else
    {
        for (int a = 0; a < qsiz; a++)
            for (auto &c : FCS[a])
                c.aux = 0;
    }
    run(false);
}

/* Add vertices that Pass NLF and Eigen rule to candidate Space.
 * OpenData1 need to be removed from here and pass the eigenVD1 as parameter(index)
 **310 is hardcodes max number of label ID-> can be just extracted from data graph->number of Labels.
 **I preload for every label all the possible candidate nodes, so I will not have to reload them if
 **a query node has the same label.
 **Important to note by construction the nodes are ordered by ID so FCS[0][0].ID<FCS[0][1].ID
 **1)Pruning 1 l(q)=l(v) So labelsNum[reverseLab[label]] already has nodes that have the same label
 **2)Pruning 2 d(q)<=d(v) Degree
 **3)Pruning 3 LE(q)<=LE(v) top S laplacian
 **4)Pruning 4 N(q)<=N(v) Neigboorhood labels
 */

void Vertices(vector<vector<CSV>> &FCS, int qsiz, int dsiz, Graph *data_graph, Graph *query_graph, float **&eigenVq1, vector<map<ui, int>> &QueryNlabel, float **&eigenVD1)
{
    // Same per-(query vertex, data vertex) tests as before: label, degree, top-prunES
    // eigenvalue interlacing against the offline index, neighbourhood label counts.
    // Loop order is swapped: every data vertex of a label is visited once and tested for all
    // query vertices with that label, so its index row / degree / NLF entries are read once
    // instead of once per query vertex. Each query vertex still receives its candidates in
    // the order of the label list (ascending ID), and FCS[i] gets exactly its size.
    int prunES = 30;
    if (prunES > qsiz)
        prunES = qsiz - 1;

    FCS.clear();
    FCS.resize(qsiz);
    // neighbourhood label requirements as flat (label, count) lists, in the map's order
    std::vector<std::vector<std::pair<LabelID, ui>>> nlf(qsiz);
    for (int i = 0; i < qsiz; i++)
        for (auto &kv : QueryNlabel[i])
            nlf[i].emplace_back((LabelID)kv.first, (ui)kv.second);
#ifdef EIGEN_INDEX
    // The index test fails iff for some kk before the first negative query eigenvalue
    // fl(eq - ev) > 0.0001 (float difference compared as double, which also implies ev < eq).
    // With tf the largest float <= 0.0001, that is fl(eq - ev) > tf: tested without branches.
    float tf = 0.0001f;
    if ((double)tf > 0.0001)
        tf = std::nextafter(tf, 0.0f);
    std::vector<int> qK(qsiz, prunES);
    for (int i = 0; i < qsiz; i++)
        for (int kk = 0; kk < prunES; kk++)
            if (eigenVq1[i][kk] < 0)
            {
                qK[i] = kk;
                break;
            }
#endif
    std::map<LabelID, std::vector<int>> groups; // label -> query vertices (ascending)
    for (int i = 0; i < qsiz; i++)
        groups[query_graph->getVertexLabel(i)].push_back(i);

    for (auto &g : groups)
    {
        const LabelID label = g.first;
        const std::vector<int> &qs = g.second;
        ui count = 0;
        const ui *labelData = data_graph->getVerticesByLabel(label, count);
        // Query vertices of this label with the same degree, index eigenvalues (up to the
        // first negative one) and neighbourhood label counts get the same answer for every
        // data vertex: each distinct signature is tested once and its pass list shared.
        std::vector<int> sigOf(qs.size());
        std::vector<int> sigRep; // a query vertex per signature
        for (size_t t = 0; t < qs.size(); t++)
        {
            const int i = qs[t];
            int found = -1;
            for (size_t u = 0; u < sigRep.size() && found < 0; u++)
            {
                const int r = sigRep[u];
                if (query_graph->getVertexDegree(r) != query_graph->getVertexDegree(i) || nlf[r] != nlf[i])
                    continue;
#ifdef EIGEN_INDEX
                if (qK[r] != qK[i] || std::memcmp(eigenVq1[r], eigenVq1[i], sizeof(float) * qK[r]) != 0)
                    continue;
#endif
                found = (int)u;
            }
            if (found < 0)
            {
                found = (int)sigRep.size();
                sigRep.push_back(i);
            }
            sigOf[t] = found;
        }
        const size_t U = sigRep.size();
        std::vector<ui> sdeg(U);
        for (size_t u = 0; u < U; u++)
            sdeg[u] = query_graph->getVertexDegree(sigRep[u]);
        std::vector<std::vector<VertexID>> pass(U);
        ACC_DEF(accVtest, "vertices_test")
        ACC_DEF(accVrows, "vertices_rows")
        ACC_BEGIN
        constexpr ui PF = 8;
        for (ui j = 0; j < count; ++j)
        {
            if (j + PF < count)
            {
                const VertexID vp = labelData[j + PF];
                // rows are not line aligned: touch their first and last bytes' lines
                __builtin_prefetch(data_graph->labelOffsetAddress(vp, 0));
                __builtin_prefetch(data_graph->labelOffsetAddress(vp, data_graph->getLabelsCount()));
#ifdef EIGEN_INDEX
                __builtin_prefetch(eigenVD1[vp]);
                __builtin_prefetch(eigenVD1[vp] + 15);
                __builtin_prefetch(eigenVD1[vp] + 29);
#endif
            }
            const VertexID data_vertex = labelData[j];
            const ui dv = data_graph->getVertexDegree(data_vertex);
            const ui *lo = data_graph->labelOffsetAddress(data_vertex, 0);
#ifdef EIGEN_INDEX
            const float *ev = eigenVD1[data_vertex];
#endif
            for (size_t u = 0; u < U; u++)
            {
                if (dv < sdeg[u])
                    continue;
                const int i = sigRep[u];
#ifdef EIGEN_INDEX
                {
                    const float *eq = eigenVq1[i];
                    const int K = qK[i];
                    int bad = 0;
                    for (int kk = 0; kk < K; kk++)
                        bad |= (eq[kk] - ev[kk]) > tf;
                    if (bad)
                        continue;
                }
#endif
                // Neigborhood Check (count of neighbours with label l = lo[l+1] - lo[l])
                bool con = true;
                for (const auto &req : nlf[i])
                    con &= (lo[req.first + 1] - lo[req.first]) >= req.second;
                if (con)
                    pass[u].push_back(data_vertex);
            }
        }
        ACC_END(accVtest)
        for (size_t t = 0; t < qs.size(); t++)
        {
            const std::vector<VertexID> &pl = pass[sigOf[t]];
            std::vector<CSV> &row = FCS[qs[t]];
            row.reserve(pl.size());
            for (VertexID v : pl)
                row.emplace_back(CSV(v));
        }
        ACC_END(accVrows)
    }
}


/*Removed all nodes from the Candidate space that are set to be pruned.
**While iterating we set edges to 1000000 as a max value
**and notes to csv deleted. Then we gather all the nodes and edges to
** remove them all together to avoid reallocations and reorderings
*/
inline void clearWrong(vector<vector<CSV>> &FCS)
{
    for (auto &row : FCS)
    {
        row.erase(remove_if(row.begin(), row.end(), [&](CSV &csv)
                            {
        if (csv.deleted) {
            return true;
        }
        // only candidates that had an edge marked removed need compaction
        if (csv.edgesDirty) {
            auto newEnd = remove_if(csv.edges.begin(), csv.edges.end(), [](const pair<VertexID, VertexID> &edge) {
                return edge.first == 1000000;
            });
            csv.edges.erase(newEnd, csv.edges.end());
            csv.edgesDirty = false;
        }
        return false; }),
                  row.end());
    }
}

// clearWrong that also keeps the compact id arrays in sync (only rows that lost candidates).
// Removes the marked edges (first == 1000000) of the candidates that got some since the last
// call, and compacts a row (drops its deleted candidates, keeping the order) once its deleted
// entries reach 1/ROW_COMPACT_FRACTION of it, or always when force is set; the position
// lookup and the pending bits are updated for the moved part. Between compactions deleted
// candidates and marked edges stay in place: every pass skips them, so it visits the same
// live entries in the same order (as it already did when a pass did not compact).
inline void clearWrongQ(vector<vector<CSV>> &FCS, PilosQuery &Q, bool force = false)
{
    ACC_DEF(accCW, "clearWrongQ_rows")
    ACC_DEF(accCWe, "clearWrongQ_edges")
    ACC_DEF(accCWn, "clearWrongQ_listed")
    ACC_BEGIN
    constexpr size_t ROW_COMPACT_FRACTION = 2;
    auto compactEdges = [](CSV &csv)
    {
        auto ne = remove_if(csv.edges.begin(), csv.edges.end(), [](const pair<VertexID, VertexID> &edge)
                            { return edge.first == 1000000; });
        csv.edges.erase(ne, csv.edges.end());
        csv.edgesDirty = false;
    };
    for (int q = 0; q < (int)FCS.size(); q++)
    {
        auto &row = FCS[q];
        auto &dl = Q.edgeDirtyList[q];
        for (ui idx : dl)
            if (row[idx].edgesDirty)
                compactEdges(row[idx]);
#ifdef PILOS_PROFILE
        accCWn.n += dl.size();
#endif
        dl.clear();
        ACC_END(accCWe)
        size_t m = Q.rowMin[q];
        if (force)
            m = 0;
        else if (m == PilosQuery::NONE || Q.rowDel[q] * ROW_COMPACT_FRACTION < row.size())
            continue;
        Q.rowMin[q] = PilosQuery::NONE;
        Q.rowDel[q] = 0;
        const size_t before = row.size();
        auto newEnd = remove_if(row.begin() + m, row.end(), [&](CSV &csv)
                                {
            if (csv.deleted)
                return true;
            if (csv.edgesDirty) // only possible when forced (the initial pruning does not list them)
                compactEdges(csv);
            return false; });
        row.erase(newEnd, row.end());
        if (row.size() != before)
        {
            Q.rowCompacted(FCS, q, m);
            Q.rebuildPend(FCS, q, m);
        }
    }
    ACC_END(accCW)
}

/*Prune Node and edges, set node to deleted and edge to 1000000.
**Also find all neigboors of node and set the edges to the pruned node to 1000000
**Checks also if the remove edge makes the node to be pruned by the Nedge rule.
*/

// Removes edge k of nb: marked (first = 1000000) until the next compaction. The edge is not
// erased right away even when that would be cheap: SHEigenb counts marked edges towards its
// beta budget, so the marks must stay until clearWrongQ exactly as in the original code.
static inline void eraseOrMark(const PilosQuery &Q, int q, size_t idx, CSV &nb, size_t k)
{
    nb.edges[k].first = 1000000;
    Q.markEdgeRemoved(q, idx, nb);
}

inline void removeVertexAndEgjesFK(vector<vector<CSV>> &FCS, const PilosQuery &Q, int i, int deli)
{
    ACC_DEF(accRmFind, "remove_find")
    ACC_DEF(accRmScan, "remove_scan")
    CSV &cv = FCS[i][deli];
    // The neighbour positions are looked up first (independent lookups, records prefetched),
    // then the neighbours are updated in the original edge order, prefetching ahead.
    thread_local std::vector<VertexID> nbPos;
    const size_t ne0 = cv.edges.size();
    nbPos.resize(ne0);
    for (size_t j = 0; j < ne0; j++)
    {
        const ui qn = cv.edges[j].first;
        if (qn == 1000000)
            continue;
        nbPos[j] = Q.find(cv.edges[j].second, qn);
        __builtin_prefetch(&FCS[qn][nbPos[j]]);
    }
    constexpr size_t PF = 4;
    for (size_t j = 0; j < ne0; j++)
    {
        if (j + PF < ne0 && cv.edges[j + PF].first != 1000000)
        {
            const ui qp = cv.edges[j + PF].first;
            const CSV &np = FCS[qp][nbPos[j + PF]];
            __builtin_prefetch(np.edges.data());
            __builtin_prefetch(np.Nedge + Q.P(qp, i));
        }
        const ui qn = cv.edges[j].first;
        if (qn == 1000000)
            continue;
        ACC_BEGIN
        const VertexID nbIdx = nbPos[j];
        CSV &nb = FCS[qn][nbIdx];
        ACC_END(accRmFind)
        nb.change = true;
        nb.IPchange = true;
        Q.setPend(qn, nbIdx);
        int &ne = nb.Nedge[Q.P(qn, i)];
        ne--;
        if (ne == 0)
            nb.NedgeC = true;
        for (size_t k = edgeLowerBound(nb.edges, i); k < nb.edges.size(); k++)
        {
            if (nb.edges[k].first == 1000000)
                continue;
            if (nb.edges[k].first == (ui)i && nb.edges[k].second == cv.ID)
            {
                eraseOrMark(Q, qn, nbIdx, nb, k);
                break;
            }
        }
        ACC_END(accRmScan)
    }
    vector<pair<VertexID, VertexID>>().swap(cv.edges); // release the list now
    cv.deleted = true;
    Q.markDeleted(i, deli);
}
// The two removal variants of the original code did the same work (the NP one only
// differed by locking a mutex in this single-threaded path).
inline void removeVertexAndEgjesFKNP(vector<vector<CSV>> &FCS, const PilosQuery &Q, int i, int deli)
{
    removeVertexAndEgjesFK(FCS, Q, i, deli);
}

int SpectralMatching(int sizd, Graph *data_graph, Graph *query_graph, int twohop, ui **&candidates, ui *&candidates_count, float **&EWeight, float **&eigenVD1, int alpha, int beta, Edges ***edge_matrix, float *&eigenQS)
{
    PROF_DECL
    ui **candidates1 = NULL;
    ui *candidates_count1 = NULL;
    int sizq = query_graph->getVerticesCount();
    ui Eprun = sizq - 3;
    Eprun = 30;
    MatrixXd eigenVq1(sizq, Eprun);
    int oMax = sizq * 3;
    oMax = 10000;
    MTcalc12(query_graph, query_graph->getGraphMaxDegree(), eigenVq1, true, Eprun, oMax);
    float **eigenQ = NULL;
    eigenQ = new float *[sizq];
    for (ui i = 0; i < sizq; ++i)
    {
        eigenQ[i] = new float[Eprun];
        for (ui j = 0; j < Eprun; j++)
        {
            eigenQ[i][j] = eigenVq1(i, j);
        }
    }
    PROF_MARK("query_eigen")
    return PILOS(data_graph, query_graph, eigenQ, twohop, candidates, candidates_count, EWeight, eigenVD1, alpha, beta, edge_matrix);
}

/*Assuming FCS[i][j].ID is sorted we cand find any j given IDC=i and IDQ=FCS[i][j].ID with Binary search.
**Keep in mind sorted properties have to be kept when removing elements.
*/
inline VertexID findIndBS(vector<vector<CSV>> &FCS, VertexID IDC, VertexID IDQ)
{
    int lo = 0, hi = FCS[IDQ].size() - 1;
    int mid;
    // This below check covers all cases , so need to check
    while (hi - lo > 1)
    {
        int mid = (hi + lo) / 2;
        if (FCS[IDQ][mid].ID < IDC)
        {
            lo = mid + 1;
        }
        else
        {
            hi = mid;
        }
    }
    if (FCS[IDQ][lo].ID == IDC)
    {
        return lo;
    }
    else if (FCS[IDQ][hi].ID == IDC)
    {
        return hi;
    }
    cout << "error Prob" << endl;
    cout << IDC << "IDC,IDQ" << IDQ << endl;
    return -10000;
}
//for memory less requirements check map solution
/*Degree check for every node so we avoid computations in the future.
**Assuming that to be here the degree check is valid
**For every query vertex the node has to have at least 1 edge in
**a neigborhood candidate space. We start by adding all the count
**for every edge and every time we remove 1 edge we decrease the count.
**
**
*/
void fillEN(vector<vector<CSV>> &FCS, const PilosQuery &Q, std::vector<int> &pool)
{
    // Nedge[p] = number of CS edges of the candidate towards query neighbour nbrs[u][p].
    // One pooled allocation, deg(u) ints per candidate (was qsiz ints each, never freed).
    const int qsiz = Q.qsiz;
    size_t total = 0;
    for (int i = 0; i < qsiz; i++)
        total += FCS[i].size() * Q.nbrs[i].size();
    pool.assign(total > 0 ? total : 1, 0);
    size_t off = 0;
    for (int i = 0; i < qsiz; i++)
    {
        const ui de = Q.nbrs[i].size();
        for (size_t j = 0; j < FCS[i].size(); j++)
        {
            CSV &cv = FCS[i][j];
            cv.Nedge = pool.data() + off;
            off += de;
            for (size_t kk = 0; kk < cv.edges.size(); kk++)
                cv.Nedge[Q.P(i, cv.edges[kk].first)]++;
            // the edge-list sort that followed fillEN, done while the list is in cache
            // (same call on the same list: same resulting order)
            std::sort(cv.edges.begin(), cv.edges.end(), [](const auto &a, const auto &b)
                      { return a.first < b.first; });
            ui sd = 0;
            for (ui p = 0; p < de; p++)
                if (cv.Nedge[p] != 0)
                    sd++;
            // No needed as to be here it passed the Degree Check
            if (de > sd)
                cv.NedgeC = true;
        }
    }
}

bool RefinementNV(const PilosQuery &Q, vector<vector<CSV>> &FCS, ui *flag, ui *updated_flag, int *rem);
bool RFNV(const PilosQuery &Q, vector<vector<CSV>> &FCS, float **&eigenVq1, const vector<ui> &DM, int alpha, int beta,
          ui *flag, ui *updated_flag, LMCell **LM, ui &lmUsed, ui *flagq, vector<pair<VertexID, VertexID>> &q_curr, MatrixXd &LapD, VectorXd &evalues, int *rem2);

int PILOS(Graph *data_graph, Graph *query_graph, float **&eigenVq1, int twohop, ui **&candidates, ui *&candidates_count, float **&EWeight, float **&eigenVD1, int alpha, int beta, Edges ***edge_matrix)
{
    PROF_DECL
    int totalCand = 0;
    int qsiz = query_graph->getVerticesCount();
    int dsiz = data_graph->getVerticesCount();
    vector<vector<CSV>> FCS;
    FCS.reserve(qsiz);
    vector<ui> DegreeK;           // Discovered nodes for 2 hop
    vector<map<ui, int>> NLabel;  // Number of Labels 1hop
    vector<map<ui, int>> NLabel2; // Number of Labels 2hop
    // Exctract 1hop label information for query graph
    ExtractNImap(NLabel, query_graph, qsiz);
    // Extract 2hop label information for query graph (the VS matrix is not used by the filter)
    int **VS = NULL;
    ExtractUI2h(DegreeK, NLabel2, query_graph, qsiz, VS);
    PilosQuery Q;
    Q.build(query_graph, NLabel, NLabel2);
    PROF_MARK("query_labels")

    Vertices(FCS, qsiz, dsiz, data_graph, query_graph, eigenVq1, NLabel, eigenVD1);
    PROF_MARK("vertices")

    // Add Edges between nodes in candidate space
    ui *flag = new ui[dsiz];
    std::fill(flag, flag + dsiz, 0);
    ui *updated_flag = new ui[dsiz];
    std::fill(updated_flag, updated_flag + dsiz, 0);

    EdgesCSBasicRL(FCS, qsiz, dsiz, data_graph, query_graph, flag, updated_flag);
    PROF_MARK("edges")
#ifdef PILOS_PROFILE
    {
        size_t es = 0, ec = 0, nc = 0;
        for (auto &row : FCS)
            for (auto &c : row)
            {
                es += c.edges.size();
                ec += c.edges.capacity();
                nc++;
            }
        std::cerr << "STAT candidates=" << nc << " edges=" << es << " capacity=" << ec << " edgeMB=" << ec * 8 / 1e6 << " csvMB=" << nc * sizeof(CSV) / 1e6 << std::endl;
    }
#endif

    // Initial Pruning on Candidate Space
    Q.buildRank(data_graph);
    Q.buildFind(FCS);
    PROF_MARK("build_ids")
    Q.initRows(FCS);
    if (InitPrunExact(FCS, query_graph, Q))
    {
        clearWrongQ(FCS, Q, true); // the peel does not track rows
    }
    PROF_MARK("init_prune")

    std::vector<int> nedgePool;
    fillEN(FCS, Q, nedgePool);
    PROF_MARK("fillEN")

    // Neigborhood Pruning (edge lists were sorted by query vertex in fillEN)
    PROF_MARK("sort_edges")
    std::vector<int> rem(Q.rem.size());
    while (RefinementNV(Q, FCS, flag, updated_flag, rem.data()))
        clearWrongQ(FCS, Q);
    PROF_MARK("refine_first")

    // Workspace of the eigenvalue refinement, allocated once for all rounds.
    const ui oMax = alpha;
    std::vector<LMCell> lmStore((size_t)(oMax + 1) * (oMax + 1), 0);
    std::vector<LMCell *> lmRows(oMax + 1);
    for (ui r = 0; r <= oMax; r++)
        lmRows[r] = lmStore.data() + (size_t)r * (oMax + 1);
    LMCell **LM = lmRows.data();
    ui lmUsed = 0;
    std::vector<ui> flagq(qsiz, 0);
    vector<pair<VertexID, VertexID>> q_curr;
    MatrixXd LapD;
    VectorXd evalues;

    ui mc = 3;
    while (RFNV(Q, FCS, eigenVq1, DegreeK, alpha, beta, flag, updated_flag, LM, lmUsed, flagq.data(), q_curr, LapD, evalues, rem.data()) && mc < 5)
    {
        mc++;
        clearWrongQ(FCS, Q);
        while (RefinementNV(Q, FCS, flag, updated_flag, rem.data()))
            clearWrongQ(FCS, Q);
    }
    PROF_MARK("eigen_loop")
    delete[] flag;
    delete[] updated_flag;
    clearWrong(FCS);
    allocateBufferFCS1(FCS, query_graph, candidates, candidates_count, EWeight);
    for (int i = 0; i < qsiz; i++)
    {
        for (size_t j = 0; j < FCS[i].size(); j++)
            candidates[i][j] = FCS[i][j].ID;
        candidates_count[i] = FCS[i].size();
        totalCand = candidates_count[i] + totalCand;
    }
    PROF_MARK("output")
    return totalCand;
}

/*Neighborhood NLF in candidate space.
 */
bool RefinementNV(const PilosQuery &Q, vector<vector<CSV>> &FCS, ui *flag, ui *updated_flag, int *rem)
{
    ACC_DEF(accRNdeg, "refine_degree_rule")
    ACC_DEF(accRNvg, "refine_label_check")
    ACC_DEF(accRNrm, "refine_remove")
    ACC_DEF(accRNvgPass, "refine_label_check_pass")
    bool returnhere = false;
    const int qsiz = Q.qsiz;
    const int L = Q.L;
    const int *qlabel = Q.label.data();
    for (int i = 0; i < qsiz; i++)
    {
        const std::vector<ui> &nbi = Q.nbrs[i];
        const int *nl1i = Q.nl1.data() + (size_t)i * L;
        // Visits, in increasing j, every entry the former full scan of FCS[i] would have
        // found with IPchange set: bits set behind the cursor during this pass wait for the
        // next pass, bits set ahead of it are seen in this one (the word is re-read).
        auto &pw = Q.pend[i];
        for (size_t w = 0; w < pw.size(); w++)
        for (unsigned bit = 0; bit < 64;)
        {
            const unsigned long long mword = pw[w] & (~0ULL << bit);
            if (mword == 0)
                break;
            const unsigned b = __builtin_ctzll(mword);
            pw[w] &= ~(1ULL << b);
            bit = b + 1;
            const size_t j = (w << 6) + b;
            CSV &cv = FCS[i][j];
            if (cv.IPchange == false || cv.deleted == true)
                continue;
            ACC_BEGIN
            // 1 degree rule check. Nedge is only non-zero for query neighbours, visited in
            // increasing query-vertex order exactly as the former 0..qsiz-1 scan.
            if (!cv.NedgeC)
                for (size_t p = 0; p < nbi.size(); p++)
                {
                    const ui ia = nbi[p];
                    if (cv.Nedge[p] == 1 && nl1i[qlabel[ia]] > 1)
                    {
                        VertexID IDC = 0;
                        size_t pos = 0;
                        for (size_t aa = edgeLowerBound(cv.edges, ia); aa < cv.edges.size(); aa++)
                        {
                            if (ia == cv.edges[aa].first)
                            {
                                IDC = cv.edges[aa].second;
                                pos = aa;
                                break;
                            }
                        }
                        for (size_t aa = 0; aa < cv.edges.size(); aa++)
                        {
                            if (cv.edges[aa].second == IDC && aa != pos && cv.edges[aa].first != 1000000)
                            {
                                ui queryN = cv.edges[aa].first;
                                const VertexID nbIdx = Q.find(IDC, queryN);
                                CSV &nb = FCS[queryN][nbIdx];
                                for (size_t ao = edgeLowerBound(nb.edges, i); ao < nb.edges.size(); ao++)
                                {
                                    if (nb.edges[ao].first == (ui)i && nb.edges[ao].second == cv.ID)
                                    {
                                        // remove neigboor
                                        eraseOrMark(Q, queryN, nbIdx, nb, ao);
                                        int &nbe = nb.Nedge[Q.P(queryN, i)];
                                        nbe--;
                                        if (nbe == 0)
                                            nb.NedgeC = true;
                                        nb.change = true;
                                        nb.IPchange = true;
                                        Q.setPend(queryN, nbIdx);

                                        // remove edge
                                        int &cve = cv.Nedge[Q.P(i, queryN)];
                                        cve--;
                                        if (cve == 0)
                                            cv.NedgeC = true;
                                        cv.edges[aa].first = 1000000;
                                        Q.markEdgeRemoved(i, j, cv);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }

            ACC_END(accRNdeg)
            // Degree Check
            if (cv.NedgeC)
            {
                removeVertexAndEgjesFKNP(FCS, Q, i, j);
                returnhere = true;
                ACC_END(accRNrm)
            } // Neighborhood Check
            else if (!OneHopEigenVG(cv, nl1i, Q.nl1keys[i], L, rem, qlabel, flag, updated_flag))
            {
                ACC_END(accRNvg)
                removeVertexAndEgjesFKNP(FCS, Q, i, j);
                returnhere = true;
                ACC_END(accRNrm)
            }
            else
            {
                ACC_END(accRNvgPass)
                cv.IPchange = false;
            }
        }
    }
    return returnhere;
}

/*Main function for Eigenvalue Pruning.
** Local 2-hop Laplacian of every changed candidate (at most alpha vertices, beta edges when beta>0)
** must interlace the query vertex eigenvalues.
** LM is a (alpha+1)^2 workspace; only its block [0,lmUsed)^2 can be non-zero between candidates,
** so only that block is cleared (the former code cleared alpha^2 entries per candidate).
*/
bool RFNV(const PilosQuery &Q, vector<vector<CSV>> &FCS, float **&eigenVq1, const vector<ui> &DM, int alpha, int beta,
          ui *flag, ui *updated_flag, LMCell **LM, ui &lmUsed, ui *flagq, vector<pair<VertexID, VertexID>> &q_curr, MatrixXd &LapD, VectorXd &evalues, int *rem2)
{
    const int qsiz = Q.qsiz;
    const int L = Q.L;
    const int *qlabel = Q.label.data();
    ACC_DEF(accRFsetup, "rfnv_setup")
    ACC_DEF(accRFgather, "rfnv_gather")
    ACC_DEF(accRFbuild, "rfnv_build")
    ACC_DEF(accRFeig, "rfnv_eigen")
    ACC_DEF(accRFremove, "rfnv_remove")
    ACC_DEF(accRFdecide, "rfnv_decide_undecided")
    ACC_DEF(accRFfallback, "rfnv_fallback_full_eigen")
    int IDDLC[3] = {0, 0, 0};
    bool returnhere = false;
    int Eprun = 30;
    if (Eprun > qsiz)
        Eprun = qsiz - 1;
    ui SIDDSize = 0;
    bool con = true;
    const ui oMax = alpha;
    evalues.resize(Eprun);
    // flagq holds stamps; it starts zeroed and a fresh stamp sequence starts for every call
    std::fill(flagq, flagq + qsiz, 0);
    QMarks qm;
    qm.flagq = flagq;
    qm.n = qsiz;

    for (int i = 0; i < qsiz; i++)
    {
        const ui NDL = Q.nbrs[i].size();
        const int *nl2i = Q.nl2.data() + (size_t)i * L;

        for (size_t j = 0; j < FCS[i].size(); j++)
        {
            if (FCS[i][j].deleted == true || FCS[i][j].change == false)
                continue;
            if (!FCS[i][j].NedgeC)
            {
                ACC_BEGIN
                q_curr.clear();
                IDDLC[0] = 0;
                std::memcpy(rem2, nl2i, sizeof(int) * L);
                IDDLC[1] = Q.nl2keys[i];
                const ui clr = std::min(lmUsed, oMax);
                for (ui aa = 0; aa < clr; aa++)
                    std::memset(LM[aa], 0, sizeof(LMCell) * clr);
                qm.start(i);
                SIDDSize = 0;
                ACC_END(accRFsetup)
                OHEPM(FCS[i][j], flag, qm, updated_flag, IDDLC, LM, rem2, qlabel, q_curr, oMax);

                if (IDDLC[0] <= (int)oMax)
                {
                    if (beta == 0)
                        SHEigen(q_curr, flag, qm, updated_flag, rem2, IDDLC, FCS, Q, LM, qlabel, oMax, i, FCS[i][j]);
                    else
                        SHEigenb(q_curr, flag, qm, updated_flag, rem2, IDDLC, FCS, Q, LM, qlabel, oMax, i, FCS[i][j], beta);
                    SIDDSize = qm.count;
                }
                ACC_END(accRFgather)
                if (IDDLC[0] <= (int)oMax)
                    if ((ui)(IDDLC[0]) < DM[i] || IDDLC[1] > 0 || SIDDSize < DM[i])
                    {
                        removeVertexAndEgjesFK(FCS, Q, i, j);
                        returnhere = true;
                        for (int aa = 0; aa <= IDDLC[0]; aa++)
                            flag[updated_flag[aa]] = 0;
                        IDDLC[0] = oMax + 1;
                    }
                const ui s2 = IDDLC[0];
                // every LM entry written for this candidate has both indices < IDDLC[0]
                lmUsed = s2;

                if (s2 <= oMax && NDL != 1)
                {
                    con = true;
                    // Build the Laplacian densely (same entries the triplet list +
                    // setFromTriplets(keep-last) produced; the diagonal is written last).
                    size_t nnz = 0; // == former tripletList.size()
                    auto buildLap = [&]()
                    {
                        nnz = 0;
                        LapD.setZero(s2, s2);
                        for (ui l = 0; l < s2; l++)
                        {
                            ui count1 = 0;
                            const LMCell *LMl = LM[l];
                            for (ui m = 0; m < s2; m++)
                            {
                                if (LMl[m] == -1)
                                {
                                    count1++;
                                    LapD(l, m) = -1;
                                }
                            }
                            nnz += count1 + 1;
                            LapD(l, l) = count1;
                        }
                    };
                    { // the dense matrix is only needed if the decision falls back
                        nnz = 0;
                        for (ui l = 0; l < s2; l++)
                        {
                            const LMCell *LMl = LM[l];
                            ui count1 = 0;
                            for (ui m = 0; m < s2; m++)
                                count1 += (LMl[m] == -1);
                            nnz += count1 + 1;
                        }
                    }
                    ACC_END(accRFbuild)
                    int decided = -1; // 1 pass, 0 fail, -1 use the eigenvalue comparison below
                    if (nnz == (size_t)s2 * s2)
                    {
                        evalues.resize(Eprun);
                        for (int ss = 0; ss < Eprun; ss++)
                        {
                            if ((ui)ss < s2)
                                evalues(ss) = s2;
                            else
                                evalues(ss) = 0;
                        }
                    }
                    else
                    {
                        // Interlacing test decided from eigenvalue counts (Sturm) on the
                        // tridiagonal form; falls back to the full eigenvalue computation when
                        // an eigenvalue lies within 1e-7 of a threshold.
                        decided = interlaceDecisionLM(LM, s2, Eprun, eigenVq1[i], 1e-7);
                        if (decided < 0)
                        {
                            ACC_END(accRFdecide)
                            buildLap();
                            calcEigensDense(LapD, Eprun, evalues, s2);
                            ACC_END(accRFfallback)
                        }
                    }
                    ACC_END(accRFeig)
#ifdef PILOS_VERIFY
                    if (decided >= 0)
                    { // cross-check the decision against the original eigenvalue comparison
                        struct VerifyStats
                        {
                            unsigned long long calls = 0, bad = 0;
                            ~VerifyStats() { std::cerr << "VERIFY calls=" << calls << " mismatches=" << bad << std::endl; }
                        };
                        static VerifyStats vs;
                        unsigned long long &vCalls = vs.calls, &vBad = vs.bad;
                        buildLap();
                        VectorXd ev2;
                        calcEigensDense(LapD, Eprun, ev2, s2);
                        bool ref = true;
                        for (int dd = 0; dd < Eprun; dd++)
                        {
                            if (eigenVq1[i][dd] <= -1)
                                break;
                            if (ev2[dd] < eigenVq1[i][dd] && (eigenVq1[i][dd] - ev2[dd]) > 0.0001)
                            {
                                ref = false;
                                break;
                            }
                        }
                        vCalls++;
                        if (ref != (decided == 1))
                        {
                            vBad++;
                            std::cerr << "VERIFY MISMATCH candidate " << FCS[i][j].ID << " q" << i << std::endl;
                        }
                    }
#endif
                    if (decided >= 0)
                        con = (decided == 1);
                    else
                    {
                        con = true;
                        for (int dd = 0; dd < Eprun; dd++)
                        {
                            if (eigenVq1[i][dd] <= -1)
                                break;
                            if (evalues[dd] < eigenVq1[i][dd])
                            {
                                if ((eigenVq1[i][dd] - evalues[dd]) > 0.0001)
                                {
                                    con = false;
                                    break;
                                }
                            }
                        }
                    }
                    if (!con)
                    {
                        removeVertexAndEgjesFK(FCS, Q, i, j);
                        returnhere = true;
                        ACC_END(accRFremove)
                    }
                    else
                    {
                        FCS[i][j].change = false;
                    }
                    for (ui aa = 0; aa <= s2; aa++)
                        flag[updated_flag[aa]] = 0;
                }
                else
                {
                    FCS[i][j].change = false;
                    for (ui aa = 0; aa <= s2; aa++)
                        flag[updated_flag[aa]] = 0;
                }
            }
            else
            {
                removeVertexAndEgjesFK(FCS, Q, i, j);
                returnhere = true;
            }
        }
    }
    return returnhere;
}
