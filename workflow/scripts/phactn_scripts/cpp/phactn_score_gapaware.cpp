// Combined gap-aware-probability + score computation, in one pass.
//
// This is a separate program from phactn_score.cpp (which is left untouched).
// It folds the step done by scripts/postProba_indelPerc.py — merging the
// nucleotide ASR posterior table with the binary indel/gap ASR posterior
// table into a single gap-aware nucleotide posterior — directly into the
// scorer, so the combined (~4.67M-row for a typical query) intermediate
// table never has to be written to or read back from disk, and never goes
// through a pandas merge.
//
// postProba_indelPerc.py's combination rule, reproduced exactly here:
//   no_gap_proba = 1 - gap_probs["p_0"]
//   p_<nt> = nt_probs["p_<nt>"] * no_gap_proba
//
// Two modes, selected by whether a gap-probs file is supplied:
//   - Two files given (nt probs + gap/indel probs): combine on the fly as
//     above, then score.
//   - One file given (gap-probs argument is the literal string "NONE"):
//     treat the nt-probs file as an already-combined/gap-aware posterior
//     table (e.g. the output postProba_indelPerc.py used to write), and
//     score it directly — this is the same as phactn_score.cpp's behavior.
//
// Both the raw IQ-TREE *.state / *.state.gz files (with leading "#" comment
// lines) and the already-merged plain TSV are accepted; gzip is handled
// transparently based on the ".gz" file extension.
//
// Usage (mirrors the R scripts' argument order, with one extra argument
// inserted for the optional gap-probs file):
//   computescores_FN_gapaware <tree.nwk> <nt_probs> <gap_probs|NONE> \
//       <fasta> <out_prefix> <human_id> <weights_csv>
//
// Compiled twice, like phactn_score.cpp, via -DNORM_FN=1/0 to produce
// computescores_FN_gapaware / computescores_NN_gapaware.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <zlib.h>

#ifndef NORM_FN
#define NORM_FN 1
#endif

using namespace std;

// ---------------------------------------------------------------------------
// nt <-> numeric code, matching R's nt_to_num / num_to_nt
// nucleotides <- c("A","T","G","C")  => codes 1..4 (we use 0..3 internally)
// gap / anything else => code 5 (we use 4 internally, "gap")
// ---------------------------------------------------------------------------
static inline int ntToCode(char c) {
    switch (toupper((unsigned char)c)) {
        case 'A': return 0;
        case 'T': return 1;
        case 'G': return 2;
        case 'C': return 3;
        default: return 4; // gap/ambiguous
    }
}

static inline int ntNameToCode(const string &s) {
    if (s.size() != 1) return 4;
    return ntToCode(s[0]);
}

// ===========================================================================
// Transparent gzip-or-plain line reader (handles IQ-TREE's *.state / *.state.gz
// and the plain merged TSV, all uniformly).
// ===========================================================================
struct LineReader {
    gzFile gz = nullptr;
    ifstream plain;
    bool isGz;

    explicit LineReader(const string &path) {
        isGz = path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
        if (isGz) {
            gz = gzopen(path.c_str(), "rb");
            if (!gz) throw runtime_error("Cannot open gzip file: " + path);
        } else {
            plain.open(path);
            if (!plain) throw runtime_error("Cannot open file: " + path);
        }
    }
    ~LineReader() { if (gz) gzclose(gz); }

    // Returns false at EOF. Strips trailing \r\n.
    bool getLine(string &line) {
        line.clear();
        if (isGz) {
            char buf[65536];
            bool gotAny = false;
            while (true) {
                if (gzgets(gz, buf, sizeof(buf)) == nullptr) return gotAny;
                gotAny = true;
                size_t len = strlen(buf);
                line.append(buf, len);
                if (len > 0 && buf[len - 1] == '\n') break;
            }
        } else {
            if (!getline(plain, line)) return false;
        }
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        return true;
    }

    // Like getLine, but transparently skips lines starting with '#'
    // (IQ-TREE's *.state files have a handful of these before the header).
    bool getLineSkipComments(string &line) {
        while (getLine(line)) {
            if (line.empty() || line[0] != '#') return true;
        }
        return false;
    }

    void rewind() {
        if (isGz) { gzrewind(gz); }
        else { plain.clear(); plain.seekg(0); }
    }
};

// ===========================================================================
// Newick parser (identical to phactn_score.cpp)
// ===========================================================================
struct Tree {
    int numLeaves = 0;
    int numNodes = 0; // internal nodes

    vector<string> leafLabel;
    vector<int> leafParentParse;   // parse-order index of parent internal node
    vector<double> leafBranch;

    // internal nodes, indexed by "parse order" (arbitrary but stable index)
    vector<int> intK;             // numeric ID parsed out of "NodeK" label
    vector<int> intParentParse;   // -1 for root
    vector<double> intBranch;     // branch length to parent (0 for root)
    int rootParse = -1;
};

struct NewickParser {
    const string &s;
    size_t pos = 0;
    Tree &tree;

    NewickParser(const string &str, Tree &t) : s(str), tree(t) {}

    void skipWs() { while (pos < s.size() && isspace((unsigned char)s[pos])) pos++; }

    string readToken() {
        size_t start = pos;
        while (pos < s.size() && s[pos] != '(' && s[pos] != ')' && s[pos] != ','
               && s[pos] != ':' && s[pos] != ';' && s[pos] != '\n' && s[pos] != '\r')
            pos++;
        return s.substr(start, pos - start);
    }

    double readBranchLen() {
        // pos is at ':'
        pos++; // consume ':'
        size_t start = pos;
        while (pos < s.size() && s[pos] != '(' && s[pos] != ')' && s[pos] != ','
               && s[pos] != ';' && s[pos] != '\n' && s[pos] != '\r')
            pos++;
        string numStr = s.substr(start, pos - start);
        return strtod(numStr.c_str(), nullptr);
    }

    // Parses a clade starting at current pos. Returns {isLeaf, parseIdx}.
    pair<bool,int> parseClade(int parentParse) {
        skipWs();
        if (s[pos] == '(') {
            pos++; // consume '('
            int myIdx = (int)tree.intK.size();
            tree.intK.push_back(-1);
            tree.intParentParse.push_back(parentParse);
            tree.intBranch.push_back(0.0);

            while (true) {
                skipWs();
                parseClade(myIdx);
                skipWs();
                if (s[pos] == ',') { pos++; continue; }
                break;
            }
            skipWs();
            if (s[pos] != ')') throw runtime_error("Newick parse error: expected ')'");
            pos++; // consume ')'
            string label = readToken();
            // internal node label looks like "NodeK" (or "BranchK"); strip
            // any leading non-digit characters and parse the trailing number.
            size_t i = 0;
            while (i < label.size() && !isdigit((unsigned char)label[i])) i++;
            int K = -1;
            if (i < label.size()) K = atoi(label.c_str() + i);
            tree.intK[myIdx] = K;

            skipWs();
            double branch = 0.0;
            if (pos < s.size() && s[pos] == ':') branch = readBranchLen();
            tree.intBranch[myIdx] = branch;
            return {false, myIdx};
        } else {
            string label = readToken();
            int myIdx = (int)tree.leafLabel.size();
            tree.leafLabel.push_back(label);
            tree.leafParentParse.push_back(parentParse);
            double branch = 0.0;
            skipWs();
            if (pos < s.size() && s[pos] == ':') branch = readBranchLen();
            tree.leafBranch.push_back(branch);
            return {true, myIdx};
        }
    }
};

static Tree parseNewick(const string &content) {
    Tree tree;
    NewickParser parser(content, tree);
    auto root = parser.parseClade(-1);
    if (root.first) throw runtime_error("Root of tree is a leaf?!");
    tree.rootParse = root.second;
    tree.numLeaves = (int)tree.leafLabel.size();
    tree.numNodes = (int)tree.intK.size();
    return tree;
}

// ===========================================================================
// FASTA (MSA) parsing, mirroring bio3d::read.fasta$ali semantics.
// ===========================================================================
struct Fasta {
    vector<string> label;
    vector<string> seq;
    unordered_map<string,int> labelIdx;
};

static Fasta parseFasta(const string &path) {
    ifstream in(path);
    if (!in) throw runtime_error("Cannot open fasta file: " + path);
    Fasta f;
    string line;
    string curSeq;
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!f.label.empty()) f.seq.push_back(curSeq);
            curSeq.clear();
            f.label.push_back(line.substr(1));
        } else {
            curSeq += line;
        }
    }
    if (!f.label.empty()) f.seq.push_back(curSeq);
    for (size_t i = 0; i < f.label.size(); i++) f.labelIdx[f.label[i]] = (int)i;
    return f;
}

// ===========================================================================
// Ancestral probability table parsing/combination.
//
// probAll[(K-1)*totalPos + (pos-1)][code]  code in 0..3, holds the FINAL
// (gap-aware, if applicable) nucleotide posterior used for scoring.
// ===========================================================================
struct ProbTable {
    int numNodes = 0;
    int totalPos = 0;
    vector<array<double,4>> probAll;
};

static void splitTabsInto(const string &line, vector<string> &out) {
    out.clear();
    size_t start = 0;
    while (true) {
        size_t tab = line.find('\t', start);
        if (tab == string::npos) { out.push_back(line.substr(start)); break; }
        out.push_back(line.substr(start, tab - start));
        start = tab + 1;
    }
}

static int parseNodeK(const string &nodeStr) {
    size_t i = 0;
    while (i < nodeStr.size() && !isdigit((unsigned char)nodeStr[i])) i++;
    return atoi(nodeStr.c_str() + i);
}

// Scans a Node/Site/State/p_* table (raw IQ-TREE *.state[.gz] or plain TSV,
// comment lines starting with '#' skipped) and returns max Site plus number
// of data rows -- used to size storage before the second, filling pass.
static int scanMaxSite(const string &path) {
    LineReader lr(path);
    string header;
    if (!lr.getLineSkipComments(header)) throw runtime_error("Empty/comment-only file: " + path);
    int maxSite = 0;
    string line;
    while (lr.getLine(line)) {
        if (line.empty() || line[0] == '#') continue;
        size_t tab1 = line.find('\t');
        if (tab1 == string::npos) continue;
        int site = atoi(line.c_str() + tab1 + 1);
        if (site > maxSite) maxSite = site;
    }
    return maxSite;
}

// Reads the nucleotide ASR table (4 p_<NT> columns, order taken from header)
// directly into probAll. If combineWithGap is true, each entry is multiplied
// in-place by (1 - gapProbAll[K-1][pos-1]) using the already-populated
// gapProbAll table (see readGapProbTable below).
static ProbTable readNtProbTable(const string &path, int expectedNumNodes, int totalPos,
                                  const vector<double> *gapProbAll /* nullable */) {
    ProbTable pt;
    pt.numNodes = expectedNumNodes;
    pt.totalPos = totalPos;
    pt.probAll.assign((size_t)pt.numNodes * (size_t)pt.totalPos, array<double,4>{0,0,0,0});

    LineReader lr(path);
    string header;
    lr.getLineSkipComments(header);
    vector<string> cols;
    splitTabsInto(header, cols);
    vector<int> colCode(cols.size(), -1);
    for (size_t c = 3; c < cols.size(); c++) {
        string name = cols[c];
        const string prefix = "p_";
        if (name.size() > prefix.size() && name.compare(0, prefix.size(), prefix) == 0)
            name = name.substr(prefix.size());
        colCode[c] = ntNameToCode(name);
    }

    string line;
    vector<string> tok;
    while (lr.getLine(line)) {
        if (line.empty() || line[0] == '#') continue;
        splitTabsInto(line, tok);
        int K = parseNodeK(tok[0]);
        int site = atoi(tok[1].c_str());
        if (K < 1 || K > pt.numNodes || site < 1 || site > pt.totalPos) continue;
        size_t idx = (size_t)(K - 1) * pt.totalPos + (site - 1);
        array<double,4> &slot = pt.probAll[idx];
        for (size_t c = 3; c < tok.size() && c < colCode.size(); c++) {
            int code = colCode[c];
            if (code >= 0 && code <= 3) slot[code] = strtod(tok[c].c_str(), nullptr);
        }
        if (gapProbAll) {
            double noGap = 1.0 - (*gapProbAll)[idx];
            for (int nt = 0; nt < 4; nt++) slot[nt] *= noGap;
        }
    }
    return pt;
}

// Reads the binary indel/gap ASR table (columns Node, Site, State, p_0, p_1)
// and returns gapProbAll[(K-1)*totalPos + (pos-1)] = p_0 (gap probability),
// matching postProba_indelPerc.py's `indel_df[["Node","Site","p_0"]]`.
static vector<double> readGapProbTable(const string &path, int expectedNumNodes, int expectedTotalPos) {
    vector<double> gapProbAll((size_t)expectedNumNodes * (size_t)expectedTotalPos, 0.0);

    LineReader lr(path);
    string header;
    if (!lr.getLineSkipComments(header)) throw runtime_error("Empty/comment-only file: " + path);
    vector<string> cols;
    splitTabsInto(header, cols);
    int p0Col = -1;
    for (size_t c = 0; c < cols.size(); c++) if (cols[c] == "p_0") { p0Col = (int)c; break; }
    if (p0Col < 0) throw runtime_error("Column 'p_0' not found in gap-probs file: " + path);

    string line;
    vector<string> tok;
    while (lr.getLine(line)) {
        if (line.empty() || line[0] == '#') continue;
        splitTabsInto(line, tok);
        int K = parseNodeK(tok[0]);
        int site = atoi(tok[1].c_str());
        if (K < 1 || K > expectedNumNodes || site < 1 || site > expectedTotalPos) continue;
        if (p0Col >= (int)tok.size()) continue;
        gapProbAll[(size_t)(K - 1) * expectedTotalPos + (site - 1)] = strtod(tok[p0Col].c_str(), nullptr);
    }
    return gapProbAll;
}

// ===========================================================================
// Tree-derived quantities (identical to phactn_score.cpp)
// ===========================================================================
struct TreeDerived {
    int numLeaves, numNodes;
    int humanLeaf;          // leaf parse index
    int humanParentK;       // K-1 index of human's parent internal node
    double humanBranch;     // branch length of human leaf

    vector<double> d_l;     // size numLeaves: distance human leaf -> leaf j
    vector<double> d_n;     // size numNodes (K-1 indexed): distance human leaf -> internal node
    vector<int> leafParentK;      // size numLeaves: K-1 of leaf's parent internal node
    vector<int> nodesConn;        // size numNodes (K-1 indexed)
    vector<int> leavesConn;       // size numLeaves

    // internal-internal edges, K-1 indexed, oriented (farther, closer)
    vector<pair<int,int>> chosenNodes2;
};

static TreeDerived deriveTree(const Tree &tree, const string &humanId) {
    TreeDerived d;
    d.numLeaves = tree.numLeaves;
    d.numNodes = tree.numNodes;

    vector<int> parseToK(tree.numNodes);
    for (int j = 0; j < tree.numNodes; j++) {
        if (tree.intK[j] < 1 || tree.intK[j] > tree.numNodes)
            throw runtime_error("Internal node label numeric ID out of range");
        parseToK[j] = tree.intK[j] - 1;
    }

    int humanLeaf = -1;
    for (int i = 0; i < tree.numLeaves; i++) {
        if (tree.leafLabel[i].find(humanId) != string::npos) { humanLeaf = i; break; }
    }
    if (humanLeaf < 0) throw runtime_error("human_id not found among tip labels: " + humanId);
    d.humanLeaf = humanLeaf;
    d.humanBranch = tree.leafBranch[humanLeaf];
    d.humanParentK = parseToK[tree.leafParentParse[humanLeaf]];

    int totalGlobal = tree.numLeaves + tree.numNodes;
    vector<vector<pair<int,double>>> adj(totalGlobal);
    for (int i = 0; i < tree.numLeaves; i++) {
        int parentGlobal = tree.numLeaves + tree.leafParentParse[i];
        double w = tree.leafBranch[i];
        adj[i].push_back({parentGlobal, w});
        adj[parentGlobal].push_back({i, w});
    }
    for (int j = 0; j < tree.numNodes; j++) {
        if (tree.intParentParse[j] < 0) continue; // root
        int me = tree.numLeaves + j;
        int parentGlobal = tree.numLeaves + tree.intParentParse[j];
        double w = tree.intBranch[j];
        adj[me].push_back({parentGlobal, w});
        adj[parentGlobal].push_back({me, w});
    }

    vector<double> dist(totalGlobal, -1.0);
    vector<int> stack;
    stack.push_back(humanLeaf);
    dist[humanLeaf] = 0.0;
    while (!stack.empty()) {
        int u = stack.back(); stack.pop_back();
        for (auto &e : adj[u]) {
            if (dist[e.first] < 0) {
                dist[e.first] = dist[u] + e.second;
                stack.push_back(e.first);
            }
        }
    }

    d.d_l.assign(tree.numLeaves, 0.0);
    for (int i = 0; i < tree.numLeaves; i++) d.d_l[i] = dist[i];

    d.d_n.assign(tree.numNodes, 0.0);
    for (int j = 0; j < tree.numNodes; j++) d.d_n[parseToK[j]] = dist[tree.numLeaves + j];

    d.leafParentK.assign(tree.numLeaves, 0);
    for (int i = 0; i < tree.numLeaves; i++)
        d.leafParentK[i] = parseToK[tree.leafParentParse[i]];

    d.chosenNodes2.reserve(max(0, tree.numNodes - 1));
    for (int j = 0; j < tree.numNodes; j++) {
        if (tree.intParentParse[j] < 0) continue;
        int childK = parseToK[j];
        int parentK = parseToK[tree.intParentParse[j]];
        if (d.d_n[parentK] < d.d_n[childK]) d.chosenNodes2.push_back({childK, parentK});
        else d.chosenNodes2.push_back({parentK, childK});
    }

    vector<vector<int>> intAdj(tree.numNodes);
    for (int j = 0; j < tree.numNodes; j++) {
        if (tree.intParentParse[j] < 0) continue;
        int childK = parseToK[j];
        int parentK = parseToK[tree.intParentParse[j]];
        intAdj[childK].push_back(parentK);
        intAdj[parentK].push_back(childK);
    }
    d.nodesConn.assign(tree.numNodes, 0);
    {
        vector<int> q;
        q.push_back(d.humanParentK);
        d.nodesConn[d.humanParentK] = 1;
        size_t qi = 0;
        while (qi < q.size()) {
            int u = q[qi++];
            for (int v : intAdj[u]) {
                if (d.nodesConn[v] == 0) {
                    d.nodesConn[v] = d.nodesConn[u] + 1;
                    q.push_back(v);
                }
            }
        }
    }
    d.leavesConn.assign(tree.numLeaves, 0);
    for (int i = 0; i < tree.numLeaves; i++) d.leavesConn[i] = d.nodesConn[d.leafParentK[i]];

    return d;
}

// ===========================================================================
// weight_fnc port (identical to phactn_score.cpp)
// ===========================================================================
struct Weights {
    vector<double> leaf;
    vector<double> node;
};

static Weights weightFnc(const TreeDerived &d, const string &parameter) {
    int numLeaves = d.numLeaves, numNodes = d.numNodes;
    Weights w;
    w.leaf.assign(numLeaves, 0.0);
    w.node.assign(numNodes, 0.0);
    const vector<double> &d_l = d.d_l;
    const vector<double> &d_n = d.d_n;
    int humanPlc = d.humanLeaf;

    auto minExcluding = [&](const vector<double> &v, int excl) {
        double m = 1e300;
        for (int i = 0; i < (int)v.size(); i++) if (i != excl) m = min(m, v[i]);
        return m;
    };
    auto minOf = [&](const vector<double> &v) {
        double m = 1e300;
        for (double x : v) m = min(m, x);
        return m;
    };
    auto meanOf = [&](void) {
        double s = 0; int n = 0;
        for (double x : d_n) { s += x; n++; }
        for (double x : d_l) { s += x; n++; }
        return s / n;
    };
    auto medianOf = [&](void) {
        vector<double> all;
        all.insert(all.end(), d_n.begin(), d_n.end());
        all.insert(all.end(), d_l.begin(), d_l.end());
        sort(all.begin(), all.end());
        size_t n = all.size();
        if (n % 2 == 1) return all[n/2];
        return (all[n/2 - 1] + all[n/2]) / 2.0;
    };

    if (parameter == "0") {
        double minL = minExcluding(d_l, humanPlc);
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = 1.0 / (d_l[i] / minL + 1.0);
        for (int j = 0; j < numNodes; j++) w.node[j] = 1.0 / (d_n[j] / minL + 1.0);
    } else if (parameter == "0_MinNode") {
        double minL = minOf(d_n);
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = 1.0 / (d_l[i] / minL + 1.0);
        for (int j = 0; j < numNodes; j++) w.node[j] = 1.0 / (d_n[j] / minL + 1.0);
    } else if (parameter == "0_MinNode_Mix") {
        double minL = minOf(d_n);
        double param = meanOf();
        for (int i = 0; i < numLeaves; i++) {
            double w1 = 1.0 / (d_l[i] / minL + 1.0);
            double w2 = exp(-d_l[i]*d_l[i]/(param*param));
            w.leaf[i] = sqrt(w1 * w2);
        }
        for (int j = 0; j < numNodes; j++) {
            double w1 = 1.0 / (d_n[j] / minL + 1.0);
            double w2 = exp(-d_n[j]*d_n[j]/(param*param));
            w.node[j] = sqrt(w1 * w2);
        }
    } else if (parameter == "0_MinNode_Mix2") {
        double minL = minOf(d_n);
        double param = meanOf();
        for (int i = 0; i < numLeaves; i++) {
            double w1 = 1.0 / (d_l[i] / minL + 1.0);
            double w2 = exp(-d_l[i]*d_l[i]/(param*param)) / 2.0;
            w.leaf[i] = sqrt(w1 * w2);
        }
        for (int j = 0; j < numNodes; j++) {
            double w1 = 1.0 / (d_n[j] / minL + 1.0);
            double w2 = exp(-d_n[j]*d_n[j]/(param*param)) / 2.0;
            w.node[j] = sqrt(w1 * w2);
        }
    } else if (parameter == "mean") {
        double param = meanOf();
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = exp(-d_l[i]*d_l[i]/(param*param));
        for (int j = 0; j < numNodes; j++) w.node[j] = exp(-d_n[j]*d_n[j]/(param*param));
    } else if (parameter == "median") {
        double param = medianOf();
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = exp(-d_l[i]*d_l[i]/(param*param));
        for (int j = 0; j < numNodes; j++) w.node[j] = exp(-d_n[j]*d_n[j]/(param*param));
    } else if (parameter == "X") {
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = exp(-d_l[i]*d_l[i]) / 2.0;
        for (int j = 0; j < numNodes; j++) w.node[j] = exp(-d_n[j]*d_n[j]) / 2.0;
        w.leaf[humanPlc] = 1.0;
    } else if (parameter == "CountNodes_1") {
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = (exp(-d_l[i]*d_l[i]) + 1.0/d.leavesConn[i]) / 2.0;
        for (int j = 0; j < numNodes; j++) w.node[j] = (exp(-d_n[j]*d_n[j]) + 1.0/d.nodesConn[j]) / 2.0;
    } else if (parameter == "CountNodes_2") {
        for (int i = 0; i < numLeaves; i++) {
            double lc = d.leavesConn[i];
            w.leaf[i] = (exp(-d_l[i]*d_l[i]) + exp(-lc*lc)) / 2.0;
        }
        for (int j = 0; j < numNodes; j++) {
            double nc = d.nodesConn[j];
            w.node[j] = (exp(-d_n[j]*d_n[j]) + exp(-nc*nc)) / 2.0;
        }
    } else if (parameter == "CountNodes_3") {
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = sqrt(exp(-d_l[i]*d_l[i]) * (1.0/d.leavesConn[i]));
        for (int j = 0; j < numNodes; j++) w.node[j] = sqrt(exp(-d_n[j]*d_n[j]) * (1.0/d.nodesConn[j]));
    } else if (parameter == "CountNodes_4") {
        for (int i = 0; i < numLeaves; i++) {
            double v = sqrt(d_l[i] * d.leavesConn[i]);
            w.leaf[i] = exp(-(v*v));
        }
        for (int j = 0; j < numNodes; j++) {
            double v = sqrt(d_n[j] * d.nodesConn[j]);
            w.node[j] = exp(-(v*v));
        }
    } else if (parameter == "Equal") {
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = 1.0;
        for (int j = 0; j < numNodes; j++) w.node[j] = 1.0;
    } else if (parameter == "MinThreshold" || parameter == "MinThreshold_Gauss") {
        throw runtime_error("weight_fnc parameter '" + parameter +
                             "' relies on an undefined R variable (param_min) and cannot be computed");
    } else {
        double param = atof(parameter.c_str());
        for (int i = 0; i < numLeaves; i++) w.leaf[i] = exp(-d_l[i]*d_l[i]/(param*param));
        for (int j = 0; j < numNodes; j++) w.node[j] = exp(-d_n[j]*d_n[j]/(param*param));
    }
    return w;
}

// ===========================================================================
// position_score port (identical to phactn_score.cpp)
// ===========================================================================
static void positionScore(int pos /*1-based*/, const ProbTable &pt, const Fasta &fasta,
                           const vector<int> &leafFastaIdx, const TreeDerived &d,
                           const Weights &weights,
                           array<double,4> &scoreWithLeaf, array<double,4> &scoreWithoutLeaf) {
    int numLeaves = d.numLeaves, numNodes = d.numNodes;

    vector<int> positionNum(numLeaves);
    for (int i = 0; i < numLeaves; i++) {
        const string &seq = fasta.seq[leafFastaIdx[i]];
        positionNum[i] = ntToCode(seq[pos - 1]);
    }

    vector<array<double,4>> diffLeaves(numLeaves);
    for (int i = 0; i < numLeaves; i++) {
        const array<double,4> &parentProb = pt.probAll[(size_t)d.leafParentK[i]*pt.totalPos + (pos-1)];
        array<double,4> probLeaf{0,0,0,0};
        if (positionNum[i] <= 3) probLeaf[positionNum[i]] = 1.0;
        for (int nt = 0; nt < 4; nt++) diffLeaves[i][nt] = probLeaf[nt] - parentProb[nt];
    }
    int humanPlc = d.humanLeaf;
    for (int nt = 0; nt < 4; nt++) diffLeaves[humanPlc][nt] = -diffLeaves[humanPlc][nt];

    scoreWithLeaf = {0,0,0,0};

    for (auto &e : d.chosenNodes2) {
        int farther = e.first, closer = e.second;
        const array<double,4> &pf = pt.probAll[(size_t)farther*pt.totalPos + (pos-1)];
        const array<double,4> &pc = pt.probAll[(size_t)closer*pt.totalPos + (pos-1)];
        double wgt = weights.node[farther];
        for (int nt = 0; nt < 4; nt++) {
            double diff = pf[nt] - pc[nt];
            if (diff < 0) diff = 0;
            scoreWithLeaf[nt] += wgt * diff;
        }
    }

    int nt_f = positionNum[humanPlc];
    array<double,4> vectHuman = pt.probAll[(size_t)d.humanParentK*pt.totalPos + (pos-1)];
    if (nt_f != 4) vectHuman[nt_f] = 0.0;

    scoreWithoutLeaf = scoreWithLeaf;
    double wHumanNode = weights.node[d.humanParentK];
    for (int nt = 0; nt < 4; nt++) {
        scoreWithoutLeaf[nt] += wHumanNode * vectHuman[nt];
        scoreWithLeaf[nt] += wHumanNode * vectHuman[nt];
    }

    for (int nt = 0; nt < 4; nt++) {
        double s1 = 0.0;
        for (int i = 0; i < numLeaves; i++) {
            if (i == humanPlc) continue;
            double diff = diffLeaves[i][nt];
            if (positionNum[i] == 4) diff = 0.0;
            if (diff < 0) diff = 0.0;
            s1 += weights.leaf[i] * diff;
        }
        scoreWithLeaf[nt] += s1;
    }

    if (nt_f != 4) {
        scoreWithLeaf[nt_f] += weights.leaf[humanPlc] * 1.0;
        scoreWithoutLeaf[nt_f] += weights.leaf[humanPlc] * 1.0;
    }

#if NORM_FN
    int humanNtCount = 0;
    for (int i = 0; i < numLeaves; i++) if (positionNum[i] == nt_f) humanNtCount++;
    for (int nt = 0; nt < 4; nt++) {
        scoreWithLeaf[nt] /= humanNtCount;
        scoreWithoutLeaf[nt] /= humanNtCount;
    }
#else
    double denomWith = (double)(numNodes + numLeaves);
    double denomWithout = (double)numNodes;
    for (int nt = 0; nt < 4; nt++) {
        scoreWithLeaf[nt] /= denomWith;
        scoreWithoutLeaf[nt] /= denomWithout;
    }
#endif
}

// ===========================================================================
// CSV writer
// ===========================================================================
static void writeCsv(const string &path, const vector<array<double,4>> &scores) {
    ofstream out(path);
    if (!out) throw runtime_error("Cannot open output file: " + path);
    out << "Pos/NT,A,T,G,C\n";
    out.precision(17);
    for (size_t i = 0; i < scores.size(); i++) {
        out << (i + 1);
        for (int nt = 0; nt < 4; nt++) out << ',' << scores[i][nt];
        out << '\n';
    }
}

static string filenameForParam(const string &param) {
    // Mirrors the R script's chained ifelse() quirk: only "X" -> "max05_Gauss"
    // actually survives; "0" -> "max05" is clobbered by the second ifelse.
    if (param == "X") return "max05_Gauss";
    return param;
}

static vector<string> splitCsv(const string &s) {
    vector<string> out;
    size_t start = 0;
    while (true) {
        size_t comma = s.find(',', start);
        if (comma == string::npos) { out.push_back(s.substr(start)); break; }
        out.push_back(s.substr(start, comma - start));
        start = comma + 1;
    }
    return out;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr,
            "Usage: %s <tree.nwk> <nt_probs> <gap_probs|NONE> <fasta> <out_prefix> <human_id> <weights_csv>\n"
            "  nt_probs:   nucleotide ASR posterior table (*.state, *.state.gz, or a\n"
            "              plain TSV) with columns Node, Site, State, p_A, p_C, p_G, p_T\n"
            "              (any order/subset/case of p_<NT> columns; '#'-comment lines\n"
            "              allowed, as in raw IQ-TREE *.state[.gz] output).\n"
            "  gap_probs:  binary/indel ASR posterior table (Node, Site, State, p_0, p_1),\n"
            "              same file conventions. Pass the literal 'NONE' to skip gap-aware\n"
            "              combination and treat nt_probs as already-combined.\n",
            argv[0]);
        return 1;
    }
    string fileNwk = argv[1];
    string fileNtProbs = argv[2];
    string fileGapProbs = argv[3];
    string fileFasta = argv[4];
    string outputName = argv[5];
    string humanId = argv[6];
    string parametersArg = argv[7];

    bool haveGapProbs = !(fileGapProbs == "NONE" || fileGapProbs == "-" || fileGapProbs.empty());

    try {
        ifstream tf(fileNwk);
        if (!tf) throw runtime_error("Cannot open tree file: " + fileNwk);
        stringstream ss; ss << tf.rdbuf();
        Tree tree = parseNewick(ss.str());

        Fasta fasta = parseFasta(fileFasta);
        vector<int> leafFastaIdx(tree.numLeaves);
        for (int i = 0; i < tree.numLeaves; i++) {
            auto it = fasta.labelIdx.find(tree.leafLabel[i]);
            if (it == fasta.labelIdx.end())
                throw runtime_error("Leaf label not found in fasta: " + tree.leafLabel[i]);
            leafFastaIdx[i] = it->second;
        }

        int totalPos = scanMaxSite(fileNtProbs);
        ProbTable pt;
        if (haveGapProbs) {
            vector<double> gapProbAll = readGapProbTable(fileGapProbs, tree.numNodes, totalPos);
            pt = readNtProbTable(fileNtProbs, tree.numNodes, totalPos, &gapProbAll);
        } else {
            pt = readNtProbTable(fileNtProbs, tree.numNodes, totalPos, nullptr);
        }

        TreeDerived derived = deriveTree(tree, humanId);

        vector<string> parameters = splitCsv(parametersArg);

        for (const string &param : parameters) {
            Weights weights = weightFnc(derived, param);

            vector<array<double,4>> scoresWl(totalPos), scoresWol(totalPos);
            for (int pos = 1; pos <= totalPos; pos++) {
                positionScore(pos, pt, fasta, leafFastaIdx, derived, weights,
                              scoresWl[pos - 1], scoresWol[pos - 1]);
            }

            string filename = filenameForParam(param);
            writeCsv(outputName + "_wl_param_" + filename + ".csv", scoresWl);
            writeCsv(outputName + "_wol_param_" + filename + ".csv", scoresWol);
        }
    } catch (const exception &e) {
        fprintf(stderr, "Error: %s\n", e.what());
        return 1;
    }
    return 0;
}
